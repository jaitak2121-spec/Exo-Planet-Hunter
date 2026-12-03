"""Fit an empirical near-resonant timing modulation to the archived training centers."""
import argparse
import csv
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet.fresh import BASE, curve, read
from science.multiplanet.search import CADENCE
from science.storage import digest, write_json
from science.vetting.phase4 import contrast, events

LINEAR = Path("reports/phase6/toi1130-cycles")
OUT = Path("reports/phase6/toi1130-modulation")


def design(cycles, frequency):
    angle = 2 * np.pi * frequency * cycles
    return np.column_stack((np.ones(len(cycles)), cycles, np.sin(angle), np.cos(angle)))


def coefficients(matrix, centers, width):
    penalty = np.eye(4)[2:] * CADENCE / width
    return np.linalg.lstsq(np.vstack((matrix, penalty)), np.r_[centers, 0., 0.], rcond=None)[0]


def train():
    source = LINEAR / "training.json"
    training = read(source)
    sectors = training["training"]
    assert [s["sector"] for s in sectors] == [27, 67]
    groups = [[e for e in s["events"] if e["status"] == "accepted"] for s in sectors]
    centers = np.array([e["center"] for group in groups for e in group])
    outer = np.mean([s["strong"]["period_days"] for s in sectors])
    width = training["width_days"]
    start = sectors[-1]["end_btjd"]
    models, predictions = [], []
    for linear in training["models"]:
        count = linear["count"]
        cycles = np.array([e["cycle"] - group[0]["cycle"] + i * count
                           for i, group in enumerate(groups) for e in group])
        frequency = abs(2 * linear["period_days"] / outer - 1)
        matrix = design(cycles, frequency)
        coeff = coefficients(matrix, centers, width)
        held_errors = []
        for i in range(len(centers)):
            keep = np.arange(len(centers)) != i
            held_errors.append(float(1440 * (centers[i] - matrix[i] @ coefficients(matrix[keep], centers[keep], width))))
        amplitude = np.hypot(*coeff[2:])
        models.append(dict(count=count, coefficients=coeff.tolist(), amplitude_minutes=1440 * amplitude,
                           frequency_per_orbit=frequency, loo_minutes=held_errors,
                           loo_rms_minutes=np.sqrt(np.mean(np.square(held_errors)))))
        end = start + 5 * 365.25
        grid = np.arange(np.floor((start - amplitude - coeff[0]) / coeff[1]),
                         np.ceil((end + amplitude - coeff[0]) / coeff[1]) + 1, dtype=int)
        schedule = design(grid, frequency) @ coeff
        assert np.all(np.diff(schedule) > 0)
        predictions.extend(dict(count=count, cycle=int(n), predicted_btjd=t)
                           for n, t in zip(grid, schedule) if start <= t <= end)
    write_table(OUT / "predictions.csv", predictions)
    write_json(OUT / "fit.json", dict(training_sha256=digest(source), outer_period_days=outer,
                                      width_days=width, models=sorted(models, key=lambda m: m["loo_rms_minutes"]),
                                      schedule_sha256=digest(OUT / "predictions.csv")))


def evaluate():
    fit = read(OUT / "fit.json")
    assert digest(OUT / "predictions.csv") == fit["schedule_sha256"]
    with (OUT / "predictions.csv").open() as stream:
        forecast = list(csv.DictReader(stream))
    frozen = read(LINEAR / "evaluation.json")
    host = next(h for h in read(BASE / "manifest.json")["hosts"] if h["host"] == "TOI-1130")
    rows = []
    for key in ("primary", "secondary"):
        spec = host[key]
        lc = curve(spec)
        sector = spec["sector"]
        local = next(s for s in frozen["local_fits"] if s["sector"] == sector)
        assert local["period_agrees"]
        observed = [e["center"] for e in local["events"] if e["status"] == "accepted"]
        for model in fit["models"]:
            count = model["count"]
            slots = np.array([float(r["predicted_btjd"]) for r in forecast if int(r["count"]) == count])
            errors = [(t - slots[np.argmin(abs(slots - t))]) * 1440 for t in observed]
            depths = []
            width = fit["width_days"]
            for center in slots[(slots >= lc.time[0] - 2 * width) & (slots <= lc.time[-1] + 2 * width)]:
                near = abs(lc.time - center) <= 2 * width
                samples = events(lc.time[near], lc.flux[near], model["coefficients"][1], center, width)
                depths.extend(depth for cycle, depth in samples if cycle == 0)
            linear = next(r for r in frozen["rows"] if r["sector"] == sector and r["cycle_count"] == count)
            score = contrast(depths)
            rows.append(dict(sector=sector, count=count, observed_btjd=observed,
                             scheduled_btjd=slots[(slots >= lc.time[0]) & (slots <= lc.time[-1])].tolist(),
                             timing_errors_minutes=errors, mae_minutes=np.mean(np.abs(errors)),
                             linear_mae_minutes=np.mean(np.abs(linear["observed_minus_predicted_minutes"])),
                             depths_ppm=(np.array(depths)*1e6).tolist(), contrast=score,
                             passes=score is not None and score >= 3))
    write_json(OUT / "evaluation.json", dict(linear_evaluation_sha256=digest(LINEAR / "evaluation.json"),
                                             fit_sha256=digest(OUT / "fit.json"), rows=rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train", "test"])
    if parser.parse_args().stage == "train":
        train()
    else:
        evaluate()
