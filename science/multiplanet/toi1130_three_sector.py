"""Photometric TOI-1130 clocks refitted through sector 94."""
import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet.fresh import BASE, curve, read
from science.multiplanet.toi1130_cycles import extract
from science.multiplanet.toi1130_modulation import LINEAR, coefficients, design
from science.storage import digest, write_json
from science.vetting.phase4 import contrast, events

OUT = Path("reports/phase6/toi1130-three-sector")


def fit(cycles, times, kind, outer, width):
    matrix = np.column_stack((np.ones(len(cycles)), cycles))
    epoch, period = np.linalg.lstsq(matrix, times, rcond=None)[0]
    frequency = 0.
    coeff = np.array([epoch, period, 0., 0.])
    if kind == "modulated":
        frequency = abs(2 * period / outer - 1)
        coeff = coefficients(design(cycles, frequency), times, width)
    monotone = coeff[1] > 2 * np.pi * frequency * np.hypot(*coeff[2:])
    return coeff, frequency, monotone


def train(host):
    source = LINEAR / "training.json"
    sectors = read(source)["training"]
    spec = host["primary"]
    assert [s["sector"] for s in sectors] == [27, 67] and spec["sector"] == 94
    lc = curve(spec)
    sectors.append(dict(sector=94, end_btjd=float(lc.time[-1]), **extract(lc)))
    groups = [[e for e in s["events"] if e["status"] == "accepted"] for s in sectors]
    times = np.array([e["center"] for group in groups for e in group])
    local = np.array([e["cycle"] - group[0]["cycle"] for group in groups for e in group])
    origins = np.array([group[0]["center"] for group in groups])
    periods = np.array([s["residual"]["period_days"] for s in sectors])
    central = np.rint(np.diff(origins) / ((periods[:-1] + periods[1:]) / 2)).astype(int)
    outer = np.mean([s["strong"]["period_days"] for s in sectors])
    width = np.mean([s["residual"]["duration_hours"] for s in sectors]) / 24
    start = lc.time[-1]
    scores, winners, forecasts = [], {}, []
    for kind in ("linear", "modulated"):
        eligible = []
        for a, b in product(*(range(n - 4, n + 5) for n in central)):
            cycles = local + np.repeat([0, a, a + b], list(map(len, groups)))
            coeff, frequency, valid = fit(cycles, times, kind, outer, width)
            errors = []
            for i in range(len(times)):
                keep = np.arange(len(times)) != i
                fold, freq, ok = fit(cycles[keep], times[keep], kind, outer, width)
                valid = valid and ok
                predicted = (design(cycles[i:i+1], freq) @ fold)[0]
                errors.append(1440 * (times[i] - predicted))
            row = dict(kind=kind, gap_counts=[a, b], coefficients=coeff.tolist(),
                       frequency_per_orbit=frequency, eligible=bool(valid),
                       loo_rms_minutes=np.sqrt(np.mean(np.square(errors))))
            scores.append(row)
            if valid:
                eligible.append(row)
        best = min(eligible, key=lambda r: (r["loo_rms_minutes"], r["gap_counts"]))
        winners[kind] = best
        epoch, period, sine, cosine = best["coefficients"]
        amplitude = np.hypot(sine, cosine)
        end = start + 5 * 365.25
        cycles = np.arange(np.floor((start - epoch - amplitude) / period),
                           np.ceil((end - epoch + amplitude) / period) + 1, dtype=int)
        schedule = design(cycles, best["frequency_per_orbit"]) @ best["coefficients"]
        forecasts.extend(dict(kind=kind, cycle=int(n), predicted_btjd=t)
                         for n, t in zip(cycles, schedule) if start <= t <= end)
    write_table(OUT / "forecasts.csv", forecasts)
    write_json(OUT / "training.json", dict(source_sha256=digest(source), sector94_product=spec["product"],
               sectors=sectors, width_days=width, strong_period_days=outer, scores=scores, winners=winners,
               forecast_sha256=digest(OUT / "forecasts.csv")))


def evaluate(host):
    training = read(OUT / "training.json")
    assert digest(OUT / "forecasts.csv") == training["forecast_sha256"]
    with (OUT / "forecasts.csv").open() as stream:
        forecasts = list(csv.DictReader(stream))
    spec = host["secondary"]
    assert spec["sector"] == 104
    lc = curve(spec)
    reference = LINEAR / "evaluation.json"
    local = next(s for s in read(reference)["local_fits"] if s["sector"] == 104)
    assert local["period_agrees"]
    centers = np.array([e["center"] for e in local["events"] if e["status"] == "accepted"])
    width = training["width_days"]
    results = {}
    for kind, best in training["winners"].items():
        slots = np.array([float(r["predicted_btjd"]) for r in forecasts if r["kind"] == kind])
        nearest = slots[np.argmin(abs(centers[:, None] - slots), axis=1)]
        errors = (centers - nearest) * 1440
        depths = []
        for t in slots[(slots >= lc.time[0] - 2 * width) & (slots <= lc.time[-1] + 2 * width)]:
            near = abs(lc.time - t) <= 2 * width
            samples = events(lc.time[near], lc.flux[near], best["coefficients"][1], t, width)
            depths.extend(d for cycle, d in samples if cycle == 0)
        score = contrast(depths)
        results[kind] = dict(nearest_predicted_btjd=nearest.tolist(), observed_minus_predicted_minutes=errors.tolist(),
                             mae_minutes=np.mean(abs(errors)), depths_ppm=(np.array(depths)*1e6).tolist(),
                             contrast=score, passes=score is not None and score >= 3)
    write_json(OUT / "sector104.json", dict(observed_btjd=centers.tolist(), source_sha256=digest(reference),
               fit_sha256=digest(OUT / "training.json"), sector104_product=spec["product"], results=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train", "test"])
    host = next(h for h in read(BASE / "manifest.json")["hosts"] if h["host"] == "TOI-1130")
    (train if parser.parse_args().stage == "train" else evaluate)(host)
