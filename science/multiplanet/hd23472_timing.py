"""Fit HD 23472's weak clock in sectors 1–3 and score a sealed forecast."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import CONFIG, preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet import hd23472_frozen_repeat as frozen
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.residual_search import FORECASTS, MANIFEST, WEAK_OUT, prepared
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.toi904_timing import median_depth
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

PROTOCOL = Path("experiments/phase6/hd23472-timing/PROTOCOL.md")
OUT = Path("reports/phase6/hd23472-timing")
TRAINING = OUT / "training.json"
GRID = OUT / "grid.csv"
SOURCES = (PROTOCOL, CONFIG, MANIFEST, FORECASTS, WEAK_OUT / "forecasts.json")
KEYS = ("period_days", "epoch_btjd", "duration_hours")
TEST_SECTORS = [30, 31, 34, 64, 68, 69, 95, 96, 97]
PHASE_COUNT = frozen.PHASE_COUNT
MINUTES = 1440


def source_hashes():
    return {str(path): digest(path) for path in SOURCES}


def fit():
    host = next(row for row in read(MANIFEST)["hosts"] if row["host"] == frozen.HOST)
    primary = read(FORECASTS)
    weak = read(WEAK_OUT / "forecasts.json")
    if (primary["manifest_sha256"] != digest(MANIFEST) or weak["primary_sha256"] != digest(FORECASTS)
            or weak["manifest_sha256"] != digest(MANIFEST)):
        raise ValueError("Frozen training provenance changed")
    early = next(row for row in primary["hosts"] if row["host"] == host["host"])
    peak = next(row["forecast"] for row in weak["hosts"] if row["host"] == host["host"])
    original = {key: peak[key] for key in KEYS}
    if [spec["sector"] for spec in host["training_specs"]] != [1, 2, 3]:
        raise ValueError("Expected sectors 1–3 only")
    curves, coverage = prepared(host, host["training_specs"], host["training_headers"])
    if coverage != early["coverage"]:
        raise ValueError("Original training FITS or mask coverage differs")
    period, epoch, hours = (original[key] for key in KEYS)
    scales = []
    for curve, row in zip(curves, coverage, strict=True):
        controls = [valid_depth(score(curve, original, i / PHASE_COUNT)) for i in range(PHASE_COUNT)]
        values = np.array([depth for depth in controls[1:] if depth is not None])
        scale = 1.4826 * float(np.median(abs(values - np.median(values))))
        if len(values) < 32 or not np.isfinite(scale) or scale <= 0:
            raise ValueError("Insufficient training phase controls")
        check = median_depth(curve, period, epoch, hours / 24)
        if (check is None) != (controls[0] is None) or (
                check is not None and not np.isclose(check, controls[0], atol=1e-8, rtol=0)):
            raise ValueError("Grid statistic differs from the original event statistic")
        row.update(phase_noise_ppm=scale, original_depth_ppm=controls[0], usable_control_phases=len(values))
        scales.append(scale)
    anchors = [round((float(np.median(curves[i].time)) - epoch) / period) for i in (0, -1)]
    grid = []
    for a, b in product(np.arange(-52.5, 53, 2.5).tolist(), repeat=2):
        delta = (b - a) / (MINUTES * (anchors[1] - anchors[0]))
        p, e = period + delta, epoch + a / MINUTES - anchors[0] * delta
        depths = [median_depth(curve, p, e, hours / 24) for curve in curves]
        grid.append(dict(shift_at_1_minutes=a, shift_at_3_minutes=b, period_days=p, epoch_btjd=e,
                         duration_hours=hours, **{f"depth_{i}_ppm": value for i, value in enumerate(depths, 1)}))

    def select(rows, indices):
        keys = [f"depth_{i+1}_ppm" for i in indices]
        eligible = []
        for row in rows:
            if all(row[key] is not None for key in keys):
                objective = float(np.mean([row[key] / scales[i] for key, i in zip(keys, indices, strict=True)]))
                eligible.append(dict(row, standardized_mean=objective))
        return max(eligible, key=lambda row: (row["standardized_mean"],
                   -(row["shift_at_1_minutes"]**2 + row["shift_at_3_minutes"]**2)))

    selected = select(grid, range(3))
    for i, (curve, row) in enumerate(zip(curves, coverage, strict=True), 1):
        measured = score(curve, selected)
        if measured["count"] < 3 or not np.isclose(measured["median_ppm"], selected[f"depth_{i}_ppm"],
                                                  atol=1e-8, rtol=0):
            raise ValueError("Selected training clock differs under the canonical scorer")
        row["selected_measurement"] = measured
    baseline, = [row for row in grid if row["shift_at_1_minutes"] == row["shift_at_3_minutes"] == 0]
    if all(baseline[f"depth_{i}_ppm"] is not None for i in range(1, 4)):
        baseline = select([baseline], range(3))
    else:
        baseline["standardized_mean"] = None
    left_out = {str(j+1): select(grid, [i for i in range(3) if i != j]) for j in range(3)}
    write_table(GRID, grid)
    write_json(TRAINING, dict(sources=source_hashes(), grid_sha256=digest(GRID), training=coverage,
                anchor_cycles=anchors, original=original, original_training=baseline,
                selected=selected, leave_one_sector_out=left_out, evaluation_sectors=TEST_SECTORS))
    print(selected, flush=True)


def comparison(curves, sectors, clock):
    measurements = {s: [score(curve, clock, i / PHASE_COUNT) for i in range(PHASE_COUNT)]
                    for s, curve in zip(sectors, curves, strict=True)}
    controls = []
    for i in range(PHASE_COUNT):
        usable = {s: depths[i]["median_ppm"] for s, depths in measurements.items() if depths[i]["count"] >= 3}
        controls.append(dict(phase=i / PHASE_COUNT, sectors=list(usable),
                             depth_ppm=float(np.median(list(usable.values()))) if len(usable) >= 3 else None))
    rank = phase_rank([row["depth_ppm"] for row in controls])
    usable = [measurements[s][0] for s in controls[0]["sectors"]]
    positive = sum(row["median_ppm"] > 0 for row in usable)
    strong = sum(row["contrast"] is not None and row["contrast"] >= 1 for row in usable)
    passes = (rank["rank"] is not None and rank["valid_offsets"] >= 96 and rank["tail_fraction"] <= .05
              and positive > len(usable) / 2 and strong >= 2)
    return dict(controls=controls, phase_rank=rank, positive_sectors=positive,
                contrast_at_least_one_sectors=strong, passes=passes,
                sectors=[dict(sector=s, measurements=depths) for s, depths in measurements.items()])


def evaluate():
    fit_result = read(TRAINING)
    if fit_result["sources"] != source_hashes() or fit_result["grid_sha256"] != digest(GRID):
        raise ValueError("Frozen timing fit inputs changed")
    host, original = frozen.inputs()
    coverage = read(frozen.COVERAGE)
    prior_path = frozen.OUT / "results.json"
    prior = read(prior_path)
    specs = [row["spec"] for row in coverage["sectors"]]
    sectors = [spec["sector"] for spec in specs]
    if (prior["coverage_sha256"] != digest(frozen.COVERAGE) or coverage["fingerprints"] != frozen.fingerprints()
            or sectors != fit_result["evaluation_sectors"] or fit_result["original"] != prior["clock"]
            or prior["clock"] != original):
        raise ValueError("Frozen evaluation provenance changed")
    # Use the previous verified product cache for both clocks.
    curves = []
    forecast_shifts = []
    refined = {key: fit_result["selected"][key] for key in KEYS}
    for row in coverage["sectors"]:
        obs, receipt = fetch(row["spec"], frozen.CACHE, offline=True)
        if receipt["sha256"] != row["receipt"]["sha256"]:
            raise ValueError("Holdout FITS hash differs")
        curve, _ = preprocess(obs, CONF, "reflect")
        keep, _, _ = companion_windows(curve.time, host)
        curves.append(subset(curve, keep))
        cycle = round((float(np.median(curve.time)) - original["epoch_btjd"]) / original["period_days"])

        def shift(clock):
            return MINUTES * (clock["epoch_btjd"] - original["epoch_btjd"] +
                              cycle * (clock["period_days"] - original["period_days"]))

        sensitivity = [shift(clock) for clock in fit_result["leave_one_sector_out"].values()]
        forecast_shifts.append(dict(sector=row["spec"]["sector"], cycle=cycle, shift_minutes=shift(refined),
                                    leave_one_sector_out_range_minutes=[min(sensitivity), max(sensitivity)]))
    old, new = (comparison(curves, sectors, clock) for clock in (original, refined))
    for key in ("controls", "phase_rank", "sectors"):
        if old[key] != prior[key]:
            raise ValueError(f"Old-clock replay differs in {key}")
    old_depth, new_depth = (row["phase_rank"]["statistic_ppm"] for row in (old, new))
    if new_depth is None or new["phase_rank"]["valid_offsets"] < 96:
        outcome = "insufficient refined-clock coverage"
    elif new["passes"] and new_depth > old_depth:
        outcome = "supports refined linear clock"
    else:
        outcome = "no support for timing drift at the refined linear clock"
    write_json(OUT / "evaluation.json", dict(training_sha256=digest(TRAINING), baseline_sha256=digest(prior_path),
                original=old, refined=new, forecast_shifts=forecast_shifts, outcome=outcome))
    print(outcome, old["phase_rank"], new["phase_rank"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("fit", "evaluate"))
    if parser.parse_args().stage == "fit":
        fit()
    else:
        evaluate()
