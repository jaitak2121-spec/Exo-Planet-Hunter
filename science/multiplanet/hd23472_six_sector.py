"""Refit HD 23472 with six early sectors and test one sealed late forecast."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet import hd23472_frozen_repeat as frozen
from science.multiplanet import hd23472_timing as previous
from science.multiplanet.archival_search import score
from science.multiplanet.residual_search import FORECASTS, MANIFEST, WEAK_OUT, prepared
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.drift import events
from science.vetting.phase4 import CONF

PROTOCOL = Path("experiments/phase6/hd23472-six-sector/PROTOCOL.md")
OUT = Path("reports/phase6/hd23472-six-sector")
FIT = OUT / "training.json"
GRID = OUT / "grid.csv"
RECEIPTS = WEAK_OUT / "reserved-receipts.json"
SOURCES = (PROTOCOL, *previous.SOURCES[1:], RECEIPTS)
TRAIN_SECTORS = (1, 2, 3, 4, 11, 29)
KEYS = previous.KEYS
MINUTES = previous.MINUTES
PHASES = frozen.PHASE_COUNT


def fingerprints():
    return {str(path): digest(path) for path in SOURCES}


def training_inputs():
    host = next(row for row in read(MANIFEST)["hosts"] if row["host"] == frozen.HOST)
    primary, weak, receipts = (read(path) for path in (FORECASTS, WEAK_OUT / "forecasts.json", RECEIPTS))
    if (primary["manifest_sha256"] != digest(MANIFEST) or weak["manifest_sha256"] != digest(MANIFEST)
            or weak["primary_sha256"] != digest(FORECASTS)
            or receipts["forecasts_sha256"] != digest(WEAK_OUT / "forecasts.json")):
        raise ValueError("Earlier training provenance changed")
    peak = next(row["forecast"] for row in weak["hosts"] if row["host"] == frozen.HOST)
    early_record = next(row for row in primary["hosts"] if row["host"] == frozen.HOST)
    specs = host["training_specs"] + host["reserved_specs"]
    if tuple(spec["sector"] for spec in specs) != TRAIN_SECTORS:
        raise ValueError("Unexpected training sectors")
    by_product = {row["product"]: row for row in receipts["products"]}
    expected = host["training_headers"] + [by_product[spec["product"]] for spec in host["reserved_specs"]]
    curves, coverage = prepared(host, specs, expected)
    if coverage[:3] != early_record["coverage"]:
        raise ValueError("Early cadence coverage changed")
    return curves, coverage, {key: peak[key] for key in KEYS}


def training_events(curve, p, e, width):
    depths = [value for _, value in events(curve.time, curve.flux, p, e, width)]
    return (float(np.median(depths)) * 1e6 if len(depths) >= 2 else None, len(depths))


def fit():
    curves, coverage, original = training_inputs()
    p, e, hours = (original[key] for key in KEYS)
    width = hours / 24
    scales = {}
    for sector, curve, info in zip(TRAIN_SECTORS, curves, coverage, strict=True):
        controls = [training_events(curve, p, e + p * i / PHASES, width)[0]
                    for i in range(1, PHASES)]
        valid = np.array([value for value in controls if value is not None])
        scale = 1.4826 * float(np.median(abs(valid - np.median(valid))))
        if len(valid) < 32 or not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"Insufficient phase controls for sector {sector}")
        scales[sector] = scale
        info.update(usable_control_phases=len(valid), phase_noise_ppm=scale)
    a_cycle, b_cycle = [round((float(np.median(curve.time)) - e) / p) for curve in (curves[0], curves[-1])]
    grid = []
    for a, b in product(np.arange(-52.5, 53., 2.5).tolist(), np.arange(-105., 106., 2.5).tolist()):
        delta = (b - a) / (MINUTES * (b_cycle - a_cycle))
        period, epoch = p + delta, e + a / MINUTES - a_cycle * delta
        row = dict(shift_at_1_minutes=a, shift_at_29_minutes=b, period_days=period, epoch_btjd=epoch,
                   duration_hours=hours)
        for sector, curve in zip(TRAIN_SECTORS, curves, strict=True):
            depth, count = training_events(curve, period, epoch, width)
            row.update({f"depth_{sector}_ppm": depth, f"events_{sector}": count})
        grid.append(row)

    def objective(row, sectors):
        values = [row[f"depth_{s}_ppm"] for s in sectors]
        if None in values:
            return None
        return float(np.mean([depth / scales[s] for s, depth in zip(sectors, values, strict=True)]))

    def select(sectors):
        eligible = []
        for row in grid:
            value = objective(row, sectors)
            if value is not None:
                eligible.append(dict(row, standardized_mean=value))
        return max(eligible, key=lambda row: (row["standardized_mean"],
                   -(row["shift_at_1_minutes"]**2 + row["shift_at_29_minutes"]**2)))

    selected = select(TRAIN_SECTORS)
    before, = [row for row in grid if row["shift_at_1_minutes"] == row["shift_at_29_minutes"] == 0]
    omitted = {str(s): select([other for other in TRAIN_SECTORS if other != s]) for s in TRAIN_SECTORS}
    for sector, curve in zip(TRAIN_SECTORS, curves, strict=True):
        measured = score(curve, selected)
        if (measured["count"] != selected[f"events_{sector}"] or
                not np.isclose(measured["median_ppm"], selected[f"depth_{sector}_ppm"], atol=1e-8, rtol=0)):
            raise ValueError(f"Selected clock disagrees with canonical scorer in sector {sector}")
    write_table(GRID, grid)
    write_json(FIT, dict(sources=fingerprints(), grid_sha256=digest(GRID), original=original,
               original_training=dict(before, standardized_mean=objective(before, TRAIN_SECTORS)), selected=selected,
               training=coverage, anchor_cycles=[a_cycle, b_cycle], leave_one_sector_out=omitted,
               evaluation_sectors=previous.TEST_SECTORS))
    print("selected", selected, flush=True)


def evaluate():
    training = read(FIT)
    if training["sources"] != fingerprints() or training["grid_sha256"] != digest(GRID):
        raise ValueError("Frozen six-sector timing fit changed")
    host, original = frozen.inputs()
    coverage = read(frozen.COVERAGE)
    archive_path = previous.OUT / "evaluation.json"
    archive = read(archive_path)
    baseline = frozen.OUT / "results.json"
    baseline_result = read(baseline)
    older_training = read(previous.TRAINING)
    if (coverage["fingerprints"] != frozen.fingerprints() or baseline_result["coverage_sha256"] != digest(frozen.COVERAGE)
            or original != training["original"] or original != baseline_result["clock"]
            or archive["baseline_sha256"] != digest(baseline) or archive["training_sha256"] != digest(previous.TRAINING)):
        raise ValueError("Archived late-sector provenance changed")
    rows = coverage["sectors"]
    sectors = [row["spec"]["sector"] for row in rows]
    if sectors != training["evaluation_sectors"]:
        raise ValueError("Evaluation sectors changed")
    clocks = dict(original=original, three_sector={k: older_training["selected"][k] for k in KEYS},
                  six_sector={k: training["selected"][k] for k in KEYS})
    curves, shifts = [], []
    for row in rows:
        obs, receipt = fetch(row["spec"], frozen.CACHE, offline=True)
        if receipt["sha256"] != row["receipt"]["sha256"]:
            raise ValueError("Later FITS hash mismatch")
        curve, _ = preprocess(obs, CONF, "reflect")
        keep, _, _ = companion_windows(curve.time, host)
        curves.append(subset(curve, keep))
        n = round((float(np.median(curve.time)) - original["epoch_btjd"]) / original["period_days"])

        def shift(clock):
            return MINUTES * (clock["epoch_btjd"] - original["epoch_btjd"] +
                              n * (clock["period_days"] - original["period_days"]))

        alternatives = [shift(clock) for clock in training["leave_one_sector_out"].values()]
        shifts.append(dict(sector=row["spec"]["sector"], cycle=n, shift_minutes=shift(clocks["six_sector"]),
                           omission_range_minutes=[min(alternatives), max(alternatives)]))
    results = {name: previous.comparison(curves, sectors, clock) for name, clock in clocks.items()}
    if results["original"] != archive["original"] or results["three_sector"] != archive["refined"]:
        raise ValueError("Archived comparison did not reproduce")
    old, new = results["original"], results["six_sector"]
    rank = new["phase_rank"]
    if rank["rank"] is None or rank["valid_offsets"] < 96:
        outcome = "insufficient six-sector clock coverage"
    elif new["passes"] and rank["statistic_ppm"] > old["phase_rank"]["statistic_ppm"]:
        outcome = "supports six-sector linear clock"
    else:
        outcome = "six-sector linear clock failed to recover the repeat"
    summaries = {name: {**clocks[name], "rank": row["phase_rank"], "sectors": row["controls"][0]["sectors"],
                        "windows": sum(s["measurements"][0]["count"] for s in row["sectors"]
                                       if s["sector"] in row["controls"][0]["sectors"]),
                        "positive_sectors": row["positive_sectors"],
                        "contrast_at_least_one_sectors": row["contrast_at_least_one_sectors"]}
                 for name, row in results.items()}
    write_json(OUT / "evaluation.json", dict(training_sha256=digest(FIT), comparison_sha256=digest(archive_path),
               outcome=outcome, summary=summaries, six_sector=new, forecast_shifts=shifts))
    print(outcome, summaries, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("fit", "evaluate"))
    if parser.parse_args().stage == "fit":
        fit()
    else:
        evaluate()
