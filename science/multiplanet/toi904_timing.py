"""Fit one local linear clock to TOI-904 sectors 12, 13 and 27, then test 38."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet.archival_search import CACHE as EARLY_CACHE
from science.multiplanet.archival_search import COHORT, PEAKS, score
from science.multiplanet.archival_weak_repeat import CACHE, MANIFEST, phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

PROTOCOL = Path("experiments/phase6/toi904-timing/PROTOCOL.md")
OUT = Path("reports/phase6/toi904-timing")
TRAINING = OUT / "training.json"
GRID = OUT / "grid.csv"
SOURCES = (PROTOCOL, COHORT, PEAKS, MANIFEST)
MINUTES = 1440


def inputs():
    host = next(row for row in read(COHORT)["hosts"] if row["host"] == "TOI-904")
    target = next(row for row in read(MANIFEST)["targets"] if row["host"] == host["host"])
    early, later = host["products"][:2], target["products"]
    if [row["sector"] for row in early + later] != [12, 13, 27, 38]:
        raise ValueError("Unexpected TOI-904 sectors")
    return target, early, later


def prepared(spec, cache, target):
    observation, receipt = fetch(spec, cache, offline=True)
    curve, _ = preprocess(observation, CONF, "reflect")
    keep, _, flags = companion_windows(curve.time, target)
    return subset(curve, keep), dict(sector=spec["sector"], product=spec["product"], sha256=receipt["sha256"],
                                    retained=int(keep.sum()), total=len(keep), flags=flags)


def controls(curve, peak):
    rows = [score(curve, peak, i / 64) for i in range(64)]
    return dict(on=rows[0], rank=phase_rank([valid_depth(row) for row in rows]), phases=rows)


def median_depth(curve, period, epoch, width):
    """Measure the same three strict event windows with binary search on sorted cadences."""
    t, y = curve.time, curve.flux
    span = min(2 * width, period / 2)
    cycles = np.arange(np.ceil((t[0] - epoch - span) / period),
                       np.floor((t[-1] - epoch + span) / period) + 1)
    offsets = np.array([-span, -.65 * width, -.5 * width, .5 * width, .65 * width, span])
    windows = epoch + cycles[:, None] * period + offsets
    start = np.searchsorted(t, windows[:, ::2], side="right")
    stop = np.searchsorted(t, windows[:, 1::2], side="left")
    usable = np.all(stop - start >= 5, axis=1)
    depths = []
    for left, right in zip(start[usable], stop[usable], strict=True):
        before, middle, after = (np.median(y[a:b]) for a, b in zip(left, right, strict=True))
        depths.append((before + after) / 2 - middle)
    return float(np.median(depths) * 1e6) if len(depths) >= 3 else None


def fit(target, early, later):
    original = target["peak"]
    p, e, w = (original[k] for k in ("period_days", "epoch_btjd", "duration_hours"))
    training = [(s, EARLY_CACHE) for s in early] + [(later[0], CACHE)]
    pairs = [prepared(spec, cache, target) for spec, cache in training]
    curves, coverage = zip(*pairs, strict=True)
    scales = []
    for curve, info in pairs:
        complete = controls(curve, original)
        depths = [valid_depth(row) for row in complete["phases"][1:]]
        valid = np.array([v for v in depths if v is not None])
        scale = 1.4826 * float(np.median(abs(valid - np.median(valid))))
        if len(valid) < 32 or not np.isfinite(scale) or scale <= 0:
            raise ValueError("Insufficient off-phase noise estimates")
        scales.append(scale)
        info.update(original=complete["on"], phase_noise_ppm=scale)
        if not np.isclose(median_depth(curve, p, e, w / 24), complete["on"]["median_ppm"], atol=1e-8):
            raise ValueError("Accelerated timing-fit statistic differs from the original measurement")
    first, last = (int(round((np.median(curves[i].time) - e) / p)) for i in (0, -1))
    grid = []
    for a, b in product(range(-90, 91, 3), repeat=2):
        dp = (b - a) / (MINUTES * (last - first))
        period = p + dp
        epoch = e + a / MINUTES - first * dp
        depths = [median_depth(curve, period, epoch, w / 24) for curve in curves]
        grid.append(dict(offset12_minutes=a, offset27_minutes=b, period_days=period, epoch_btjd=epoch,
                         duration_hours=w, **{f"depth_{info['sector']}": value
                                             for info, value in zip(coverage, depths, strict=True)}))
    keys = [f"depth_{info['sector']}" for info in coverage]

    def select(indices):
        def value(row):
            return float(np.mean([row[keys[i]] / scales[i] for i in indices]))
        valid = [row for row in grid if all(row[keys[i]] is not None for i in indices)]
        best = max(valid, key=lambda row: (value(row), -row["offset12_minutes"]**2 - row["offset27_minutes"]**2))
        return dict(best, standardized_mean_depth=value(best))

    selected = select(range(3))
    cross_checks = {str(info["sector"]): select([i for i in range(3) if i != j])
                    for j, info in enumerate(coverage)}
    write_table(GRID, grid)
    write_json(TRAINING, dict(sources={str(p): digest(p) for p in SOURCES}, grid_sha256=digest(GRID),
                             anchors=dict(cycle12=first, cycle27=last), training=coverage,
                             original={k: original[k] for k in ("period_days", "epoch_btjd", "duration_hours")},
                             selected=selected, leave_one_sector_out=cross_checks, test_product=later[1]))


def evaluate(target, later):
    training = read(TRAINING)
    if training["sources"] != {str(p): digest(p) for p in SOURCES} or training["grid_sha256"] != digest(GRID):
        raise ValueError("Training inputs changed")
    if training["test_product"] != later[1]:
        raise ValueError("Unexpected holdout identity")
    curve, coverage = prepared(later[1], CACHE, target)
    original, refined = (controls(curve, training[name]) for name in ("original", "selected"))
    p, e = (training["original"][k] for k in ("period_days", "epoch_btjd"))
    cycle = int(round((np.median(curve.time) - e) / p))
    clock = training["selected"]
    shift = ((clock["epoch_btjd"] - e) + cycle * (clock["period_days"] - p)) * MINUTES
    if any(r["rank"]["statistic_ppm"] is None or r["rank"]["valid_offsets"] < 40 for r in (original, refined)):
        status = "insufficient coverage"
    elif (refined["on"]["passes"] and refined["rank"]["tail_fraction"] <= .05
          and refined["on"]["median_ppm"] > original["on"]["median_ppm"]):
        status = "supports refined linear clock"
    else:
        status = "no support for timing drift at the refined linear clock"
    write_json(OUT / "sector38.json", dict(training_sha256=digest(TRAINING), coverage=coverage,
               sector_midpoint_cycle=cycle, refined_minus_original_minutes=shift, status=status,
               original=original, refined=refined))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("fit", "evaluate"))
    target, early, later = inputs()
    if parser.parse_args().stage == "fit":
        fit(target, early, later)
    else:
        evaluate(target, later)
