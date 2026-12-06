"""Fit TOI-237 c's early transit windows jointly and test its sealed linear forecast."""
import argparse
from pathlib import Path

import numpy as np

from science.multiplanet import discovery_controls as prior
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.two_sector import read
from science.storage import digest, write_json

PROTOCOL = Path("experiments/phase6/toi237-joint-timing/PROTOCOL.md")
OUT = Path("reports/phase6/toi237-joint-timing")
TRAINING = OUT / "training.json"
INPUTS = (PROTOCOL, prior.MANIFEST, prior.SEALED)
LOCAL = np.arange(-49, 49.25, .25)
STEP = np.arange(-45., 46.)
GRID = np.column_stack([a.ravel() for a in np.meshgrid(STEP, STEP, indexing="ij")])
RADIUS = (GRID**2).sum(axis=1)
DAY = 1440.


def inputs():
    host, = read(prior.MANIFEST)["hosts"]
    sealed = read(prior.SEALED)
    record, = sealed["hosts"]
    if (host["host"] != "TOI-237" or record["host"] != host["host"]
            or sealed["manifest_sha256"] != digest(prior.MANIFEST)
            or [r["sector"] for r in host["products"]] != [2, 29, 69]):
        raise ValueError("Unexpected frozen timing inputs")
    return host, record


def event_profile(minutes, flux, noise):
    weights = 1 / noise
    baseline = np.column_stack((weights, minutes * weights))
    basis, _ = np.linalg.qr(baseline)
    y = flux * weights
    y -= basis @ (basis.T @ y)
    offsets = (np.arange(5) + .5) / 5 * 2 - 1
    dt = minutes[None, :, None] - LOCAL[:, None, None] + offsets
    box = np.clip((30. - np.abs(dt)) / 9., 0., 1.).mean(axis=2)
    design = -box * weights
    design -= (design @ basis) @ basis.T
    q = design @ y
    norm = np.sum(design**2, axis=1)
    return q, norm


def best(q, norm):
    improvement = np.sum(np.maximum(q, 0.)**2 / norm, axis=0)
    return int(np.lexsort((np.arange(len(GRID)), RADIUS, -improvement))[0]), improvement


def fit(host, record):
    old = record["forecast"]
    start, period, across = old["epoch_btjd"], old["period_days"], old["cycles"]
    totals = np.zeros((2, 2, len(GRID)))
    event_rows, coverage = [], []
    for i, spec in enumerate(host["products"][:2]):
        lc, receipt = prior.prepare(host, spec)
        if receipt != record["training"][i]["coverage"]:
            raise ValueError("Training FITS or cadence selection differs from original")
        coverage.append(dict(receipt, window_counts=dict(accepted=0, excluded=0)))
        first = round((lc.time[0] - start) / period)
        last = round((lc.time[-1] - start) / period)
        for cycle in range(first, last + 1):
            center = start + cycle * period
            a, b = np.searchsorted(lc.time, [center - 150 / DAY, center + 150 / DAY])
            dt = (lc.time[a:b] - center) * DAY
            good = np.isfinite(lc.flux[a:b]) & np.isfinite(lc.error[a:b]) & (lc.error[a:b] > 0)
            minutes = dt[good]
            guards = (minutes < -120, minutes > 120, np.abs(minutes) < 30)
            counts = [int(np.count_nonzero(x)) for x in guards]
            row = dict(sector=spec["sector"], cycle=cycle, old_center_btjd=center,
                       outer_and_core_counts=counts, samples=len(minutes))
            if min(counts) < 10:
                coverage[-1]["window_counts"]["excluded"] += 1
                event_rows.append((dict(row, status="insufficient window coverage"), None))
                continue
            q, norm = event_profile(minutes, lc.flux[a:b][good], lc.error[a:b][good])
            corrections = GRID[:, 0] + cycle / across * (GRID[:, 1] - GRID[:, 0])
            if corrections.min() < LOCAL[0] or corrections.max() > LOCAL[-1]:
                raise ValueError("Local timing grid does not cover an early event")
            local = np.maximum(q, 0.)**2 / norm
            k = int(np.argmax(local))
            contribution = np.array([np.interp(corrections, LOCAL, x) for x in (q, norm)])
            totals[i] += contribution
            coverage[-1]["window_counts"]["accepted"] += 1
            event_rows.append((dict(row, status="included", independent_shift_minutes=float(LOCAL[k]),
                                    independent_depth_ppm=float(max(0., q[k]) / norm[k] * 1e6)),
                               (i, contribution)))
    if any(row["window_counts"]["accepted"] < 3 for row in coverage):
        raise ValueError("Fewer than three adequately covered events in a training sector")
    choice, improvement = best(totals[:, 0], totals[:, 1])

    def clock(index):
        a, b = GRID[index]
        return dict(period_days=float(period + (b - a) / (DAY * across)),
                    epoch_btjd=float(start + a / DAY), duration_hours=1.,
                    anchor_shifts_minutes=[float(a), float(b)])

    selected = clock(choice)
    loo = []
    for event, info in event_rows:
        if info is None:
            continue
        i, contribution = info
        remainder = totals.copy()
        remainder[i] -= contribution
        k, _ = best(remainder[:, 0], remainder[:, 1])
        loo.append(dict(sector=event["sector"], cycle=event["cycle"], clock=clock(k)))
    write_json(TRAINING, dict(source_sha256={str(p): digest(p) for p in INPUTS}, old_clock=old, selected=selected,
               objective_improvement=float(improvement[choice]),
               original_objective_improvement=float(improvement[(len(GRID) - 1) // 2]),
               shared_sector_depth_ppm=(np.maximum(totals[:, 0, choice], 0.) / totals[:, 1, choice] * 1e6).tolist(),
               training=coverage, events=[row for row, _ in event_rows], leave_one_out=loo))


def test(host):
    trained = read(TRAINING)
    if trained["source_sha256"] != {str(p): digest(p) for p in INPUTS}:
        raise ValueError("Training provenance changed")
    lc, receipt = prior.prepare(host, host["products"][2])
    results = {}
    for key in ("old_clock", "selected"):
        clock = trained[key]
        samples = [score(lc, clock, i / 64) for i in range(64)]
        results[key] = dict(coverage=receipt, observed=samples[0],
                            rank=phase_rank([valid_depth(r) for r in samples]), controls=samples)
    archive = prior.OUT / "evaluation.json"
    old, = read(archive)["results"]
    if results["old_clock"]["observed"] != old["holdout"] or results["old_clock"]["rank"] != old["phase_rank"]:
        raise ValueError("Archived sector 69 result differs")
    reference = old["reference"]
    for key, result in results.items():
        clock = trained[key]
        centers = [clock["epoch_btjd"] + n * clock["period_days"] for n in result["observed"]["cycles"]]
        result["forecast_minus_published_minutes"] = [
            DAY * (t - prior.near(reference["epoch"], reference["period"], t)) for t in centers
        ]
    midpoint = float(np.median(lc.time))
    selected = trained["selected"]
    index = round((midpoint - selected["epoch_btjd"]) / selected["period_days"])
    center = selected["epoch_btjd"] + index * selected["period_days"]
    sensitivity = [DAY * (row["clock"]["epoch_btjd"] + index * row["clock"]["period_days"] - center)
                   for row in trained["leave_one_out"]]
    write_json(OUT / "sector69.json", dict(training_sha256=digest(TRAINING), original_evaluation_sha256=digest(archive),
               results=results, leave_one_out_forecast_offsets_minutes=sensitivity,
               leave_one_out_cycle=index))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("fit", "test"))
    host, record = inputs()
    if parser.parse_args().stage == "fit":
        fit(host, record)
    else:
        test(host)
