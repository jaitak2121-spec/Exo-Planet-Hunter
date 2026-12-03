"""Compare unmasked and c-masked blind BLS peaks on the same detrended TESS flux."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from science.benchmark.metrics import match_peak, peak_score
from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.detection.bls import phase_days, search
from science.preprocessing.photometry import Prepared
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

TIC = 259377017
OUT = Path("reports/phase4/toi270-mask")
C_PERIOD = 5.660172
C_EPOCH = 1463.08481
D_PERIOD = 11.38014
D_EPOCH = 1469.33834
HALF_WINDOW = 2 / 24


def select_samples(curves, masked, *, mask_d=False):
    """Preserve each original segment and split it at any removed samples."""
    columns = {k: [] for k in ("time", "normalized", "trend", "flux", "error")}
    segments = []
    offset = 0
    for curve in curves:
        keep = np.ones(len(curve.time), dtype=bool)
        if masked:
            keep = abs(phase_days(curve.time, C_PERIOD, C_EPOCH)) > HALF_WINDOW
        if mask_d:
            keep &= abs(phase_days(curve.time, D_PERIOD, D_EPOCH)) > HALF_WINDOW
        for name, pieces in columns.items():
            pieces.append(getattr(curve, name)[keep])
        for segment in curve.segments:
            indices = np.flatnonzero(keep[segment])
            if not len(indices):
                continue
            breaks = np.flatnonzero(np.diff(indices) > 1) + 1
            for length in np.diff([0, *breaks, len(indices)]):
                segments.append(slice(offset, offset + length))
                offset += length
    result = Prepared(**{k: np.concatenate(v) for k, v in columns.items()}, segments=segments, summary={})
    if offset != len(result.time) or np.any(np.diff(result.time) <= 0):
        raise ValueError("Invalid segment coverage or sector order")
    return result


def main(*, compare_d=False):
    output = OUT.with_name("toi270-mask-cd") if compare_d else OUT
    controls = {}
    if compare_d:
        controls = {r["sectors"]: r for r in json.loads((OUT/"blind-peaks.json").read_text())["runs"]
                    if r["masked"]}
    original = json.loads(Path(f"reports/phase3/blind/{TIC}.json").read_text())
    repeat = next(r for r in json.loads(Path("reports/phase4/followup/repeat-sources.json").read_text())
                  if r["tic"] == TIC)
    inputs = [(original["target"], Path("data/phase3"), original["input_sha256"]),
              (dict(product=repeat["product"], sector=4, tic=TIC, cadence_seconds=120),
               Path("data/phase4"), repeat["sha256"])]
    curves = []
    peaks = []
    timestamps = []
    for target, cache, sha in inputs:
        obs, meta = fetch(target, cache, offline=True)
        if meta["sha256"] != sha:
            raise ValueError("Unexpected archived FITS checksum")
        curves.append(preprocess(obs, CONF, "reflect")[0])
    for label, subset in [("3", curves[:1]), ("4", curves[1:]), ("3+4", curves)]:
        arms = [(True, False), (True, True)] if compare_d else [(False, False), (True, False)]
        for masked, mask_d in arms:
            lc = select_samples(subset, masked, mask_d=mask_d)
            candidate, arrays = search(lc, CONF["search"])
            score, scatter, blocks = peak_score(lc, candidate, arrays, 120/86400)
            candidate.update(score=score, block_scatter=scatter, noise_blocks=blocks)
            if label == "3" and not masked:
                for key in ("period_days", "epoch_btjd", "depth_fraction", "score"):
                    np.testing.assert_allclose(candidate[key], original["methods"]["reflect"][key], rtol=1e-12)
            peaks.append(dict(sectors=label, masked=masked, retained=len(lc.time),
                              removed=sum(len(c.time) for c in subset)-len(lc.time), peak=candidate))
            if compare_d:
                if not mask_d and peaks[-1] != controls[label]:
                    raise ValueError(f"c-only control changed in sector {label}")
                peaks[-1]["companions_masked"] = ["c", "d"] if mask_d else ["c"]
            timestamps.append(lc.time)
    blind = output/"blind-peaks.json"
    write_json(blind, dict(inputs=[dict(product=t["product"],sha256=h) for t,_,h in inputs], runs=peaks))

    with Path("reports/phase3/supplemental/observations.csv").open() as stream:
        ref = next(r for r in csv.DictReader(stream) if int(r["tic"]) == TIC and r["method"] == "reflect")
    assert ref["reference_time_system"] == "BJD-TDB"
    period, epoch = float(ref["reference_period_days"]), float(ref["reference_epoch_btjd"])
    results = []
    for row, time in zip(json.loads(blind.read_text())["runs"], timestamps, strict=True):
        peak = row["peak"]
        width = peak["duration_hours"] if ref["duration_fallback"] == "True" else float(ref["reference_duration_hours"])
        match = match_peak(time, peak, period, epoch, width/24, CONF["search"], CONF["evaluation"])
        results.append(dict(sectors=row["sectors"], masked=row["masked"], width_hours=width, **match))
        if compare_d:
            results[-1]["companions_masked"] = row["companions_masked"]
    write_json(output/"evaluation.json", dict(blind_sha256=digest(blind), reference_period_days=period,
               reference_epoch_btjd=epoch, duration_fallback=ref["duration_fallback"]=="True", runs=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-d", action="store_true", help="Compare c-only and c+d masks")
    main(compare_d=parser.parse_args().compare_d)
