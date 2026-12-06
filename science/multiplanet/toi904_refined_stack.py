"""Evaluate the sealed three-sector TOI-904 ephemeris on eight later sectors."""
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet import toi904_stack as baseline
from science.multiplanet.toi904_timing import GRID, TRAINING
from science.multiplanet.two_sector import read
from science.storage import digest, write_json

PROTOCOL = Path("experiments/phase6/toi904-refined-stack/PROTOCOL.md")
OUT = Path("reports/phase6/toi904-refined-stack")
CLOCK_FIELDS = ("period_days", "epoch_btjd", "duration_hours")


def compare(old, new, clocks):
    old_by_sector = {row["sector"]: row for row in old}
    rows = []
    p, e = (clocks["original"][key] for key in CLOCK_FIELDS[:2])
    rp, re = (clocks["refined"][key] for key in CLOCK_FIELDS[:2])
    for row in new:
        prior = old_by_sector[row["sector"]]
        cycle = round(((row["first_btjd"] + row["last_btjd"]) / 2 - e) / p)
        left, right = prior["samples"][0], row["samples"][0]
        rows.append(dict(sector=row["sector"], representative_cycle=cycle,
                         forecast_shift_minutes=float(1440 * ((re - e) + cycle * (rp - p))),
                         original_windows=left["count"], refined_windows=right["count"],
                         original_depth_ppm=left["median_ppm"], refined_depth_ppm=right["median_ppm"],
                         paired=prior["included"] and row["included"]))
    paired = [r["refined_depth_ppm"] - r["original_depth_ppm"] for r in rows if r["paired"]]
    difference = np.array(paired)
    estimate = None
    if len(difference):
        samples = np.random.default_rng(2026904).integers(len(difference), size=(10000, len(difference)))
        estimate = dict(sectors=len(difference), refined_minus_original_ppm=float(difference.mean()),
                        bootstrap95_ppm=np.percentile(difference[samples].mean(axis=1), [2.5, 97.5]).tolist())
    return rows, estimate


def main():
    plan = read(baseline.MANIFEST)
    receipts = read(baseline.RECEIPTS)
    original_file = baseline.OUT / "results.json"
    prior = read(original_file)
    training = read(TRAINING)
    if plan["sources"] != baseline.source_digests() or prior["manifest_sha256"] != digest(baseline.MANIFEST):
        raise ValueError("Frozen additional-sector inventory differs")
    if (training["grid_sha256"] != digest(GRID)
            or any(digest(Path(path)) != sha for path, sha in training["sources"].items())):
        raise ValueError("Frozen training provenance differs")
    if [row["sector"] for row in training["training"]] != [12, 13, 27]:
        raise ValueError("Unexpected clock training sectors")
    if prior["receipts_sha256"] != digest(baseline.RECEIPTS):
        raise ValueError("Frozen FITS receipts differ")
    specs = plan["products"]
    if [spec["sector"] for spec in specs] != [39, 61, 65, 66, 67, 88, 93, 94]:
        raise ValueError("Unexpected stack cohort")
    lookup = {row["product"]: row for row in receipts["records"]}
    target = baseline.target()
    clocks = {name: {k: source[k] for k in CLOCK_FIELDS}
              for name, source in (("original", training["original"]), ("refined", training["selected"]))}
    if clocks["original"] != plan["clock"]:
        raise ValueError("Original clock changed")
    old, refined = [], []
    for spec, archived in zip(specs, prior["added"], strict=True):
        receipt = lookup[spec["product"]]
        replay = baseline.measure_sector(spec, baseline.CACHE, target, receipt)
        if replay != archived:
            raise ValueError(f"Original controls differ in sector {spec['sector']}")
        result = baseline.measure_sector(spec, baseline.CACHE, dict(target, peak=clocks["refined"]), receipt)
        if (replay["retained"], replay["sha256"]) != (result["retained"], result["sha256"]):
            raise ValueError("Refined fit changed the cadence selection")
        old.append(replay)
        refined.append(result)
    original_stack = baseline.stack(old)
    if original_stack != prior["primary"]:
        raise ValueError("Original stack did not reproduce")
    refined_stack = baseline.stack(refined)
    by_sector, change = compare(old, refined, clocks)
    table = [dict(sector=row["sector"], phase_index=i, phase_fraction=i / 64,
                  windows=entry["count"], median_ppm=entry["median_ppm"], contrast=entry["contrast"])
             for row in refined for i, entry in enumerate(row["samples"])]
    write_table(OUT / "sector-phases.csv", table)
    write_json(OUT / "results.json", dict(
        sha256={str(path): digest(path) for path in (PROTOCOL, TRAINING, baseline.MANIFEST,
                                                   baseline.RECEIPTS, original_file)},
        clocks=clocks, original=original_stack, refined=refined_stack, paired_difference=change,
        sector_comparison=by_sector, refined_sector_results=refined))


if __name__ == "__main__":
    main()
