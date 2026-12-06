"""Stack additional two-minute SPOC TOI-904 sectors at its archived residual clock."""
import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import (
    CACHE as OLD_CACHE, MANIFEST as OLD_MANIFEST, OUT as OLD_OUT, phase_rank, valid_depth,
)
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/toi904-stack")
OUT = Path("reports/phase6/toi904-stack")
CACHE = Path("data/phase6-toi904-stack")
INVENTORY = BASE / "mast-inventory.json"
MANIFEST = BASE / "manifest.json"
RECEIPTS = OUT / "receipts.json"
USED = {12, 13, 27, 38}
PATTERN = re.compile(r"tess\d{13}-s(\d{4})-0000000261257684-(\d{4})-s")
OFFSETS = range(64)


def target():
    return next(row for row in read(OLD_MANIFEST)["targets"] if row["host"] == "TOI-904")


def source_digests():
    return {str(path): digest(path) for path in (BASE / "PROTOCOL.md", INVENTORY, OLD_MANIFEST)}


def freeze():
    selected, excluded = {}, []
    for row in read(INVENTORY)["rows"]:
        match = PATTERN.fullmatch(row["obs_id"])
        if row["provenance_name"] != "SPOC" or row["dataRights"] != "PUBLIC" or row["t_exptime"] != 120 or match is None:
            excluded.append(dict(obs_id=row["obs_id"], reason="not a public single-sector two-minute SPOC light curve"))
            continue
        sector, version = map(int, match.groups())
        record = (version, row["obs_id"])
        if sector in selected:
            excluded.append(dict(obs_id=min(record, selected[sector])[1], reason="older duplicate delivery"))
        selected[sector] = max(record, selected.get(sector, record))
    missing = USED - set(selected)
    if missing:
        raise ValueError(f"Prior single-sector products missing from archive inventory: {sorted(missing)}")
    products = [dict(sector=sector, tic=261257684, cadence_seconds=120, product=record[1] + "_lc.fits")
                for sector, record in sorted(selected.items()) if sector not in USED]
    write_json(MANIFEST, dict(sources=source_digests(), prior_sectors=sorted(USED), products=products,
                              excluded_inventory=excluded,
                              clock={key: target()["peak"][key] for key in ("period_days", "epoch_btjd", "duration_hours")}))


def download(plan):
    def acquire(spec):
        try:
            return fetch(spec, CACHE)[1]
        except (OSError, ValueError, requests.RequestException) as exc:
            return dict(product=spec["product"], error=str(exc))
    with ThreadPoolExecutor(max_workers=6) as pool:
        records = list(pool.map(acquire, plan["products"]))
    write_json(RECEIPTS, dict(manifest_sha256=digest(MANIFEST), records=records))


def measure_sector(spec, cache, target_row, expected):
    observation, receipt = fetch(spec, cache, offline=True)
    if expected != receipt:
        raise ValueError("Photometry receipt differs")
    curve, _ = preprocess(observation, CONF, "reflect")
    keep, _, flags = companion_windows(curve.time, target_row)
    masked = subset(curve, keep)
    samples = [score(masked, target_row["peak"], index / 64) for index in OFFSETS]
    valid = [valid_depth(row) for row in samples]
    return dict(sector=spec["sector"], product=spec["product"], sha256=receipt["sha256"],
                retained=int(keep.sum()), total=len(keep), mask_flags=flags,
                first_btjd=float(masked.time[0]), last_btjd=float(masked.time[-1]),
                phase_rank=phase_rank(valid), included=None not in valid, samples=samples)


def stack(rows):
    used = [row for row in rows if row.get("included")]
    if not used:
        return dict(sectors=[], status="insufficient coverage")
    v = np.array([[s["median_ppm"] for s in row["samples"]] for row in used])
    n = len(v)
    common = phase_rank(v.mean(axis=0).tolist())
    depths = v[:, 0]
    phases = np.random.default_rng(904).integers(64, size=(9999, n))
    independent = v[np.arange(n), phases].mean(axis=1)
    fraction = (1 + int(np.count_nonzero(independent >= common["statistic_ppm"]))) / 10000
    indices = np.random.default_rng(2026904).integers(n, size=(10000, n))
    interval = np.percentile(depths[indices].mean(axis=1), [2.5, 97.5]).tolist()
    leave_one_out = {str(row["sector"]): float(np.delete(depths, i).mean()) for i, row in enumerate(used)} if n > 1 else {}
    passes = n >= 3 and common["tail_fraction"] <= .05 and fraction <= .05 and interval[0] > 0.
    return dict(sectors=[r["sector"] for r in used], windows=sum(r["samples"][0]["count"] for r in used),
                positive_sectors=int(np.count_nonzero(depths > 0)), common=common,
                phase_means=v.mean(axis=0).tolist(), independent_tail_fraction=fraction,
                sector_bootstrap95_ppm=interval, leave_one_out_ppm=leave_one_out,
                status=("insufficient coverage" if n < 3 else
                        "supports frozen phase" if passes else "no convincing repeat at frozen phase"))


def historical(target_row):
    receipts = read(OLD_OUT / "receipts.json")["products"]
    archived = next(row for row in read(OLD_OUT / "results.json")["hosts"] if row["host"] == "TOI-904")
    rows = []
    for i, spec in enumerate(target_row["products"]):
        row = measure_sector(spec, OLD_CACHE, target_row, receipts[spec["product"]])
        if [r["sectors"][i] for r in archived["phase_controls"]] != row["samples"]:
            raise ValueError("Historical TOI-904 phase controls differ")
        rows.append(row)
    return rows


def evaluate(plan):
    target_row = target()
    receipts = read(RECEIPTS)
    if receipts["manifest_sha256"] != digest(MANIFEST):
        raise ValueError("Frozen stack products changed")
    lookup = {r["product"]: r for r in receipts["records"]}
    new_rows = []
    for spec in plan["products"]:
        expected = lookup[spec["product"]]
        if "error" in expected:
            new_rows.append(dict(sector=spec["sector"], included=False, error=expected["error"]))
            continue
        new_rows.append(measure_sector(spec, CACHE, target_row, expected))
    prior = historical(target_row)
    main_result = stack(new_rows)
    combined = stack(prior + new_rows)
    table = [dict(sector=r["sector"], phase_index=i, phase_fraction=i / 64,
                  windows=entry["count"], median_ppm=entry["median_ppm"], contrast=entry["contrast"])
             for r in prior + new_rows for i, entry in enumerate(r.get("samples", []))]
    write_table(OUT / "sector-phases.csv", table)
    write_json(OUT / "results.json", dict(manifest_sha256=digest(MANIFEST), receipts_sha256=digest(RECEIPTS),
               original_results_sha256=digest(OLD_OUT / "results.json"), added=new_rows, historical=prior,
               primary=main_result, descriptive_all_post_search=combined))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "download", "evaluate"))
    stage = parser.parse_args().stage
    if stage == "freeze":
        freeze()
    else:
        plan = read(MANIFEST)
        if plan["sources"] != source_digests():
            raise ValueError("Frozen stack inputs changed")
        (download if stage == "download" else evaluate)(plan)
