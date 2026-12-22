"""Screen the 13 fixed archive hosts and test sealed forecasts on reserved TESS sectors."""
import argparse
import re
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

from science.benchmark.run import CONFIG
from science.catalogues.nasa import read_csv, tap
from science.data_access.tess import fetch
from science.multiplanet.archival_inventory import select_clocks
from science.multiplanet.archival_search import combined, harmonics, scan, score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet import residual_search as residual
from science.multiplanet.two_sector import read
from science.storage import digest, write_bytes, write_json

BASE = Path("experiments/phase6/verified-host-search")
OUT = Path("reports/phase6/verified-host-search")
CACHE = Path("data/phase6-verified-host-search")
INVENTORY = Path("reports/phase6/discovery-strategy/verified-spoc-deliveries.json")
MANIFEST = BASE / "manifest.json"
FORECASTS = OUT / "forecasts.json"
RECEIPTS = OUT / "reserved-receipts.json"
PRIOR_ML_TICS = BASE / "prior-ml-tics.json"
PHASE3_RECEIPTS = Path("reports/phase3/acquisition.json")
SOURCES = (BASE / "PROTOCOL.md", INVENTORY, BASE / "catalogue.csv", CONFIG)
PHASES = 256


def hashes():
    return {str(path): digest(path) for path in SOURCES}


def prior_tics():
    prior = {int(match[1]) for path in Path("data").rglob("*.fits") if CACHE not in path.parents
             and (match := re.search(r"-s\d{4}-(\d{16})-", path.name))}
    for source in read(PRIOR_ML_TICS)["sources"]:
        tics = source["tics"]
        if len(tics) != source["count"] or sorted(set(tics)) != tics:
            raise ValueError("Invalid frozen ML target inventory")
        prior.update(tics)
    prior.update(int(row["tic"]) for row in read(PHASE3_RECEIPTS) if row.get("sha256"))
    for path in ("experiments/phase6/search.json", "experiments/phase6/fresh/manifest.json",
                 "experiments/phase6/discovery-controls/manifest.json"):
        doc = read(Path(path))
        rows = doc.get("hosts", doc.get("rows")) if isinstance(doc, dict) else doc
        for row in rows:
            if row.get("tic"):
                prior.add(int(row["tic"]))
    return prior


def acquire(spec):
    from requests import RequestException

    try:
        return fetch(spec, CACHE)[1]
    except (OSError, ValueError, RequestException) as exc:
        return dict(product=spec["product"], error=str(exc))


def screen():
    inventory = read(INVENTORY)
    roster = {(row["tic"], row["host"]): [] for row in inventory}
    for row in inventory:
        product = max(file["file"] for file in row["products"])
        roster[row["tic"], row["host"]].append(dict(tic=row["tic"], sector=row["sector"],
                                                 cadence_seconds=120, product=product))
    tics = ",".join(f"'TIC {tic}'" for tic, _ in roster)
    body, url = tap("SELECT hostname,pl_name,tic_id,default_flag,pl_orbper,pl_orbpererr1,"
                    "pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_trandur,"
                    f"pl_tsystemref,pl_refname FROM ps WHERE tran_flag=1 AND tic_id IN ({tics})")
    write_bytes(BASE / "catalogue.csv", body)
    catalogue = read_csv(body)
    prior = prior_tics()
    result = []
    jobs = []
    for (tic, name), products in sorted(roster.items()):
        products.sort(key=lambda item: item["sector"])
        clocks = select_clocks([row for row in catalogue if row["tic_id"] == f"TIC {tic}"])
        row = dict(host=name, tic=tic, verified_sectors=[spec["sector"] for spec in products], companions=clocks)
        result.append(row)
        split = next((products[i:i+5] for i in range(len(products)-4)
                      if products[i+1]["sector"] - products[i]["sector"] <= 2), None)
        if tic in prior:
            row["status"] = "prior project photometry"
        elif not clocks:
            row["status"] = "no complete confirmed BJD-TDB clock"
        elif split is None:
            row["status"] = "no compact discovery pair and three later deliveries"
        else:
            row.update(training_specs=split[:2], reserved_specs=split[2:])
            jobs.extend(row["training_specs"])
    with ThreadPoolExecutor(6) as pool:
        receipts = {record["product"]: record for record in pool.map(acquire, jobs)}
    for row in result:
        if "training_specs" not in row:
            continue
        files = [receipts[spec["product"]] for spec in row["training_specs"]]
        row["training_headers"] = files
        if any("error" in receipt for receipt in files):
            row["status"] = "discovery acquisition incomplete"
        elif all(receipt["fits_headers"].get("CROWDSAP", 0) >= .90 for receipt in files):
            row["status"] = "selected"
        else:
            row["status"] = "discovery crowding screen failed"
    history = {str(path): digest(path) for path in (PRIOR_ML_TICS, PHASE3_RECEIPTS)}
    write_json(MANIFEST, dict(sources={**hashes(), **history},
                              catalogue_url=url, hosts=result))
    for row in result:
        print(row["host"], row["status"], flush=True)


def discover(host):
    curves, coverage = residual.prepared(host, host["training_specs"], host["training_headers"], cache=CACHE)
    peaks, grid = scan(combined(curves))
    for peak in peaks:
        rows = [score(curve, peak) for curve in curves]
        known = harmonics(host, peak["period_days"])
        peak.update(training=rows, known_matches=known, eligible=bool(
            peak["score"] >= 5 and all(valid_depth(r) is not None and r["median_ppm"] > 0 for r in rows) and not known))
    print(host["host"], [(round(p["period_days"], 6), p["eligible"]) for p in peaks], flush=True)
    return dict(host=host["host"], coverage=coverage, grid=grid, peaks=peaks,
                forecast=next((peak for peak in peaks if peak["eligible"]), None))


def evaluate(host, peak, receipts, limit):
    curves, coverage = residual.prepared(host, host["reserved_specs"],
                                         [receipts[s["product"]] for s in host["reserved_specs"]], cache=CACHE)
    controls = []
    for phase in range(PHASES):
        rows = [score(curve, peak, phase / PHASES) for curve in curves]
        depths = [valid_depth(r) for r in rows if r["count"] >= 3]
        controls.append(dict(phase=phase / PHASES, sectors=rows,
                             median_ppm=float(np.median(depths)) if len(depths) >= 2 else None))
    rank = phase_rank([row["median_ppm"] for row in controls])
    on = [row for row in controls[0]["sectors"] if row["count"] >= 3]
    if rank["rank"] is None or rank["valid_offsets"] < 192:
        status = "insufficient coverage"
    elif (rank["tail_fraction"] <= limit and all(r["median_ppm"] > 0 for r in on) and
          sum(r["contrast"] is not None and r["contrast"] >= 1 for r in on) >= 2):
        status = "provisional repeat"
    else:
        status = "repeat screen failed"
    print(host["host"], status, rank, flush=True)
    return dict(host=host["host"], status=status, rank=rank, coverage=coverage, controls=controls)


def main(stage):
    if stage == "screen":
        screen()
        return
    plan = read(MANIFEST)
    expected = hashes()
    for path in (PRIOR_ML_TICS, PHASE3_RECEIPTS):
        if str(path) in plan["sources"]:
            expected[str(path)] = digest(path)
    if plan["sources"] != expected:
        raise ValueError("Frozen selection sources changed")
    hosts = [row for row in plan["hosts"] if row["status"] == "selected"]
    if stage == "search":
        with ProcessPoolExecutor(3) as pool:
            jobs = [pool.submit(residual.attempt, discover, host) for host in hosts]
            rows = [job.result() for job in jobs]
        write_json(FORECASTS, dict(manifest_sha256=digest(MANIFEST), hosts=rows))
        return
    saved = read(FORECASTS)
    if saved["manifest_sha256"] != digest(MANIFEST):
        raise ValueError("Frozen cohort changed")
    forecasts = {row["host"]: row["forecast"] for row in saved["hosts"] if row.get("forecast")}
    selected = [host for host in hosts if host["host"] in forecasts]
    if stage == "download":
        with ThreadPoolExecutor(6) as pool:
            records = list(pool.map(acquire, [spec for host in selected for spec in host["reserved_specs"]]))
        write_json(RECEIPTS, dict(forecasts_sha256=digest(FORECASTS), products=records))
        return
    reserved = read(RECEIPTS)
    if reserved["forecasts_sha256"] != digest(FORECASTS):
        raise ValueError("Sealed forecasts changed")
    receipts = {row["product"]: row for row in reserved["products"]}
    limit = .05 / len(forecasts) if forecasts else None
    rows = []
    for host in selected:
        errors = [receipts[s["product"]] for s in host["reserved_specs"] if "error" in receipts[s["product"]]]
        rows.append(dict(host=host["host"], status="acquisition incomplete", errors=errors) if errors
                    else residual.attempt(evaluate, host, forecasts[host["host"]], receipts, limit))
    write_json(OUT / "validation.json", dict(forecasts_sha256=digest(FORECASTS),
               receipts_sha256=digest(RECEIPTS), phase_tail_limit=limit, hosts=rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("screen", "search", "download", "evaluate"))
    main(parser.parse_args().stage)
