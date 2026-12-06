"""Replay two published extra-planet discoveries with withheld target ephemerides."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess
from science.catalogues.nasa import read_csv, tap
from science.data_access.tess import fetch
from science.multiplanet.archival_inventory import select_clocks
from science.multiplanet.archival_search import scan, score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_bytes, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/discovery-controls")
OUT = Path("reports/phase6/discovery-controls")
CACHE = Path("data/phase6-discovery-controls")
MANIFEST = BASE / "manifest.json"
SEALED = OUT / "blind.json"


def prepare(host, spec):
    obs, receipt = fetch(spec, CACHE, offline=True)
    lc, _ = preprocess(obs, CONF, "reflect")
    keep, _, flags = companion_windows(lc.time, host)
    if not keep.any():
        raise ValueError("Insufficient unmasked cadences")
    return subset(lc, keep), dict(sector=spec["sector"], sha256=receipt["sha256"],
                                  retained=int(keep.sum()), total=len(keep), mask_flags=flags)


def near(epoch, period, time):
    return epoch + round((time - epoch) / period) * period


def close(p, other):
    return abs(p / other - 1) <= .01


def pairs(rows):
    pair_rows = []
    for (i, a), (j, b) in product(*(enumerate(row["peaks"], 1) for row in rows)):
        pa, pb = a["period_days"], b["period_days"]
        if not close(pa, pb) or not close(pb, pa):
            continue
        start = near(a["epoch_btjd"], pa, rows[0]["midt"])
        end = near(b["epoch_btjd"], pb, rows[1]["midt"])
        cycles = round((end - start) / ((pa + pb) / 2))
        period = (end - start) / cycles if cycles > 0 else 0
        if period > 0 and all(close(period, p) for p in (pa, pb)):
            pair_rows.append(dict(ranks=[i, j], cycles=cycles, period_days=period, epoch_btjd=start,
                                  duration_hours=(a["duration_hours"] + b["duration_hours"]) / 2,
                                  smaller_score=min(a["score"], b["score"])))
    return sorted(pair_rows, key=lambda r: (-r["smaller_score"], r["ranks"]))


def blind(hosts):
    summary = []
    for host in hosts:
        rows = []
        for spec in host["products"][:2]:
            curve, receipt = prepare(host, spec)
            peaks, grid = scan(curve)
            rows.append(dict(coverage=receipt, midt=float(np.median(curve.time)), peaks=peaks, grid_count=grid))
            print(host["host"], spec["sector"], flush=True)
        linked = pairs(rows)
        summary.append(dict(host=host["host"], training=rows, pairs=linked, forecast=linked[0] if linked else None))
    write_json(SEALED, dict(manifest_sha256=digest(MANIFEST), hosts=summary))


def reference():
    fields = ("hostname,pl_name,default_flag,pl_orbper,pl_orbpererr1,pl_orbpererr2,"
              "pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_trandur,pl_tsystemref,pl_refname")
    data, url = tap(f"select {fields} from ps where pl_name in ('TOI-237 c','TOI-4336 A c')")
    write_bytes(OUT / "references.csv", data)
    write_json(OUT / "reference-receipt.json", dict(url=url, sha256=digest(OUT / "references.csv")))


def accuracy(peak, clock, times):
    p, e = peak["period_days"], peak["epoch_btjd"]
    errors = []
    for time in times:
        predicted = near(e, p, time)
        errors.append((predicted - near(clock["epoch"], clock["period"], predicted)) * 1440)
    period_match = close(p, clock["period"])
    return dict(period_match=period_match, residual_minutes=errors,
                matched=period_match and all(abs(x) <= clock["hours"] * 30 for x in errors))


def evaluate(hosts):
    sealed = read(SEALED)
    if sealed["manifest_sha256"] != digest(MANIFEST):
        raise ValueError("Product manifest changed")
    ref_path = OUT / "references.csv"
    if read(OUT / "reference-receipt.json")["sha256"] != digest(ref_path):
        raise ValueError("Published clock snapshot differs")
    refs = read_csv(ref_path.read_bytes())
    rows = []
    for host, record in zip(hosts, sealed["hosts"], strict=True):
        if host["host"] != record["host"]:
            raise ValueError("Control host changed")
        clock, = select_clocks([r for r in refs if r["hostname"] == host["host"]])
        top = [dict(sector=r["coverage"]["sector"], **accuracy(r["peaks"][0], clock, [r["midt"]]))
               for r in record["training"]]
        forecast = record["forecast"]
        result = dict(host=host["host"], reference=clock, top_single_sector=top)
        if forecast is None:
            rows.append(dict(result, outcome="no compatible early peak pair"))
            continue
        verdict = accuracy(forecast, clock, [r["midt"] for r in record["training"]])
        curve, receipt = prepare(host, host["products"][2])
        shifted = [score(curve, forecast, i / 64) for i in range(64)]
        held = shifted[0]
        status = ("insufficient reserved coverage" if held["count"] < 3 else
                  "matched forecast repeated" if verdict["matched"] and held["passes"] else
                  "wrong-clock forecast repeated" if held["passes"] else "did not pass reserved repeat threshold")
        reference_peak = dict(period_days=clock["period"], epoch_btjd=clock["epoch"], duration_hours=clock["hours"])
        rows.append(dict(result, outcome=status, forecast=forecast, early_comparison=verdict,
                         holdout_coverage=receipt, holdout=held, phase_rank=phase_rank(
                             [valid_depth(row) for row in shifted]), phase_controls=shifted,
                         holdout_at_reference_for_diagnosis=score(curve, reference_peak)))
    write_json(OUT / "evaluation.json", dict(blind_sha256=digest(SEALED), results=rows))


def download(hosts, held):
    specs = [spec for host in hosts for spec in (host["products"][2:] if held else host["products"][:2])]
    with ThreadPoolExecutor(max_workers=4) as pool:
        receipts = list(pool.map(lambda spec: fetch(spec, CACHE)[1], specs))
    write_json(OUT / ("reserved-receipts.json" if held else "search-receipts.json"), receipts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "blind", "reveal", "evaluate"))
    action = parser.parse_args().stage
    hosts = read(MANIFEST)["hosts"]
    if action == "download":
        download(hosts, False)
    elif action == "blind":
        blind(hosts)
    else:
        if not SEALED.exists() or read(SEALED)["manifest_sha256"] != digest(MANIFEST):
            raise ValueError("Seal training predictions before opening the reference or reserved FITS")
        if action == "reveal":
            reference()
            download(hosts, True)
        else:
            evaluate(hosts)
