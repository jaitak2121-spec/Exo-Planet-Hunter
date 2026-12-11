"""Search a frozen cohort and validate clocks on three reserved sectors."""
import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from requests import RequestException

from science.benchmark.run import preprocess
from science.catalogues.nasa import read_csv, tap
from science.data_access.tess import fetch
from science.multiplanet.archival_inventory import products, select_clocks
from science.multiplanet.archival_search import combined, harmonics, scan, score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_bytes, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/residual-search-expanded")
OUT = Path("reports/phase6/residual-search-expanded")
CACHE = Path("data/phase6-residual-search-expanded")
PROTOCOL = BASE / "PROTOCOL.md"
MANIFEST = BASE / "manifest.json"
FORECASTS = OUT / "forecasts.json"
WEAK_PROTOCOL = BASE.with_name("residual-search-weak") / "PROTOCOL.md"
WEAK_OUT = OUT.with_name("residual-search-weak")
POOL = ("TOI-270", "TOI-1235", "TOI-1233", "TOI-125", "TOI-178", "TOI-431",
        "TOI-500", "TOI-561", "TOI-763", "TOI-836", "TOI-1064", "TOI-1201",
        "TOI-1246", "TOI-1468", "TOI-2076", "TOI-2084", "TOI-2095", "TOI-2136",
        "TOI-2202", "TOI-2525", "TOI-2709", "TOI-451", "TOI-1136", "TOI-174",
        "HD 108236", "HD 15337", "HD 21749", "HD 63433", "LTT 1445 A", "L 98-59")


def inventory():
    fields = ("hostname,pl_name,tic_id,default_flag,pl_orbper,pl_orbpererr1,"
              "pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_trandur,pl_tsystemref,pl_refname")
    prior = {int(match[1]) for p in Path("data").rglob("*.fits") if CACHE not in p.parents
             and (match := re.search(r"-s\d{4}-(\d{16})-", p.name))}
    phase = BASE.parent
    prior_names = set(POOL) | set(read(phase / "systems.json"))
    for name in ("cross-system/manifest.json", "search.json", "fresh/manifest.json",
                 "discovery-controls/manifest.json", "archival-pilot/cohort.json"):
        manifest = read(phase / name)
        hosts = manifest["hosts"] if isinstance(manifest, dict) else manifest
        for host in hosts:
            label = host.get("host") or host.get("hostname")
            if label:
                prior_names.add(label)
            if host.get("tic"):
                prior.add(int(host["tic"]))
    targets = {}
    for row in read_csv((BASE / "universe.csv").read_bytes()):
        if row["hostname"] not in prior_names and int(row["tic_id"].split()[-1]) not in prior:
            targets.setdefault(row["hostname"], row["tmag"])
        if len(targets) == 80:
            break
    names = ",".join("'" + name.replace("'", "''") + "'" for name in targets)
    body, url = tap(f"SELECT {fields} FROM ps WHERE tran_flag=1 AND hostname IN ({names})")
    catalogue = BASE / "catalogue.csv"
    write_bytes(catalogue, body)
    rows = read_csv(body)
    roster = []
    for name in targets:
        matches = [row for row in rows if row["hostname"] == name]
        tics = {int(row["tic_id"].split()[-1]) for row in matches if row["tic_id"]}
        tic = next(iter(tics)) if len(tics) == 1 else None
        clocks = select_clocks(matches)
        eligible = tic is not None and tic not in prior and len(clocks) >= 2
        roster.append(dict(host=name, tic=tic, tmag=float(targets[name]), companions=clocks,
                           status="metadata eligible" if eligible else "prior use or incomplete catalogue"))

    def get_sectors(host):
        if host["status"] == "metadata eligible":
            try:
                host["available"] = products(host["tic"])
            except (ValueError, OSError, RequestException) as exc:
                host.update(status="coverage query incomplete", error=str(exc))

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get_sectors, roster))
        selected = 0
        for host in roster:
            available = host.get("available", [])
            bundle = next((available[i:i + 6] for i in range(len(available) - 5)
                           if available[i + 2]["sector"] - available[i]["sector"] <= 16), None)
            if "available" not in host:
                continue
            if bundle is None:
                host["status"] = "no eligible six-sector split"
                continue
            host["training_specs"], host["reserved_specs"] = bundle[:3], bundle[3:]
            if selected == 4:
                host["status"] = "cohort cap reached"
                continue
            try:
                receipts = list(pool.map(lambda spec: fetch(spec, CACHE), bundle[:3]))
            except (ValueError, OSError, RequestException) as exc:
                host.update(status="discovery product incomplete", error=str(exc))
                print(host["host"], host["status"], flush=True)
                continue
            crowd = [obs.headers.get("CROWDSAP") for obs, _ in receipts]
            host["training_headers"] = [dict(crowdsap=value, sha256=receipt["sha256"])
                                        for value, (_, receipt) in zip(crowd, receipts, strict=True)]
            if all(value is not None and value >= .90 for value in crowd):
                host["status"] = "selected"
                selected += 1
            else:
                host["status"] = "discovery crowding screen failed"
            print(host["host"], host["status"], flush=True)
    write_json(MANIFEST, dict(protocol_sha256=digest(PROTOCOL), catalogue_url=url,
                              catalogue_sha256=digest(catalogue), prior_cache_tics=sorted(prior), excluded_names=sorted(prior_names), hosts=roster))


def prepared(host, specs, expected=None, *, cache=CACHE):
    curves, coverage = [], []
    for i, spec in enumerate(specs):
        obs, receipt = fetch(spec, cache, offline=True)
        if expected and receipt["sha256"] != expected[i]["sha256"]:
            raise ValueError("Discovery FITS changed")
        curve, _ = preprocess(obs, CONF, "reflect")
        keep, _, flags = companion_windows(curve.time, host)
        if keep.sum() < 10:
            raise ValueError(f'Insufficient residual cadences in sector {spec["sector"]}')
        curves.append(subset(curve, keep))
        coverage.append(dict(sector=spec["sector"], sha256=receipt["sha256"],
                             retained=int(keep.sum()), cadences=len(keep), mask_flags=flags))
    return curves, coverage


def discover(host):
    curves, coverage = prepared(host, host["training_specs"], host["training_headers"])
    peaks, count = scan(combined(curves))
    for peak in peaks:
        metrics = [score(curve, peak) for curve in curves]
        known = harmonics(host, peak["period_days"])
        positive = sum(valid_depth(row) is not None and row["median_ppm"] > 0 for row in metrics)
        peak.update(training=metrics, known_matches=known,
                    eligible=bool(peak["score"] >= 7 and positive >= 2 and not known))
    print(host["host"], [(round(p["period_days"], 5), p["eligible"]) for p in peaks], flush=True)
    return dict(host=host["host"], coverage=coverage, grid=count, peaks=peaks,
                forecast=next((p for p in peaks if p["eligible"]), None))


def validate(host, peak, limit):
    curves, coverage = prepared(host, host["reserved_specs"])
    controls = [[score(curve, peak, phase / 128) for curve in curves] for phase in range(128)]
    statistic = []
    for phase in controls:
        depths = [valid_depth(row) for row in phase]
        statistic.append(None if None in depths else float(np.median(depths)))
    rank = phase_rank(statistic)
    if rank["rank"] is None or rank["valid_offsets"] < 96:
        status = "insufficient coverage"
    elif (rank["tail_fraction"] <= limit and
          all(row["median_ppm"] > 0 for row in controls[0]) and
          sum(row["contrast"] is not None and row["contrast"] >= 1 for row in controls[0]) >= 2):
        status = "screen passed"
    else:
        status = "repeat screen failed"
    print(host["host"], status, rank, flush=True)
    return dict(host=host["host"], status=status, rank=rank, coverage=coverage, phase_controls=controls)


def attempt(fn, host, *args):
    try:
        return fn(host, *args)
    except (ValueError, OSError) as exc:
        return dict(host=host["host"], status="incomplete", error=str(exc))


def freeze_weak(primary):
    if any(row.get("forecast") for row in primary["hosts"]):
        raise ValueError("Primary search advanced a forecast")
    forecasts = []
    for row in primary["hosts"]:
        usable = (peak for peak in row.get("peaks", []) if not peak["known_matches"] and
                  sum(valid_depth(event) is not None and event["median_ppm"] > 0
                      for event in peak["training"]) >= 2)
        forecasts.append(dict(host=row["host"], forecast=next(usable, None)))
    write_json(WEAK_OUT / "forecasts.json", dict(manifest_sha256=digest(MANIFEST),
               primary_sha256=digest(FORECASTS), protocol_sha256=digest(WEAK_PROTOCOL), hosts=forecasts))


def main(stage, weak=False):
    if stage == "inventory":
        inventory()
        return
    plan = read(MANIFEST)
    if plan["protocol_sha256"] != digest(PROTOCOL) or plan["catalogue_sha256"] != digest(BASE / "catalogue.csv"):
        raise ValueError("Frozen selection inputs changed")
    hosts = [host for host in plan["hosts"] if host["status"] == "selected"]
    if stage == "download-training":
        specs = [spec for host in hosts for spec in host["training_specs"]]
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda spec: fetch(spec, CACHE), specs))
        return
    if stage == "search":
        write_json(FORECASTS, dict(manifest_sha256=digest(MANIFEST),
                                   hosts=[attempt(discover, host) for host in hosts]))
        return
    primary = read(FORECASTS)
    if primary["manifest_sha256"] != digest(MANIFEST):
        raise ValueError("Frozen manifest changed")
    if stage == "freeze-weak":
        freeze_weak(primary)
        return
    out = WEAK_OUT if weak else OUT
    forecast_path = out / "forecasts.json"
    forecasts = read(forecast_path) if weak else primary
    if weak and (forecasts["primary_sha256"] != digest(FORECASTS) or
                 forecasts["protocol_sha256"] != digest(WEAK_PROTOCOL) or
                 forecasts["manifest_sha256"] != digest(MANIFEST)):
        raise ValueError("Frozen weak-peak inputs changed")
    selected = {row["host"]: row["forecast"] for row in forecasts["hosts"] if row.get("forecast")}
    if stage == "download":
        specs = [spec for host in hosts if host["host"] in selected for spec in host["reserved_specs"]]
        with ThreadPoolExecutor(4) as pool:
            receipts = list(pool.map(lambda spec: fetch(spec, CACHE)[1], specs))
        write_json(out / "reserved-receipts.json", dict(forecasts_sha256=digest(forecast_path), products=receipts))
        return
    receipts = out / "reserved-receipts.json"
    receipt_data = read(receipts)
    if receipt_data["forecasts_sha256"] != digest(forecast_path):
        raise ValueError("Frozen forecasts changed")
    expected = {row["product"]: row["sha256"] for row in receipt_data["products"]}
    for host in hosts:
        if host["host"] in selected:
            for spec in host["reserved_specs"]:
                if digest(CACHE / spec["product"]) != expected[spec["product"]]:
                    raise ValueError("Reserved FITS changed")
    limit = .05 / len(selected) if selected else None
    results = [attempt(validate, host, selected[host["host"]], limit) if host["host"] in selected
               else dict(host=host["host"], status="no forecast advanced") for host in hosts]
    write_json(out / "validation.json", dict(forecasts_sha256=digest(forecast_path),
                 receipts_sha256=digest(receipts), phase_tail_limit=limit, hosts=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("inventory", "download-training", "search", "freeze-weak",
                                         "download", "evaluate"))
    parser.add_argument("--weak", action="store_true", help="Use the separately frozen weak forecasts")
    args = parser.parse_args()
    main(args.stage, args.weak)
