"""Seal sampling coverage before evaluating the frozen HD 23472 clock."""
import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from requests import RequestException

from science.benchmark.run import CONFIG, preprocess
from science.data_access.tess import fetch
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank
from science.multiplanet.residual_search import MANIFEST, WEAK_OUT
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.drift import events
from science.vetting.phase4 import CONF

HOST = "HD 23472"
TIC = 425997655
BASE = Path("experiments/phase6/hd23472-frozen-repeat")
INVENTORY = BASE / "inventory.json"
OUT = Path("reports/phase6/hd23472-frozen-repeat")
COVERAGE = OUT / "coverage.json"
CACHE = Path("data/phase6-hd23472-frozen-repeat")
PHASE_COUNT = 128


def inputs():
    weak = read(WEAK_OUT / "forecasts.json")
    considered = read(WEAK_OUT / "validation.json")
    host = next(row for row in read(MANIFEST)["hosts"] if row["host"] == HOST)
    if (host["tic"] != TIC or weak["manifest_sha256"] != digest(MANIFEST) or
            considered["forecasts_sha256"] != digest(WEAK_OUT / "forecasts.json")):
        raise ValueError("Original HD 23472 provenance differs")
    peak = next(row["forecast"] for row in weak["hosts"] if row["host"] == HOST)
    status = next(row["status"] for row in considered["hosts"] if row["host"] == HOST)
    if status != "insufficient coverage":
        raise ValueError("Expected the original test to be inconclusive")
    clock = {key: peak[key] for key in ("period_days", "epoch_btjd", "duration_hours")}
    return host, clock


def fingerprints():
    paths = (BASE / "PROTOCOL.md", INVENTORY, MANIFEST, CONFIG,
             WEAK_OUT / "forecasts.json", WEAK_OUT / "validation.json")
    return {str(path): digest(path) for path in paths}


def masked_times(obs, host):
    flux = CONF["preprocessing"]["flux"]
    photometry = obs.photometry
    valid = ((obs.quality == 0) & np.isfinite(obs.time) & np.isfinite(photometry[flux]) &
             np.isfinite(photometry[flux + "_ERR"]) & (photometry[flux + "_ERR"] > 0))
    time = np.sort(obs.time[valid])
    keep, _, flags = companion_windows(time, host)
    return time[keep], len(time), flags


def observe_coverage(spec, host, clock):
    try:
        obs, meta = fetch(spec, CACHE)
        time, accepted, flags = masked_times(obs, host)
        zeros = np.zeros_like(time)
        period = clock["period_days"]
        cycles = [[cycle for cycle, _ in events(time, zeros, period,
                   clock["epoch_btjd"] + period * i / PHASE_COUNT, clock["duration_hours"] / 24)]
                  for i in range(PHASE_COUNT)]
        return dict(spec=spec, receipt=meta, quality_available_cadences=accepted,
                    retained_cadences=len(time), mask_flags=flags, cycles=cycles)
    except (ValueError, OSError, RequestException) as exc:
        return dict(spec=spec, error=str(exc))


def seal_coverage():
    if COVERAGE.exists():
        raise ValueError("Coverage already sealed; use the archived file for replay")
    host, clock = inputs()
    used = {s["sector"] for s in host["training_specs"] + host["reserved_specs"]}
    pattern = re.compile(rf"-s(\d{{4}})-{TIC:016d}-")
    for path in Path("data").rglob("*.fits"):
        if CACHE not in path.parents and (match := pattern.search(path.name)):
            used.add(int(match[1]))
    specs = [spec for spec in read(INVENTORY)["products"] if spec["sector"] > 29 and spec["sector"] not in used]
    with ThreadPoolExecutor(4) as pool:
        futures = [pool.submit(observe_coverage, spec, host, clock) for spec in specs]
        rows = [future.result() for future in futures]
    write_json(COVERAGE, dict(fingerprints=fingerprints(), clock=clock, excluded_used_sectors=sorted(used),
                             sectors=rows))
    for row in rows:
        print(row["spec"]["sector"], len(row["cycles"][0]) if "cycles" in row else row["error"], flush=True)


def measure_sector(row, host, clock):
    spec = row["spec"]
    obs, receipt = fetch(spec, CACHE, offline=True)
    if receipt["sha256"] != row["receipt"]["sha256"]:
        raise ValueError("FITS changed after the coverage seal")
    curve, _ = preprocess(obs, CONF, "reflect")
    keep, _, _ = companion_windows(curve.time, host)
    residual = subset(curve, keep)
    if len(residual.time) != row["retained_cadences"]:
        raise ValueError(f'Photometric cadence selection changed in sector {spec["sector"]}')
    values = [score(residual, clock, i / PHASE_COUNT) for i in range(PHASE_COUNT)]
    if [value["cycles"] for value in values] != row["cycles"]:
        raise ValueError(f'Photometric windows changed in sector {spec["sector"]}')
    return dict(sector=spec["sector"], measurements=values)


def evaluate():
    host, clock = inputs()
    coverage = read(COVERAGE)
    if coverage["fingerprints"] != fingerprints() or coverage["clock"] != clock:
        raise ValueError("Frozen coverage sources changed")
    rows = [measure_sector(row, host, clock) for row in coverage["sectors"] if "receipt" in row]
    controls = []
    for i in range(PHASE_COUNT):
        usable = [row for row in rows if row["measurements"][i]["count"] >= 3]
        depths = [row["measurements"][i]["median_ppm"] for row in usable]
        controls.append(dict(phase=i / PHASE_COUNT, sectors=[row["sector"] for row in usable],
                             depth_ppm=float(np.median(depths)) if len(depths) >= 3 else None))
    ranking = phase_rank([row["depth_ppm"] for row in controls])
    usable = [row["measurements"][0] for row in rows if row["measurements"][0]["count"] >= 3]
    positive = sum(row["median_ppm"] > 0 for row in usable)
    contrast = sum(row["contrast"] is not None and row["contrast"] >= 1 for row in usable)
    if ranking["rank"] is None or ranking["valid_offsets"] < 96:
        outcome = "insufficient coverage"
    elif ranking["tail_fraction"] <= .05 and positive > len(usable) / 2 and contrast >= 2:
        outcome = "supports frozen clock"
    else:
        outcome = "repeat screen failed"
    write_json(OUT / "results.json", dict(coverage_sha256=digest(COVERAGE), clock=clock, outcome=outcome,
                 phase_rank=ranking, positive_sectors=positive, contrast_at_least_one_sectors=contrast,
                 controls=controls, sectors=rows))
    print(outcome, ranking, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("coverage", "evaluate"))
    if parser.parse_args().stage == "coverage":
        seal_coverage()
    else:
        evaluate()
