"""Compare two archived rank-one clocks against phases in previously reserved sectors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.multiplanet.archival_search import COHORT, PEAKS, score
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

PROTOCOL = Path("experiments/phase6/archival-weak-repeat/PROTOCOL.md")
MANIFEST = PROTOCOL.with_name("forecasts.json")
ORIGINAL = PEAKS.with_name("later-results.json")
CACHE = Path("data/phase6-archival-weak-repeat")
OUT = Path("reports/phase6/archival-weak-repeat")


def source_digests():
    return {str(path): digest(path) for path in (PROTOCOL, COHORT, PEAKS, ORIGINAL)}


def freeze():
    early = read(PEAKS)
    hosts = {row["host"]: row for row in read(COHORT)["hosts"] if row["status"] == "selected"}
    historical = {row["host"]: row for row in read(ORIGINAL)["hosts"]}
    if early["cohort_sha256"] != digest(COHORT) or read(ORIGINAL)["early_sha256"] != digest(PEAKS):
        raise ValueError("Original archival input mismatches")
    targets = []
    for row in early["hosts"]:
        host = hosts[row["host"]]
        rank_one = row["peaks"][0]
        repeat = host["products"][2:4]
        if row["forecast"] is not None or [s["sector"] for s in repeat] != historical[row["host"]]["reserved"]:
            raise ValueError("Original gate or reservation does not match the follow-up")
        targets.append(dict(host=row["host"], peak_rank=1, peak=rank_one,
                            companions=host["companions"], products=repeat))
    write_json(MANIFEST, dict(sources=source_digests(), targets=targets))


def phase_rank(values):
    observed = values[0]
    valid = [value for value in values if value is not None]
    rank = None if observed is None else sum(value >= observed for value in valid)
    return dict(statistic_ppm=observed, valid_offsets=len(valid), rank=rank,
                tail_fraction=None if rank is None else rank / len(valid))


def prepare(spec, target, receipt):
    observation, provenance = fetch(spec, CACHE, offline=True)
    if provenance != receipt:
        raise ValueError("FITS provenance differs from frozen receipt")
    curve, _ = preprocess(observation, CONF, "reflect")
    keep, _, flags = companion_windows(curve.time, target)
    if not keep.any():
        raise ValueError("Companion mask removed every cadence")
    info = dict(sector=spec["sector"], sha256=provenance["sha256"], total=len(keep),
                retained=int(keep.sum()), flags=flags, crowdsap=observation.headers.get("CROWDSAP"))
    return subset(curve, keep), info


def valid_depth(row):
    return row["median_ppm"] if row["count"] >= 3 else None


def evaluate(target, receipts):
    curves, coverage = [], []
    for spec in target["products"]:
        curve, info = prepare(spec, target, receipts[spec["product"]])
        curves.append(curve)
        coverage.append(info)
    controls = []
    for i in range(64):
        phase = i / 64
        recorded = [score(curve, target["peak"], phase) for curve in curves]
        depths = [valid_depth(row) for row in recorded]
        controls.append(dict(phase=phase, sectors=recorded,
                             joint_ppm=sum(depths) if None not in depths else None))
    on = controls[0]["sectors"]
    sector_results = []
    for i, (info, observed) in enumerate(zip(coverage, on, strict=True)):
        statistic = phase_rank([valid_depth(c["sectors"][i]) for c in controls])
        sector_results.append(dict(coverage=info, observed=observed, rank=statistic))
    joint = phase_rank([c["joint_ppm"] for c in controls])
    if joint["rank"] is None or joint["valid_offsets"] < 40:
        status = "insufficient coverage"
    elif all(row["passes"] for row in on) and joint["tail_fraction"] <= .025:
        status = "supports frozen clock"
    else:
        status = "did not repeat at frozen clock"
    keys = ("period_days", "epoch_btjd", "duration_hours")
    return dict(host=target["host"], clock={k: target["peak"][k] for k in keys},
                outcome=status, sectors=sector_results, joint=joint, phase_controls=controls)


def main(stage):
    if stage == "freeze":
        freeze()
        return
    plan = read(MANIFEST)
    if plan["sources"] != source_digests():
        raise ValueError("Frozen protocol or original inputs changed")
    receipt_file = OUT / "receipts.json"
    if stage == "download":
        specs = [spec for target in plan["targets"] for spec in target["products"]]
        def download(spec):
            return fetch(spec, CACHE)[1]
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(download, specs))
        write_json(receipt_file, dict(manifest_sha256=digest(MANIFEST),
                                     products={row["product"]: row for row in results}))
        return
    receipts = read(receipt_file)
    if receipts["manifest_sha256"] != digest(MANIFEST):
        raise ValueError("Acquisition manifest changed")
    rows = [evaluate(target, receipts["products"]) for target in plan["targets"]]
    write_json(OUT / "results.json", dict(manifest_sha256=digest(MANIFEST),
                                        receipts_sha256=digest(receipt_file), hosts=rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "download", "evaluate"))
    main(parser.parse_args().stage)
