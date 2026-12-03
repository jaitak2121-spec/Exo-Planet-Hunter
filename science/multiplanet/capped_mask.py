"""Single capped-mask intervention on the four previously empty residuals."""
import argparse
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.detection.bls import phase_days, search
from science.multiplanet import cross_system as cohort
from science.multiplanet.search import bls, subset
from science.multiplanet.toi1130_cycles import local_center
from science.vetting.phase4 import CONF

OUT = Path("reports/phase6/capped-mask")
HOSTS = {"TOI-1749", "TOI-2096", "TOI-451", "TOI-561"}


def cap_mask(time, peak):
    period = peak["period_days"]
    phase = abs(phase_days(time, period, peak["epoch_btjd"]))
    original = peak["duration_hours"] / 24
    width = min(original, 0.1 * period)
    keep = phase > width
    return keep, dict(original_half_width_days=original, capped_half_width_days=width,
                      samples=len(time), original_retained=int(sum(phase > original)),
                      capped_retained=int(sum(keep)))


def find_peak(lc, anchor):
    if anchor is None:
        return bls(lc)[0]
    grid = anchor * np.linspace(.98, 1.02, 401)
    return search(lc, CONF["search"], period_grid=grid)[0]


def extract(lc, anchors=None):
    result = dict(events=[])
    try:
        strong = find_peak(lc, None if anchors is None else anchors[0])
        keep, audit = cap_mask(lc.time, strong)
        result.update(strong=strong, mask=audit)
        residual = subset(lc, keep)
        peak = find_peak(residual, None if anchors is None else anchors[1])
        result["residual"] = peak
        t, period = peak["epoch_btjd"], peak["period_days"]
        width = peak["duration_hours"] / 24
        bounds = lc.time if anchors is None else residual.time
        if anchors is None:
            cycles = range(int(np.ceil((bounds[0]-t)/period)), int(np.floor((bounds[-1]-t)/period))+1)
        else:
            cycles = [e["cycle"] for e in peak["events"] if bounds[0]<=e["center_btjd"]<=bounds[-1]]
        result["events"] = [dict(cycle=n, **local_center(residual, t+n*period, width)) for n in cycles]
    except (ValueError, IndexError) as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    return result


def summaries(hosts):
    coverage, outcomes = [], []
    for host in hosts:
        base = OUT/host["host"]
        fits = cohort.read(base/"fit.json")
        tests = cohort.read(base/"test.json")["rows"]
        for arm, fit in fits.items():
            observations = [(s["sector"], "train", r) for s,r in zip(host["training"],fit["sectors"],strict=True)]
            for row in tests:
                if row["arm"] != arm:
                    continue
                if "local" in row:
                    observations.append((row["sector"], "test", row["local"]))
                record = dict(host=host["host"], arm=arm, sector=row["sector"], status=row["status"])
                for kind, model in row.get("models", {}).items():
                    record[kind+"_mae_minutes"] = model["mae_minutes"]
                    record[kind+"_contrast"] = model["contrast"]
                    record[kind+"_windows"] = len(model["depths_ppm"])
                    record[kind+"_passes"] = model["passes"]
                outcomes.append(record)
            for sector, split, obs in observations:
                coverage.append(dict(host=host["host"], arm=arm, sector=sector, split=split,
                                     accepted=len(cohort.accepted(obs)), **obs.get("mask",{})))
    write_table(OUT/"coverage.csv", coverage)
    write_table(OUT/"outcomes.csv", outcomes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train", "test"])
    parser.add_argument("--host", choices=sorted(HOSTS))
    args = parser.parse_args()
    hosts = [h for h in cohort.read(cohort.MANIFEST) if h["host"] in HOSTS]
    assert len(hosts) == len(HOSTS)
    for host in hosts:
        if not args.host or host["host"] == args.host:
            run = cohort.train if args.stage == "train" else cohort.evaluate
            run(host, extractor=extract, output=OUT)
    if args.stage == "test" and not args.host:
        summaries(hosts)
