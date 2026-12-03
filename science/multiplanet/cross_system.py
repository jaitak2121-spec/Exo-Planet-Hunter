"""Compare three-sector, photometry-only clocks across a frozen host inventory."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.detection.bls import phase_days, search
from science.multiplanet.fresh import read
from science.multiplanet.search import subset
from science.multiplanet.toi1130_cycles import extract, local_center
from science.multiplanet.toi1130_three_sector import design, fit
from science.storage import digest, write_json
from science.vetting.phase4 import CONF, contrast, events

MANIFEST = Path("experiments/phase6/cross-system/manifest.json")
OUT = Path("reports/phase6/cross-system")


def curve(spec):
    obs, meta = fetch(spec, Path(spec["cache"]), offline=True)
    if meta["sha256"] != spec["sha256"]:
        raise ValueError("Product differs from frozen manifest")
    return preprocess(obs, CONF, "reflect")[0]


def periods(result):
    return np.array([result[key]["period_days"] for key in ("strong", "residual")])


def tracked(lc, anchors):
    peaks = []
    for anchor in anchors:
        peak, _ = search(lc, CONF["search"], period_grid=anchor * np.linspace(.98, 1.02, 401))
        p, t, width = peak["period_days"], peak["epoch_btjd"], peak["duration_hours"] / 24
        if not peaks:
            lc = subset(lc, abs(phase_days(lc.time, p, t)) > width)
        peaks.append(peak)
    rows = [dict(cycle=e["cycle"], **local_center(lc, e["center_btjd"], width))
            for e in peak["events"] if lc.time[0] <= e["center_btjd"] <= lc.time[-1]]
    return dict(strong=peaks[0], residual=peak, events=rows)


def extraction(lc, anchors=None):
    try:
        return extract(lc) if anchors is None else tracked(lc, anchors)
    except (ValueError, IndexError) as exc:
        return dict(error=f"{type(exc).__name__}: {exc}", events=[])


def accepted(s):
    return [e for e in s["events"] if e["status"] == "accepted"]


def select(sectors):
    groups = [accepted(s) for s in sectors]
    times = np.array([e["center"] for group in groups for e in group])
    counts = list(map(len, groups))
    local = np.array([e["cycle"] - group[0]["cycle"] for group in groups for e in group])
    origins = [g[0]["center"] for g in groups]
    values = np.array([periods(s) for s in sectors])
    central = np.rint(np.diff(origins) / ((values[:-1, 1] + values[1:, 1]) / 2)).astype(int)
    width = np.mean([s["residual"]["duration_hours"] for s in sectors]) / 24
    outer = values[:, 0].mean()
    winners, scores = {}, []
    for kind in ("linear", "modulated"):
        for a, b in product(*(range(n-4, n+5) for n in central)):
            cycles = local + np.repeat([0, a, a+b], counts)
            if np.any(np.diff(cycles) <= 0):
                continue
            coeff, freq, valid = fit(cycles, times, kind, outer, width)
            errors = []
            for i in range(len(times)):
                keep = np.arange(len(times)) != i
                fold, f, ok = fit(cycles[keep], times[keep], kind, outer, width)
                valid = valid and ok
                errors.append(times[i] - (design(cycles[i:i+1], f) @ fold)[0])
            rms = np.sqrt(np.mean(np.square(errors))) * 1440
            scores.append(dict(kind=kind, gaps=[a,b], rms_minutes=rms, monotone=bool(valid)))
            if valid and (kind not in winners or rms < winners[kind]["rms_minutes"]):
                winners[kind] = dict(gaps=[a,b], rms_minutes=rms, coefficients=coeff.tolist(), frequency=freq)
    return dict(width=width, winners=winners, scores=scores,
                status="fit" if len(winners)==2 else "no paired monotone fits")


def train(host, *, extractor=extraction, output=OUT):
    arms = {"blind": [], "tracked": []}
    for spec in host["training"]:
        lc = curve(spec)
        blind = extractor(lc)
        guided = blind
        if arms["blind"]:
            first = arms["blind"][0]
            guided = (dict(error="first-sector anchor unavailable", events=[]) if "error" in first
                      else extractor(lc, periods(first)))
        arms["blind"].append(blind)
        arms["tracked"].append(guided)
    results = {}
    for arm, sectors in arms.items():
        if any("error" in s for s in sectors):
            results[arm] = dict(sectors=sectors, status="training extraction unavailable")
            continue
        values = np.array([periods(s) for s in sectors])
        reasons = []
        if min(len(accepted(s)) for s in sectors) < 2:
            reasons.append("fewer than two training centers")
        if arm == "blind" and np.any(values.max(axis=0)/values.min(axis=0) > 1.02):
            reasons.append("inconsistent blind peaks")
        result = dict(status=", ".join(reasons)) if reasons else select(sectors)
        results[arm] = dict(sectors=sectors, **result)
    write_json(output/host["host"]/"fit.json", results)


def score(lc, centers, model, width):
    coeff, freq = model["coefficients"], model["frequency"]
    epoch, period, sine, cosine = coeff
    amp = np.hypot(sine, cosine)
    n = np.arange(np.floor((lc.time[0]-epoch-amp)/period)-2,
                  np.ceil((lc.time[-1]-epoch+amp)/period)+3)
    slots = design(n, freq) @ coeff
    nearest = [slots[np.argmin(abs(slots-t))] for t in centers]
    errors = (np.array(centers)-nearest)*1440
    depths = []
    for t in slots[(slots >= lc.time[0]-2*width) & (slots <= lc.time[-1]+2*width)]:
        near = abs(lc.time-t) <= 2*width
        samples = events(lc.time[near], lc.flux[near], period, t, width)
        depths.extend(d for cycle, d in samples if cycle==0)
    z = contrast(depths)
    return dict(nearest_btjd=nearest, signed_minutes=errors.tolist(),
                mae_minutes=float(np.mean(abs(errors))) if len(errors) else None,
                depths_ppm=(np.array(depths)*1e6).tolist(), contrast=z, passes=z is not None and z>=3)


def evaluate(host, *, extractor=extraction, output=OUT):
    source = output/host["host"]/"fit.json"
    fits = read(source)
    rows = []
    for spec in host["test"]:
        lc = curve(spec)
        for arm, params in fits.items():
            row = dict(host=host["host"], sector=spec["sector"], arm=arm, status=params["status"])
            rows.append(row)
            if params["status"] != "fit":
                continue
            train_periods = np.array([periods(s) for s in params["sectors"]])
            local = extractor(lc, None if arm=="blind" else train_periods[0])
            centers = [e["center"] for e in accepted(local)]
            aligned = "error" not in local and (arm=="tracked" or np.all(abs(periods(local)/train_periods.mean(axis=0)-1)<=.02))
            usable = len(centers)>=2 and aligned
            row.update(status="scored" if usable else "insufficient matching test centers",
                       local=local, accepted_btjd=centers, models={
                           kind:score(lc, centers if usable else [], model, params["width"])
                           for kind, model in params["winners"].items()})
    write_json(output/host["host"]/"test.json", dict(training_sha256=digest(source), rows=rows))
    return rows


def summarize(rows):
    table = []
    for host in read(MANIFEST):
        for arm in ("blind", "tracked"):
            group = [r for r in rows if r["host"]==host["host"] and r["arm"]==arm]
            paired = [r for r in group if r["status"]=="scored"]
            row = dict(host=host["host"], arm=arm, later_sectors=len(group), scored=len(paired),
                       status="; ".join(dict.fromkeys(r["status"] for r in group)))
            for kind in ("linear", "modulated"):
                row[kind+"_mae_minutes"] = np.mean([r["models"][kind]["mae_minutes"] for r in paired]) if paired else None
                row[kind+"_passes"] = sum(r["models"][kind]["passes"] for r in group if "models" in r)
            table.append(row)
    write_table(OUT/"hosts.csv", table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train","test"])
    parser.add_argument("--host", help="Single-host smoke run")
    args = parser.parse_args()
    rows = []
    for host in read(MANIFEST):
        if args.host and args.host != host["host"]:
            continue
        if args.stage=="train":
            train(host)
        else:
            rows.extend(evaluate(host))
    if args.stage=="test" and not args.host:
        summarize(rows)
