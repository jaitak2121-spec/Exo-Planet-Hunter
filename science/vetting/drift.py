"""Post-hoc ephemeris comparisons on both archived sectors. Run from project root."""
import csv
import json
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.detection.bls import phase_days, search
from science.storage import write_json
from science.vetting.phase4 import CONF, contrast, events, median

ROOT = Path("reports/phase4")
OUT = ROOT / "timing"
SYSTEM = {"b": (3.360080, 1461.01464), "c": (5.660172, 1463.08481),
          "d": (11.38014, 1469.33834)}


def compare_clock(p, epoch, reference_p, original_mid, later_mid):
    anchor = epoch + round((original_mid - epoch) / p) * p
    n = round((later_mid - anchor) / p)
    return anchor, n, n * (reference_p - p)


def measure(lc, period, epoch, width):
    rows = events(lc.time, lc.flux, period, epoch, width)
    values = [v for _, v in rows]
    z = contrast(values)
    return dict(period_days=period, epoch_btjd=epoch, cycles=[n for n, _ in rows],
                depths_ppm=[v*1e6 for v in values], count=len(rows),
                median_ppm=median([v*1e6 for v in values]), contrast=z,
                passes=z is not None and z >= 3)


def system_clocks(lcs, r, width):
    p, epoch = r["period_days"], r["epoch_btjd"]
    _, grid = search(lcs[0], CONF["search"])
    result = {}
    for planet, (period, t0) in SYSTEM.items():
        band = abs(grid["period_days"]/period-1) <= CONF["evaluation"]["period_relative_tolerance"]
        sectors = []
        for lc in lcs:
            blind = measure(lc,p,epoch,width)
            offsets = [float(phase_days(epoch+n*p, period, t0)*1440) for n in blind["cycles"]]
            sectors.append(dict(reference=measure(lc,period,t0,width), blind_cycles=blind["cycles"],
                                blind_minus_nearest_reference_minutes=offsets,
                                aligned=sum(abs(x) <= width*720 for x in offsets)))
        result[planet] = dict(sectors=sectors, best_grid_power=float(max(grid["power"][band])) if band.any() else None)
    return result


def prepared(tic, product, directory, expected_hash):
    spec = dict(tic=tic, sector=int(product.split("-")[1][1:]), cadence_seconds=120, product=product)
    obs, meta = fetch(spec,Path(directory),offline=True)
    if meta["sha256"] != expected_hash:
        raise ValueError(f"Archived product digest differs for {tic}")
    return preprocess(obs,CONF,"reflect")[0]


def main():
    peaks = {r["tic"]:r for r in json.loads((ROOT/"candidates.json").read_text())}
    with Path("reports/phase3/supplemental/observations.csv").open() as stream:
        refs = {int(r["tic"]):r for r in csv.DictReader(stream) if r["method"]=="reflect"}
    followup = ROOT/"followup"
    repeats = {r["tic"]:r for r in json.loads((followup/"diagnostics.json").read_text())}
    output = []
    for source in json.loads((followup/"repeat-sources.json").read_text()):
        tic = source["tic"]
        r = peaks[tic]
        lcs = [prepared(tic,r["source"].split("/")[-1],"data/phase3",r["sha256"]),
               prepared(tic,source["product"],"data/phase4",source["sha256"])]
        mid = [(lc.time[0]+lc.time[-1])/2 for lc in lcs]
        p, epoch, width = r["period_days"], r["epoch_btjd"], r["duration_hours"]/24
        rp = r["reference_period_days"]
        direct = abs(p/rp-1) <= CONF["evaluation"]["period_relative_tolerance"]
        row = dict(target=r["target"],tic=tic,sectors=[r["sector"],repeats[tic]["repeat"]["sector"]],
                   width_minutes=width*1440, period_match=direct, midpoint_separation_days=mid[1]-mid[0],
                   original_status=repeats[tic]["repeat"]["status"],
                   blind=[measure(lc,p,epoch,width) for lc in lcs])
        archived = repeats[tic]["repeat"]["events"]
        if list(zip(row["blind"][1]["cycles"],row["blind"][1]["depths_ppm"])) != [(n,d*1e6) for n,d in archived]:
            raise ValueError("Frozen event measurements differ")
        if direct:
            anchor, n, shift = compare_clock(p,epoch,rp,*mid)
            row.update(elapsed_cycles=n, shift_minutes=shift*1440,
                       period_only=[measure(lc,rp,anchor,width) for lc in lcs])
        if tic in refs:
            ref = refs[tic]
            if float(ref["reference_period_days"]) != rp or ref["reference_time_system"] != "BJD-TDB":
                raise ValueError("Unexpected reference clock")
            row["reference"] = [measure(lc,rp,float(ref["reference_epoch_btjd"]),width) for lc in lcs]
        row["drift_supported"] = bool(direct and row["original_status"]=="below screen"
            and abs(row["shift_minutes"]) >= width*720 and row["period_only"][1]["passes"])
        if tic == 259377017:
            row["system"] = system_clocks(lcs,r,width)
        output.append(row)
    write_json(OUT/"measurements.json",output)


if __name__ == "__main__":
    main()
