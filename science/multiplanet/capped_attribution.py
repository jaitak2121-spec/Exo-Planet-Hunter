"""Attribute saved photometric peaks without running a new search."""
import csv
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.detection.bls import phase_days
from science.multiplanet import capped_mask, cross_system
from science.storage import digest, write_json
from science.vetting.drift import measure

BASE = Path("experiments/phase6/capped-attribution")
OUT = Path("reports/phase6/capped-attribution")


def transit_window(times, clock):
    p = float(clock["period_days"])
    t = float(clock["epoch_bjd"]) - 2457000
    n = np.rint((times-t)/p)
    sigma = np.hypot(float(clock["epoch_sigma_days"]), n*float(clock["period_sigma_days"]))
    offset = phase_days(times, p, t)
    return abs(offset) <= float(clock["duration_hours"])/48 + 2*sigma


def box(flux, keep, inside):
    a, b = flux[keep & inside], flux[keep & ~inside]
    return dict(inside=len(a), outside=len(b), depth_ppm=float((b.mean()-a.mean())*1e6) if len(a) and len(b) else None)


def compare_periods(host, sector, peaks, clocks):
    rows = []
    for key, peak in peaks.items():
        p = peak["period_days"]
        for clock in clocks:
            reference = float(clock["period_days"])
            for order in range(1,21):
                for multiplier in ([1] if order==1 else [1/order, order]):
                    error = p/(reference*multiplier)-1
                    rows.append(dict(host=host, sector=sector, peak=key, period_days=p,
                                     planet=clock["planet"], multiplier=multiplier, order=order,
                                     relative_error=error, within_tolerance=abs(error)<=.02))
    return rows


def audit(host, clocks):
    folder = capped_mask.OUT/host["host"]
    fit = cross_system.read(folder/"fit.json")["tracked"]
    test = next(r for r in cross_system.read(folder/"test.json")["rows"] if r["arm"]=="tracked")
    records, ratios, events = [], [], []
    for spec, local in zip(host["training"]+host["test"], fit["sectors"]+[test["local"]], strict=True):
        sector = spec["sector"]
        lc = cross_system.curve(spec)
        strong, residual = local["strong"], local["residual"]
        keep, _ = capped_mask.cap_mask(lc.time, strong)
        def primary_box(times):
            return abs(phase_days(times,strong["period_days"],strong["epoch_btjd"])) <= strong["duration_hours"]/48
        wings = keep & primary_box(lc.time)
        inside = abs(phase_days(lc.time, residual["period_days"], residual["epoch_btjd"])) <= residual["duration_hours"]/48
        known = np.logical_or.reduce([transit_window(lc.time, clock) for clock in clocks])
        centers = np.array([e["center"] for e in cross_system.accepted(local)])
        for center in centers:
            offset = abs(phase_days(center,strong["period_days"],strong["epoch_btjd"]))
            wing = local["mask"]["capped_half_width_days"] < offset <= strong["duration_hours"]/48
            matches = [c["planet"] for c in clocks if transit_window(center,c)]
            events.append(dict(host=host["host"],sector=sector,center_btjd=center,
                               primary_wing=bool(wing), planet_windows=",".join(matches)))
        ratios.extend(compare_periods(host["host"],sector,dict(strong=strong,residual=residual),clocks))
        records.append(dict(sector=sector, strong_days=strong["period_days"], residual_days=residual["period_days"],
                            wing_samples=int(sum(wings)), retained=int(sum(keep)), in_box_wing=int(sum(wings & inside)),
                            in_box_known=int(sum(keep & inside & known)), accepted=len(centers),
                            original=box(lc.flux,keep,inside), exclude_wings=box(lc.flux,keep & ~wings,inside),
                            exclude_planets=box(lc.flux,keep & ~known,inside)))
    width = fit["width"]
    later = {}
    for kind,m in test["models"].items():
        offsets = np.array(m["signed_minutes"])
        later[kind] = dict(aligned=int(sum(abs(offsets)<=width*720)), total=len(offsets),
                           half_window_minutes=width*720, mae_minutes=m["mae_minutes"],
                           measurable=len(m["depths_ppm"]), median_ppm=np.median(m["depths_ppm"]), contrast=m["contrast"])
    later["sector_local"] = measure(lc,residual["period_days"],residual["epoch_btjd"],width)
    result = dict(sectors=records,later=later,inputs={n:digest(folder/n) for n in ("fit.json","test.json")})
    return result, ratios, events


def main():
    with (BASE/"clocks.csv").open() as stream:
        clocks = list(csv.DictReader(stream))
    results, ratios, events = {}, [], []
    for host in cross_system.read(cross_system.MANIFEST):
        refs = [c for c in clocks if c["planet"].rsplit(" ",1)[0]==host["host"]]
        if refs:
            result, period_rows, event_rows = audit(host,refs)
            results[host["host"]] = result
            ratios.extend(period_rows)
            events.extend(event_rows)
    write_json(OUT/"audit.json",results)
    write_table(OUT/"periods.csv",ratios)
    write_table(OUT/"events.csv",events)


if __name__ == "__main__":
    main()
