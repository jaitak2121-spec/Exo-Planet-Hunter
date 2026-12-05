"""Seal a small masked BLS search before accessing its reserved sectors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.signal import find_peaks

from science.benchmark.metrics import peak_score
from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.detection.bls import phase_days
from science.multiplanet.archival_inventory import BASE, CACHE
from science.multiplanet.search import CADENCE, companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.drift import measure
from science.vetting.phase4 import CONF

OUT = Path("reports/phase6/archival-pilot")
COHORT = BASE/"cohort.json"
PEAKS = OUT/"early-search.json"


def prepared(host, spec):
    obs, meta = fetch(spec,CACHE,offline=True)
    lc, _ = preprocess(obs,CONF,"reflect")
    keep, _, flags = companion_windows(lc.time,host)
    info = dict(sector=spec["sector"],sha256=meta["sha256"],total=len(keep),retained=int(keep.sum()),flags=flags)
    if keep.sum()<10:
        raise ValueError("Insufficient cadences after known-planet masking")
    return subset(lc,keep),info


def combined(curves):
    from dataclasses import replace

    keys = ("time","error","flux","normalized","trend")
    fields = {k:np.concatenate([getattr(lc,k) for lc in curves]) for k in keys}
    segments, shift = [],0
    for lc in curves:
        segments.extend(slice(s.start+shift,s.stop+shift) for s in lc.segments)
        shift += len(lc.time)
    if np.any(np.diff(fields["time"])<=0):
        raise ValueError("Overlapping or unordered sectors")
    return replace(curves[0],segments=segments,**fields)


def scan(lc):
    conf = CONF["search"]
    width = np.array(conf["durations_hours"])/24
    span = np.ptp(lc.time)
    model = BoxLeastSquares(lc.time,lc.flux,dy=lc.error)
    periods = model.autoperiod(width,minimum_period=conf["period_min_days"],
        maximum_period=conf["period_max_days"],frequency_factor=conf["frequency_factor"])
    periods = periods[(periods>=conf["period_min_days"]) & (periods<=conf["period_max_days"])]
    values = np.full((5,len(periods)), -np.inf)
    for duration in width:
        use = periods >= 5*duration
        if not use.any():
            continue
        r = model.power(periods[use],duration,objective="likelihood")
        idx = np.flatnonzero(use)[r.power>values[0,use]]
        local = r.power>values[0,use]
        values[:,idx] = np.array([r.power,r.transit_time,r.duration,r.depth,r.depth_err])[:,local]
    maxima = find_peaks(np.r_[-np.inf,values[0],-np.inf])[0]-1
    ranked = maxima[np.argsort(values[0,maxima])[::-1]]
    peaks = []
    for i in ranked:
        p = periods[i]
        if any(abs(1/p-1/r["period_days"])*span<2 for r in peaks):
            continue
        power,epoch,w,depth,err=values[:,i]
        phase=phase_days(lc.time,p,epoch)
        cycles=np.rint((lc.time[abs(phase)<w/2]-epoch)/p)
        count=int(np.count_nonzero(np.unique(cycles,return_counts=True)[1]>=5))
        peak=dict(period_days=p,epoch_btjd=epoch,duration_hours=w*24,depth_fraction=depth,
                  depth_formal_error_fraction=err,observed_events=count,bls_power=power)
        peak["score"],_,_=peak_score(lc,peak,{"phase_days":phase},CADENCE)
        peaks.append(peak)
        if len(peaks)==3:
            break
    return peaks,len(periods)


def score(lc, peak, shift=0):
    period=peak["period_days"]
    return measure(lc,period,peak["epoch_btjd"]+period*shift,peak["duration_hours"]/24)


def harmonics(host,p):
    ratios = [factor for n in range(2,11) for factor in (n,1/n)]+[1.]
    return [dict(planet=c["name"],multiplier=factor,relative_difference=p/(c["period"]*factor)-1)
            for c in host["companions"] for factor in ratios if abs(p/(c["period"]*factor)-1)<=.02]


def search_early(host):
    curves,info=zip(*(prepared(host,s) for s in host["products"][:2]))
    peaks,grid=scan(combined(curves))
    saved=None
    for peak in peaks:
        m=[score(lc,peak) for lc in curves]
        match=harmonics(host,peak["period_days"])
        reasons=[]
        if peak["score"]<7:
            reasons.append("score below 7")
        if not all(r["passes"] for r in m):
            reasons.append("early sector contrast or coverage below screen")
        if match:
            reasons.append("known-planet period or harmonic")
        peak.update(early=m,known_matches=match,reasons=reasons)
        if saved is None and not reasons:
            saved=peak
    return dict(host=host["host"],coverage=info,grid_count=grid,peaks=peaks,forecast=saved)


def evaluate(host, peak):
    specs=host["products"][2:4]
    curves,info=zip(*(prepared(host,s) for s in specs))
    tested=[score(lc,peak) for lc in curves]
    shifts=[[score(lc,peak,i/64)["median_ppm"] for lc in curves] for i in range(64)]
    valid=[sum(r) for r in shifts if None not in r]
    rank=sum(z>=sum(shifts[0]) for z in valid) if None not in shifts[0] else None
    return dict(host=host["host"],coverage=info,sectors=tested,repeat=all(r["passes"] for r in tested),
                phase_rank=rank,valid_phases=len(valid),phase_medians_ppm=shifts)


def main(stage):
    hosts=[h for h in read(COHORT)["hosts"] if h["status"]=="selected"]
    if stage=="search":
        rows=[]
        for h in hosts:
            try:
                rows.append(search_early(h))
            except (ValueError,OSError) as exc:
                rows.append(dict(host=h["host"],error=str(exc),forecast=None))
        write_json(PEAKS,dict(cohort_sha256=digest(COHORT),hosts=rows))
        return
    saved=read(PEAKS)
    if digest(COHORT)!=saved["cohort_sha256"]:
        raise ValueError("Frozen cohort differs")
    forecasts={r["host"]:r["forecast"] for r in saved["hosts"] if r["forecast"]}
    if stage=="download":
        specs=[s for h in hosts if h["host"] in forecasts for s in h["products"][2:4]]
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda s:fetch(s,CACHE),specs))
        return
    rows=[]
    for h in hosts:
        if h["host"] not in forecasts:
            rows.append(dict(host=h["host"],status="no eligible early signal",reserved=[s["sector"] for s in h["products"][2:4]]))
            continue
        try:
            rows.append(evaluate(h,forecasts[h["host"]]))
        except (ValueError,OSError) as exc:
            rows.append(dict(host=h["host"],error=str(exc)))
    write_json(OUT/"later-results.json",dict(early_sha256=digest(PEAKS),hosts=rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["search","download","evaluate"])
    main(parser.parse_args().stage)
