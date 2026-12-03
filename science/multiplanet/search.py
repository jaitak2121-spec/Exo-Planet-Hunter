"""Companion-aware search. This module accepts no withheld target clock."""
import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

from science.benchmark.metrics import peak_score
from science.benchmark.run import preprocess
from science.detection.bls import phase_days, search
from science.multiplanet.acquire import BASE, OUT, observation
from science.storage import write_json
from science.vetting.phase4 import CONF

CADENCE=120/86400


def subset(lc, keep):
    idx=np.flatnonzero(keep)
    splits=np.flatnonzero((np.diff(idx)>1)|(np.diff(lc.time[idx])>5*CADENCE))+1
    edges=[0,*splits,len(idx)]
    return replace(lc,**{k:getattr(lc,k)[idx] for k in ("time","flux","error","normalized","trend")},
                   segments=[slice(a,b) for a,b in zip(edges,edges[1:]) if b>a])


def companion_windows(time, spec):
    keep=np.ones(len(time),bool)
    columns=[]
    flags=[]
    for c in spec["companions"]:
        p,t=c["period"],c["epoch"]
        phase=abs(phase_days(time,p,t))
        cycles=np.abs(np.rint((time-t)/p))
        width=np.full(len(time),c["hours"]/24)
        if None in (c["period_error"],c["epoch_error"]):
            flags.append(c["name"]+" duration-only")
        else:
            width+=2*(c["epoch_error"]+cycles*c["period_error"])
        if spec["host"]=="TOI-270":
            p,t={"TOI-270 c":(5.660172,1463.08481),"TOI-270 d":(11.38014,1469.33834)}[c["name"]]
            phase=abs(phase_days(time,p,t))
            width[:]=2/24
        if np.any(width>p/4):
            flags.append(c["name"]+" capped")
        keep &= phase>np.minimum(width,p/4)
        columns.append((phase<=c["hours"]/48).astype(float))
    return keep,columns,flags


def bls(lc):
    peak,scan=search(lc,CONF["search"])
    peak["score"],_,_=peak_score(lc,peak,scan,CADENCE)
    i=np.argmax(scan["power"])
    grid=scan["period_days"]
    peak["grid_step_days"]=float(grid[min(i+1,len(grid)-1)]-grid[max(0,i-1)])/(2 if 0<i<len(grid)-1 else 1)
    return peak,grid,scan["power"]


def tls(lc):
    import setuptools  # Initialize bundled distutils for batman on Python 3.13.
    from transitleastsquares import transitleastsquares
    # Bins with no observations are absent.
    _,i=np.unique(np.floor((lc.time-lc.time[0])*144).astype(int),return_inverse=True)
    w=1/lc.error**2
    sums=np.bincount(i,weights=w)
    t,y=[np.bincount(i,weights=w*x)/sums for x in (lc.time,lc.flux)]
    fit=transitleastsquares(t,y,1/np.sqrt(sums),verbose=False).power(period_min=.35,period_max=min(10,np.ptp(t)/2),
            n_transits_min=3,use_threads=1,show_progress_bar=False,verbose=False)
    p,e,d=map(float,(fit.period,fit.T0,fit.duration))
    if not all(np.isfinite([p,e,d,fit.SDE])) or d<=0:
        raise ValueError("TLS returned nonfinite fit or empty duration")
    inside=abs(phase_days(lc.time,p,e))<d/2
    _,counts=np.unique(np.rint((lc.time[inside]-e)/p),return_counts=True)
    return dict(period_days=p,epoch_btjd=e,duration_hours=d*24,depth_fraction=float(1-fit.depth),
                sde=float(fit.SDE),passes_event_coverage=bool(sum(counts>=5)>=3),
                minimum_tested_period_days=float(min(fit.periods)),maximum_tested_period_days=float(max(fit.periods))),fit.periods,fit.power


def run(spec):
    folder=OUT/str(spec["tic"])
    if not spec["products"]:
        write_json(folder/"blind.json",dict(status="no product in frozen inventory",runs={}))
        return
    obs,meta=observation(spec["products"][0])
    lc,prep=preprocess(obs,CONF,"reflect")
    keep,boxes,flags=companion_windows(lc.time,spec)
    masked=subset(lc,keep)
    X=np.column_stack([np.ones(len(lc.time)),*boxes])
    coef,_,rank,_=np.linalg.lstsq(X/lc.error[:,None],lc.flux/lc.error,rcond=None)
    sub=replace(lc,flux=lc.flux-X[:,1:]@coef[1:])
    robust,robust_prep=preprocess(obs,CONF,"biweight")
    runs={}
    arrays=dict(time=lc.time,flux=lc.flux,residual=sub.flux,keep=keep,normalized=lc.normalized)
    def arm(name,curve,fn=bls):
        start=time.perf_counter()
        try:
            peak,grid,power=fn(curve)
            runs[name]=dict(peak=peak,seconds=time.perf_counter()-start)
            arrays[name+"_index"]=np.searchsorted(lc.time,curve.time)
            arrays[name+"_period"]=grid
            arrays[name+"_power"]=power
        except (ValueError,ArithmeticError,ImportError,IndexError) as exc:
            runs[name]=dict(error=str(exc),seconds=time.perf_counter()-start)
    for name,curve in [("blind",lc),("masked",masked),("subtracted",sub),("biweight",subset(robust,keep))]:
        arm(name,curve)
    curve=lc
    previous="blind"
    for index in (2,3):
        pk=runs[previous].get("peak")
        if not pk or pk["score"]<7 or not pk["passes_event_coverage"]:
            break
        curve=subset(curve,abs(phase_days(curve.time,pk["period_days"],pk["epoch_btjd"]))>pk["duration_hours"]/24)
        previous=f"iteration{index}"
        arm(previous,curve)
    arm("tls",masked,tls)
    folder.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(folder/"series.npz",**arrays)
    write_json(folder/"blind.json",dict(product=meta["product"],sha256=meta["sha256"],runs=runs,mask_flags=flags,
               kept=int(keep.sum()),total=len(keep),box_coefficients=coef.tolist(),design_rank=int(rank),
               preprocessing_seconds=dict(reflect=prep,biweight=robust_prep)))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["smoke","remaining"])
    stage=parser.parse_args().stage
    for spec in json.loads((BASE/"search.json").read_text()):
        if (spec["split"]=="development")==(stage=="smoke"):
            run(spec)
