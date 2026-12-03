"""Rank clock aliases from local timing measurements without catalogue ephemerides."""
import argparse
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.detection.bls import phase_days
from science.multiplanet.fresh import BASE, curve, read
from science.multiplanet.search import CADENCE, bls, subset
from science.storage import digest, write_json
from science.vetting.drift import measure

OUT=Path("reports/phase6/toi1130-cycles")


def local_center(lc, predicted, width):
    dt=lc.time-predicted
    use=abs(dt)<=2*width
    t,y,e=dt[use],lc.flux[use],lc.error[use]
    if len(t)<.7*4*width/CADENCE:
        return dict(status="insufficient local baseline")
    limit=int(np.floor(width/(2*CADENCE)))
    trials=[]
    for shift in range(-limit,limit+1):
        dist=abs(t-shift*CADENCE)
        template=np.clip((width/2-dist)/(.15*width),0,1)
        X=np.column_stack((np.ones(len(t)),t,-template))
        coeff=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0]
        trials.append((float(np.sum(((y-X@coeff)/e)**2)),shift,float(coeff[2]),int(sum(dist<=width/2))))
    _,shift,depth,n=min(trials)
    if n<.7*width/CADENCE or abs(shift)==limit or depth<=0:
        return dict(status="coverage, boundary or depth rejection")
    return dict(status="accepted",center=predicted+shift*CADENCE,depth_ppm=depth*1e6)


def extract(lc):
    strong,_,_=bls(lc)
    phase=phase_days(lc.time,strong["period_days"],strong["epoch_btjd"])
    residual=subset(lc,abs(phase)>strong["duration_hours"]/24)
    peak,_,_=bls(residual)
    p,t,width=peak["period_days"],peak["epoch_btjd"],peak["duration_hours"]/24
    rows=[]
    for n in range(int(np.ceil((lc.time[0]-t)/p)),int(np.floor((lc.time[-1]-t)/p))+1):
        rows.append(dict(cycle=n,**local_center(residual,t+n*p,width)))
    return dict(strong=strong,residual=peak,events=rows)


def fit_counts(cycles, second, centers, counts):
    models=[]
    for count in counts:
        n=cycles+second*count
        epoch,period=np.linalg.lstsq(np.column_stack((np.ones(len(n)),n)),centers,rcond=None)[0]
        errors=(centers-(epoch+period*n))*1440
        models.append(dict(count=int(count),period_days=float(period),epoch_btjd=float(epoch),
                      residual_minutes=errors.tolist(),rms_minutes=float(np.sqrt(np.mean(errors**2)))))
    return sorted(models,key=lambda r:r["rms_minutes"])


def train(h):
    sectors=[]
    for spec in h["training"]:
        lc=curve(spec)
        sectors.append(dict(sector=spec["sector"],end_btjd=float(lc.time[-1]),**extract(lc)))
    p=[s["residual"]["period_days"] for s in sectors]
    groups=[[e for e in s["events"] if e["status"]=="accepted"] for s in sectors]
    record=dict(training=sectors,mean_period=float(np.mean(p)),
                width_days=float(np.mean([s["residual"]["duration_hours"] for s in sectors])/24))
    if min(map(len,groups))<2 or abs(p[0]/p[1]-1)>.02:
        write_json(OUT/"training.json",dict(**record,status="insufficient agreement or centers"))
        return
    n0=round((groups[1][0]["center"]-groups[0][0]["center"])/np.mean(p))
    counts=range(n0-4,n0+5)
    cycles=np.array([e["cycle"]-g[0]["cycle"] for g in groups for e in g])
    centers=np.array([e["center"] for g in groups for e in g])
    second=np.repeat([0,1],list(map(len,groups)))
    models=fit_counts(cycles,second,centers,counts)
    loo=[]
    for i in range(len(cycles)):
        keep=np.arange(len(cycles))!=i
        loo.append(fit_counts(cycles[keep],second[keep],centers[keep],counts)[0]["count"])
    write_json(OUT/"training.json",dict(**record,status="fit",central_count=n0,models=models,leave_one_out=loo))
    start=sectors[-1]["end_btjd"]
    rows=[]
    for m in models:
        period,epoch=m["period_days"],m["epoch_btjd"]
        for n in range(int(np.ceil((start-epoch)/period)),int(np.floor((start+365.25*5-epoch)/period))+1):
            rows.append(dict(count=m["count"],cycle=n,predicted_btjd=epoch+n*period))
    write_table(OUT/"predictions.csv",rows)


def evaluate(h):
    import csv
    path=OUT/"training.json"
    fit=read(path)
    with (OUT/"predictions.csv").open() as stream:
        schedule=list(csv.DictReader(stream))
    rows=[]
    tests=[]
    for key in ("primary","secondary"):
        spec=h[key]
        lc=curve(spec)
        local=extract(lc)
        usable=abs(local["residual"]["period_days"]/fit["mean_period"]-1)<=.02
        tests.append(dict(sector=spec["sector"],period_agrees=usable,**local))
        centers=np.array([r["center"] for r in local["events"] if r["status"]=="accepted" and usable])
        for m in fit["models"]:
            p,t=m["period_days"],m["epoch_btjd"]
            val=measure(lc,p,t,fit["width_days"])
            slots=[float(r["predicted_btjd"]) for r in schedule if int(r["count"])==m["count"] and
                   lc.time[0]<=float(r["predicted_btjd"])<=lc.time[-1]]
            errors=(phase_days(centers,p,t)*1440).tolist()
            rows.append(dict(sector=spec["sector"],cycle_count=m["count"],training_winner=m==fit["models"][0],
                             scheduled_btjd=slots,observed_minus_predicted_minutes=errors,**val))
    write_json(OUT/"evaluation.json",dict(training_digest=digest(path),schedule_digest=digest(OUT/"predictions.csv"),
                                         rows=rows,local_fits=tests))
    write_table(OUT/"sector-predictions.csv",[dict(sector=r["sector"],cycle_count=r["cycle_count"],
                training_winner=r["training_winner"],predicted_btjd=t) for r in rows for t in r["scheduled_btjd"]])


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["train","test"])
    host=next(h for h in read(BASE/"manifest.json")["hosts"] if h["host"]=="TOI-1130")
    (train if parser.parse_args().stage=="train" else evaluate)(host)
