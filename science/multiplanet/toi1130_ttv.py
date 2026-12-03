"""Compare fixed published event times to three linear clocks on the original masked flux."""
import csv
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.detection.bls import phase_days
from science.multiplanet.toi1130 import BASE, OUT, curves, read
from science.storage import digest, write_json
from science.vetting.drift import measure
from science.vetting.phase4 import contrast

DESIGN = Path("experiments/phase6/toi1130-ttv")
DEST = OUT.with_name("toi1130-ttv")
TREF, PERIOD = 2392.81470, 4.07867  # VizieR E1 Epoch column definition, BTJD and days


def records(name):
    path=DESIGN/(name+".csv")
    if digest(path)!=read(DESIGN/"sources.json")[name]["sha256"]:
        raise ValueError("Published timing table has changed")
    with path.open() as stream:
        return list(csv.DictReader(stream))


def near(center, epoch, period):
    return center-float(phase_days(center,period,epoch))


def depth(lc, center, width):
    dt=lc.time-center
    masks=[abs(dt)<width/2,(dt < -.65*width)&(dt > -2*width),(dt > .65*width)&(dt < 2*width)]
    counts=[int(m.sum()) for m in masks]
    if min(counts)<5:
        return None,counts
    inside,before,after=[np.median(lc.flux[m]) for m in masks]
    return float(((before+after)/2-inside)*1e6),counts


def local_time(lc, center):
    keep=abs(lc.time-center)<=4/24
    t,y,e=lc.time[keep]-center,lc.flux[keep],lc.error[keep]
    duration=2.3/24
    if len(t)<.7*240:
        return dict(status="insufficient baseline coverage")
    fits=[]
    # Symmetric two-minute grid, last interior grid points ±44 min.
    for minutes in range(-44,45,2):
        distance=abs(t-minutes/1440)
        template=np.clip((duration/2-distance)/(.15*duration),0,1)
        X=np.column_stack([np.ones(len(t)),t,-template])
        coeff,_,_,_=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)
        fits.append((np.sum(((y-X@coeff)/e)**2),minutes,coeff[-1],int((distance<=duration/2).sum())))
    _,shift,d,count=min(fits)
    if count<.7*(2.3*30):
        return dict(status="insufficient transit coverage")
    if d<=0 or abs(shift)==44:
        return dict(status="nonpositive depth or boundary optimum")
    return dict(status="measured",center_btjd=center+shift/1440,offset_minutes=shift,depth_ppm=float(d*1e6))


def summarize(group,keys):
    out={}
    for key in keys:
        values=[r["depths_ppm"][key] for r in group if r["depths_ppm"][key] is not None]
        z=contrast(values)
        out[key]=dict(count=len(values),median_ppm=float(np.median(values)) if values else None,
                      contrast=z,passes=z is not None and z>=3)
    return out


def main():
    host=next(h for h in read(BASE/"manifest.json")["hosts"] if h["host"]=="TOI-1130")
    raw=read(OUT/"peaks.json")["runs"]
    peaks={r["sectors"]:r["peak"] for r in raw if r["arm"]=="masked"}
    joint=peaks["27+67"]
    width=joint["duration_hours"]/24
    ref=read(OUT/"attribution.json")["reference"]
    obs,pred=records("tablee1"),records("tablee6")
    output=[]
    all_events=[]
    for product in [*host["training"],host["primary"],host["secondary"]]:
        s=product["sector"]
        lc=curves([product])["masked"][0]
        if s in (27,67):
            schedule=[(int(r["Epoch"]),float(r["T0s"]),float(r["e_T0s"])) for r in obs if r["Source"]==f"TESS-S{s}"]
        else:
            schedule=[(round((float(r["Time"])-TREF)/PERIOD),float(r["Time"]),float(r["1sigma"]))
                      for r in pred if r["Planet"]=="b" and lc.time[0]<=float(r["Time"])<=lc.time[-1]]
        events=[]
        for n,t,err in schedule:
            centers=dict(event=t,mean=TREF+n*PERIOD,catalogue=near(t,ref["epoch"],ref["period"]),
                         joint=near(t,joint["epoch_btjd"],joint["period_days"]))
            if str(s) in peaks:
                k=peaks[str(s)]
                centers["single"]=near(t,k["epoch_btjd"],k["period_days"])
            stats={key:depth(lc,c,width) for key,c in centers.items()}
            events.append(dict(sector=s,cycle=n,center_btjd=t,published_error_minutes=err*1440,
                          event_minus_clock_minutes={key:(t-c)*1440 for key,c in centers.items()},
                          depths_ppm={key:v[0] for key,v in stats.items()},sample_counts={key:v[1] for key,v in stats.items()},
                          local=local_time(lc,t)))
        keys=list(events[0]["depths_ppm"])
        common=[r for r in events if all(v is not None for v in r["depths_ppm"].values())]
        output.append(dict(sector=s,all=summarize(events,keys),common=summarize(common,keys),
                           common_cycles=[r["cycle"] for r in common]))
        all_events.extend(events)
        if s in (94,104):
            previous=next(r for r in read(OUT/"later.json")["rows"] if r["sector"]==s and r["arm"]=="masked")
            m=measure(lc,joint["period_days"],joint["epoch_btjd"],width)
            assert all(previous[key]==v for key,v in m.items())
    write_json(DEST/"results.json",dict(sectors=output,events=all_events))
    rows=[]
    for r in all_events:
        rows.append(dict(sector=r["sector"],cycle=r["cycle"],published_btjd=r["center_btjd"],
                         published_sigma_minutes=r["published_error_minutes"],**r["event_minus_clock_minutes"],
                         local_status=r["local"]["status"],local_offset_minutes=r["local"].get("offset_minutes")))
    write_table(DEST/"timings.csv",rows)


if __name__=="__main__":
    main()
