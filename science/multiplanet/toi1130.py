"""Blind single-sector and full-domain joint searches after removing TOI-1130 c."""
import argparse
from pathlib import Path

import numpy as np

from science.benchmark.metrics import match_peak, peak_score
from science.detection.bls import search
from science.multiplanet.fresh import BASE, curve, read
from science.multiplanet.search import CADENCE, CONF, companion_windows, subset
from science.storage import digest, write_json
from science.vetting.drift import measure
from science.vetting.mask_toi270 import select_samples

DESIGN = BASE.parent/"toi1130"/"companion.json"
OUT = Path("reports/phase6/toi1130")
ARMS = ("unmasked","masked")


def curves(products):
    config=read(DESIGN)
    full=[curve(p) for p in products]
    masked=[subset(lc,companion_windows(lc.time,config)[0]) for lc in full]
    return dict(unmasked=full,masked=masked)


def joint_grid(time):
    cfg=CONF["search"]
    low,high=cfg["period_min_days"],cfg["period_max_days"]
    spacing=min(cfg["durations_hours"])/24/(2*np.ptp(time))
    intervals=int(np.ceil(np.log(high/low)/np.log1p(spacing)))
    return np.geomspace(low,high,intervals+1)


def train(host):
    data=curves(host["training"])
    grid=joint_grid(np.concatenate([x.time for x in data["unmasked"]]))
    runs=[]
    for arm in ARMS:
        pair=data[arm]
        for label,lc in zip(("27","67","27+67"),[*pair,select_samples(pair,False)],strict=True):
            k,a=search(lc,CONF["search"],period_grid=grid if label=="27+67" else None)
            k["score"],_,_=peak_score(lc,k,a,CADENCE)
            runs.append(dict(arm=arm,sectors=label,retained=len(lc.time),peak=k))
    write_json(OUT/"peaks.json",dict(mask_digest=digest(DESIGN),runs=runs))


def test(host):
    path=OUT/"peaks.json"
    winners={r["arm"]:r["peak"] for r in read(path)["runs"] if r["sectors"]=="27+67"}
    rows=[]
    for role in ("primary","secondary"):
        product=host[role]
        data=curves([product])
        for arm,k in winners.items():
            lc=data[arm][0]
            rows.append(dict(sector=product["sector"],arm=arm,retained=len(lc.time),
                             **measure(lc,k["period_days"],k["epoch_btjd"],k["duration_hours"]/24)))
    write_json(OUT/"later.json",dict(peaks_digest=digest(path),rows=rows))


def score(host):
    later=OUT/"later.json"
    if read(later)["peaks_digest"]!=digest(OUT/"peaks.json"):
        raise ValueError("Holdout result references different peaks")
    refs=read(OUT.parent/"fresh"/"attribution.json")
    ref=next(c["reference"] for h in refs if h["host"]==host["host"] for c in h["comparisons"] if c["name"]=="TOI-1130 b")
    data=curves(host["training"])
    rows=[]
    for run in read(OUT/"peaks.json")["runs"]:
        pair=data[run["arm"]]
        times={"27":pair[0].time,"67":pair[1].time,"27+67":np.concatenate([x.time for x in pair])}
        m=match_peak(times[run["sectors"]],run["peak"],ref["period"],ref["epoch"],ref["hours"]/24,
                     CONF["search"],CONF["evaluation"])
        rows.append(dict(sectors=run["sectors"],arm=run["arm"],**m))
    write_json(OUT/"attribution.json",dict(later_digest=digest(later),reference=ref,rows=rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["train","test","score"])
    host=next(h for h in read(BASE/"manifest.json")["hosts"] if h["host"]=="TOI-1130")
    {"train":train,"test":test,"score":score}[parser.parse_args().stage](host)
