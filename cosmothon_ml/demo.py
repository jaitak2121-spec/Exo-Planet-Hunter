"""Load real FITS data, run the frozen checkpoint and render an offline case explorer."""
import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from cosmothon_ml.acquire import CACHE, DATA, digest
from cosmothon_ml.features import features
from cosmothon_ml.train import MODELS, OUT, score


def predict(path, candidate):
    saved=json.loads((OUT/"frozen.json").read_text())
    name=saved["selected"]
    entry=saved["models"][name]
    checkpoint=MODELS/entry["checkpoint"]
    if digest(checkpoint)!=entry["sha256"]:
        raise ValueError("Checkpoint digest mismatch")
    values,t,flux=features(path,candidate)
    cols=entry["features"]
    frame=pd.DataFrame([values])[cols].astype(float)
    model=joblib.load(checkpoint)
    probability=float(model.predict_proba(frame)[0,1])
    imputer=model.steps[0][1]
    effects={}
    # Replace one measured feature with its training median, without using held-out labels.
    for column, median in zip(cols,imputer.statistics_,strict=True):
        if values[column] is None or not np.isfinite(median):
            continue
        counterfactual=frame.copy()
        counterfactual.loc[0,column]=median
        effects[column]=probability-float(model.predict_proba(counterfactual)[0,1])
    effects=dict(sorted(effects.items(),key=lambda row:abs(row[1]),reverse=True))
    distance=probability-entry["threshold"]
    status=("unresolved" if abs(distance)<=saved["abstention_margin"] else
            "planet-like" if distance>0 else "non-planet-like")
    rule_entry=saved["models"]["rules"]
    rule=float(np.asarray(score("rules",pd.DataFrame([values]),rule_entry))[0])
    phase=(t-candidate["epoch"]+candidate["period"]/2)%candidate["period"]-candidate["period"]/2
    fold=[]
    for ids in np.split(np.argsort(phase),np.arange(1,100)*len(t)//100):
        fold.append([float(np.median(phase[ids]))*24,float(np.median(flux[ids])-1)*1e6])
    return dict(model=name,score=probability,threshold=entry["threshold"],decision=status,
        rule_score=rule,rule_threshold=rule_entry["threshold"],features=values,
        attribution=effects,missing=[k for k,v in values.items() if v is None],fold=fold,
        caveat="Score conditional on a supplied clock. Training used an enriched sample. No planet confirmation.",
        follow_up="Check odd-even and secondary events, test a later sector, and localize the source in pixel data.")


def render():
    cases=pd.read_csv(OUT/"predictions.csv")
    saved=json.loads((OUT/"frozen.json").read_text())
    name=saved["selected"]
    correct=cases[name+"_pred"]==(cases.label=="confirmed").astype(int)
    groups=[cases[correct & (cases.label=="confirmed")],cases[~correct],cases[~cases.resolved]]
    demo=[]
    for pool in groups:
        for _, r in pool.iterrows():
            if r.toi in [x["toi"] for x in demo]:
                continue
            result=predict(CACHE/r["product"],r)
            if abs(result["score"]-r[name+"_score"])>1e-12:
                raise ValueError("Demo replay differs from held-out inference")
            demo.append(dict(toi=r.toi,tic=int(r.tic),sector=int(r.sector),reference=r.label,
                             source=r["product"],**result))
            break
    template=(Path(__file__).parent/"demo_template.html").read_text()
    (OUT/"demo.html").write_text(template.replace("/*RESULTS*/",json.dumps(demo).replace("</","<\\/")))
    (OUT/"demo-cases.json").write_text(json.dumps(demo,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--toi",type=float,help="Run real FITS inference on this frozen TOI")
    parser.add_argument("--fits",type=Path,help="External local FITS; supply TIC, sector, period, epoch and hours")
    for name in ("tic","sector","period","epoch","hours"):
        parser.add_argument("--"+name,type=int if name in ("tic","sector") else float)
    args=parser.parse_args()
    if args.fits:
        candidate={k:getattr(args,k) for k in ("tic","sector","period","epoch","hours")}
        if None in candidate.values():
            parser.error("External FITS needs TIC, sector, period in days, epoch in BTJD and duration in hours")
        print(json.dumps(predict(args.fits,candidate),indent=2))
    elif args.toi is not None:
        r=next(r for r in json.loads((DATA/"manifest.json").read_text())["rows"] if float(r["toi"])==args.toi)
        print(json.dumps(predict(CACHE/r["product"],r),indent=2))
    else:
        render()
