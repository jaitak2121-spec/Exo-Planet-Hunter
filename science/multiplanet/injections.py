"""Paired host-level trials; persist blind trial peaks before matching the input signal."""
import argparse
import json
from itertools import product

import numpy as np

from science.benchmark.injections import Transit, inject, transit_drop
from science.benchmark.metrics import match_peak
from science.benchmark.run import preprocess
from science.multiplanet.acquire import BASE, OUT, observation
from science.multiplanet.search import CADENCE, bls, companion_windows, subset
from science.storage import write_json
from science.vetting.phase4 import CONF


def run(spec):
    if not spec["products"]:
        return
    folder=OUT/str(spec["tic"])
    control=json.loads((folder/"blind.json").read_text())["runs"]
    obs,_=observation(spec["products"][0])
    original,_=preprocess(obs,CONF,"reflect")
    keep,_,_=companion_windows(original.time,spec)
    continuum=original.summary["normalization_electrons_per_second"]
    results=[]
    for i,(depth,p) in enumerate(product((300,900),(1.73,4.31))):
        rng=np.random.default_rng(spec["tic"]+i)
        t=original.time[0]+rng.uniform(0,p)
        transit=Transit(p,t,depth,1.4,.4)
        modified=inject(obs,"PDCSAP_FLUX",transit,continuum,CADENCE,5)
        trial,_=preprocess(modified,CONF,"reflect")
        if not np.array_equal(trial.time,original.time):
            raise ValueError("Cadence identity changed")
        shape=transit_drop(trial.time,transit,CADENCE,5)
        peaks={}
        for arm,mask in [("blind",np.ones(len(keep),bool)),("masked",keep)]:
            peak,_,_=bls(subset(trial,mask))
            peaks[arm]=peak
        path=folder/f"injection-{i}.json"
        write_json(path,peaks)
        for arm,peak in json.loads(path.read_text()).items():
            mask=keep if arm=="masked" else np.ones(len(keep),bool)
            match=lambda pk: match_peak(trial.time[mask],pk,p,t,transit.duration_days,CONF["search"],CONF["evaluation"])
            x=shape[mask]
            difference=(original.flux-trial.flux)[mask]
            gain=float(np.dot(x,difference)/np.dot(x,x)) if np.any(x) else None
            results.append(dict(host=spec["host"],split=spec["split"],trial=i,arm=arm,period=p,epoch=t,depth_ppm=depth,
                       retained_depth_fraction=gain,removed_injected_samples=int(np.count_nonzero((shape>0)&~mask)),
                       control_outcome=match(control[arm]["peak"])["outcome"],**match(peak)))
    write_json(folder/"injections.json",results)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["smoke","remaining"])
    stage=parser.parse_args().stage
    for spec in json.loads((BASE/"search.json").read_text()):
        if (spec["split"]=="development")==(stage=="smoke"):
            run(spec)
