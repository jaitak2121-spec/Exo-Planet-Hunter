"""Fit solely from the two training light curves; score later observations separately."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet.acquire import observation
from science.storage import digest, write_json
from science.vetting.drift import measure
from science.vetting.phase4 import CONF

MANIFEST = Path("experiments/phase6/later-sectors.json")
ROOT = Path("reports/phase6")
OUT = ROOT / "two-sector"
CACHE = Path("data/phase6-later")


def read(path):
    return json.loads(path.read_text())


def fit(curves, seed):
    time, flux, errors = (np.concatenate([getattr(c, field) for c in curves])
                          for field in ("time", "flux", "error"))
    baseline = np.ptp(time)
    period, step = seed["period_days"], seed["grid_step_days"]
    width = seed["duration_hours"]/24
    low, high = period-2*step, period+2*step
    freq_step = width/(20*high*baseline)
    size = int(np.ceil((1/low-1/high)/freq_step))+1
    frequencies = np.linspace(1/low,1/high,size)
    scan = BoxLeastSquares(time,flux,dy=errors).power(1/frequencies,width,objective="likelihood",oversample=20)
    i = int(np.argmax(scan.power))
    alternatives = np.flatnonzero(abs(frequencies-frequencies[i])*baseline>=.5)
    def solution(j):
        return dict(period_days=float(scan.period[j]), epoch_btjd=float(scan.transit_time[j]),
                    power=float(scan.power[j]))
    return dict(**solution(i), grid_count=size, bounds_days=[low,high], baseline_days=float(baseline),
                boundary=i in (0,size-1), alternative=solution(alternatives[np.argmax(scan.power[alternatives])])
                if len(alternatives) else None)


def train():
    rows = []
    for host in read(MANIFEST)["hosts"]:
        blind = ROOT/str(host["tic"])/"blind.json"
        if digest(blind)!=host["discovery_digest"]:
            raise ValueError("Discovery peak provenance mismatch")
        record=read(blind)
        seed=record["runs"]["masked"]["peak"]
        first=host["discovery_product"]
        spec=dict(product=first,sector=int(first.split("-")[1][1:]),tic=host["tic"],cadence_seconds=120)
        second=host["products"][0]
        obs,meta=observation(spec)
        if meta["sha256"]!=record["sha256"]:
            raise ValueError("Discovery FITS changed")
        later,meta2=fetch(second,CACHE,offline=True)
        curves=[preprocess(raw,CONF,"reflect")[0] for raw in (obs,later)]
        rows.append(dict(host=host["host"],tic=host["tic"],training_sectors=[spec["sector"],second["sector"]],
                         input_hashes=[meta["sha256"],meta2["sha256"]],seed={k:seed[k] for k in
                         ("period_days","epoch_btjd","duration_hours","grid_step_days")},refined=fit(curves,seed)))
    write_json(OUT/"clocks.json",rows)


def test_later():
    path=OUT/"clocks.json"
    fits={r["tic"]:r for r in read(path)}
    rows,details=[],[]
    for host in read(MANIFEST)["hosts"]:
        result=fits[host["tic"]]
        width=result["seed"]["duration_hours"]/24
        for i,product in enumerate(host["products"][1:]):
            if product["sector"] in result["training_sectors"]:
                raise ValueError("Sector overlap")
            obs,meta=fetch(product,CACHE,offline=True)
            lc,_=preprocess(obs,CONF,"reflect")
            row=dict(host=host["host"],sector=product["sector"],primary=i==0)
            measurements={}
            for key in ("seed","refined"):
                clock=result[key]
                m=measure(lc,clock["period_days"],clock["epoch_btjd"],width)
                measurements[key]=m
                for field in ("count","median_ppm","contrast","passes"):
                    row[key+"_"+field]=m[field]
            details.append(dict(**row,sha256=meta["sha256"],measurements=measurements))
            rows.append(row)
    write_json(OUT/"test.json",dict(clock_digest=digest(path),sectors=details))
    write_table(OUT/"summary.csv",rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["train","test"])
    if parser.parse_args().stage=="train":
        train()
    else:
        test_later()
