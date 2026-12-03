"""Separate data-access, photometric fitting and temporal evaluation stages."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet.search import bls
from science.multiplanet.two_sector import fit, read
from science.storage import digest, write_json
from science.vetting.drift import measure
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/fresh")
OUT = Path("reports/phase6/fresh")
CACHE = Path("data/phase6-fresh")


def tests(host):
    return [(role,host[role]) for role in ("primary","secondary") if host[role]]


def acquire(hosts, stage):
    products=[]
    if stage=="test":
        if not (OUT/"clocks.json").exists():
            raise ValueError("Save the training clocks first")
    for host in hosts:
        products.extend(host["training"] if stage=="train" else [s for _,s in tests(host)])
    def download(spec):
        try:
            _,meta=fetch(spec,CACHE)
            return dict(product=spec["product"],sha256=meta["sha256"],url=meta["source_url"])
        except (OSError,ValueError) as exc:
            return dict(product=spec["product"],error=str(exc))
    with ThreadPoolExecutor(4) as pool:
        write_json(OUT/f"{stage}-receipts.json",list(pool.map(download,products)))


def curve(spec):
    obs,_=fetch(spec,CACHE,offline=True)
    return preprocess(obs,CONF,"reflect")[0]


def train(hosts):
    rows=[]
    for h in hosts:
        row=dict(host=h["host"],tic=h["tic"])
        rows.append(row)
        try:
            curves=[curve(s) for s in h["training"]]
            peak,_,_=bls(curves[0])
            row.update(seed={k:peak[k] for k in ("period_days","duration_hours","epoch_btjd","grid_step_days","score","observed_events")},
                       reference_time_btjd=float(np.median(curves[0].time)),refined=fit(curves,peak))
        except (OSError,ValueError,ArithmeticError) as exc:
            row["error"]=str(exc)
    write_json(OUT/"clocks.json",dict(manifest_digest=digest(BASE/"manifest.json"),hosts=rows))


def evaluate(hosts):
    path=OUT/"clocks.json"
    clocks=read(path)
    if clocks["manifest_digest"]!=digest(BASE/"manifest.json"):
        raise ValueError("Manifest changed")
    fits={r["tic"]:r for r in clocks["hosts"]}
    rows=[]
    for h in hosts:
        fitted=fits[h["tic"]]
        for role,spec in tests(h):
            row=dict(host=h["host"],role=role,sector=spec["sector"])
            rows.append(row)
            if "error" in fitted:
                row["error"]=fitted["error"]
                continue
            try:
                lc=curve(spec)
                width=fitted["seed"]["duration_hours"]/24
                row["measurements"]={k:measure(lc,fitted[k]["period_days"],fitted[k]["epoch_btjd"],width)
                                      for k in ("seed","refined")}
            except (OSError,ValueError,ArithmeticError) as exc:
                row["error"]=str(exc)
    write_json(OUT/"evaluation.json",dict(clock_digest=digest(path),rows=rows))
    summary=[]
    for row in rows:
        short={k:v for k,v in row.items() if k!="measurements"}
        for arm,m in row.get("measurements",{}).items():
            for k in ("passes","count","median_ppm","contrast"):
                short[f"{arm}_{k}"]=m[k]
        summary.append(short)
    write_table(OUT/"summary.csv",summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["fetch-train","train","fetch-test","test"])
    stage=parser.parse_args().stage
    hosts=read(BASE/"manifest.json")["hosts"]
    if stage.startswith("fetch-"):
        acquire(hosts,stage.split("-")[1])
    elif stage=="train":
        train(hosts)
    else:
        evaluate(hosts)
