"""Freeze a TOI-labelled cohort, then download its public light curves."""
import argparse
import csv
import hashlib
import io
import json
import re
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import requests
from astroquery.mast import Observations

BASE = Path(__file__).parent
DATA = BASE / "dataset"
CACHE = Path("data/cosmothon-ml")
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TOI_QUERY = ("select toi,tid,tfopwg_disp,ra,dec,pl_orbper,pl_tranmid,pl_trandurh from toi "
             "where pl_orbper between 0.5 and 12 and pl_trandurh>0 and pl_tranmid is not null")
PS_QUERY = "select tic_id,pl_name,pl_orbper from ps where default_flag=1 and tran_flag=1 and tic_id is not null"
GROUPS = ("confirmed","FP","FA")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def write(path, value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def query(name, sql):
    result=requests.get(TAP,params={"query":sql,"format":"csv"},timeout=75)
    result.raise_for_status()
    rows=list(csv.DictReader(io.StringIO(result.content.decode("utf-8-sig"))))
    if not rows or len(result.content)>25_000_000:
        raise ValueError("Unexpected catalogue response")
    path=DATA/f"{name}.csv"
    path.write_bytes(result.content)
    return rows,dict(url=result.url,sha256=digest(path))


def order(label):
    return hashlib.sha256(f"cosmothon-2026:{label}".encode()).hexdigest()


def tiles(tics):
    rows=Observations.query_criteria(obs_collection="TESS",provenance_name="SPOC", target_name=list(map(str,tics)),
                                     t_exptime=[119,121],dataproduct_type="timeseries",dataRights="PUBLIC")
    result={}
    for oid in map(str, rows["obs_id"]):
        match=re.fullmatch(r"tess\d{13}-s(\d{4})-(\d{16})-(\d{4})-s",oid)
        if match:
            s,t,v=map(int,match.groups())
            result.setdefault(t,[]).append((s,-v,oid+"_lc.fits"))
    return {t:min(products) for t,products in result.items()}


def freeze():
    toi,ta=query("toi",TOI_QUERY)
    ps,pa=query("confirmed",PS_QUERY)
    confirmed={}
    for r in ps:
        if r["tic_id"].startswith("TIC ") and r["pl_orbper"]:
            confirmed.setdefault(int(r["tic_id"].split()[1]),[]).append(r)
    eligible={g:[] for g in GROUPS}
    unresolved=0
    for r in toi:
        disp=r["tfopwg_disp"]
        if disp not in ("CP","KP","FP","FA"):
            unresolved+=1
            continue
        if not all(r[k] for k in ("tid","ra","dec")):
            continue
        tic=int(r["tid"])
        p,t,w=(float(r[k]) for k in ("pl_orbper","pl_tranmid","pl_trandurh"))
        if not 2457000<t<2465000 or w/24/p>=.15:
            continue
        matches=[x for x in confirmed.get(tic,[]) if abs(float(x["pl_orbper"])/p-1)<=.01]
        group="confirmed" if disp in ("CP","KP") else disp
        if (group=="confirmed" and len(matches)!=1) or (group!="confirmed" and matches):
            continue
        eligible[group].append(dict(tic=tic,toi=r["toi"],label=group,disposition=disp,period=p,epoch=t-2457000,
                                    hours=w,ra=float(r["ra"]),dec=float(r["dec"]),confirmed_host_count=len(confirmed.get(tic,[]))))
    shortlist={}
    for group,rows in eligible.items():
        shortlist[group]=sorted(rows,key=lambda r:order(r["toi"]))[:180]
    tics=sorted({r["tic"] for rows in shortlist.values() for r in rows})
    inventory={}
    with ThreadPoolExecutor(5) as pool:
        for result in pool.map(tiles,[tics[i:i+70] for i in range(0,len(tics),70)]):
            inventory.update(result)
    seen=set()
    sky=[]
    chosen=[]
    for group,rows in shortlist.items():
        batch=[]
        for r in rows:
            tic=r["tic"]
            if tic in seen or tic not in inventory:
                continue
            a,d=np.deg2rad([r["ra"],r["dec"]])
            vec=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
            if any(np.linalg.norm(vec-s)<np.deg2rad(3/3600) for s in sky):
                continue
            seen.add(tic)
            sky.append(vec)
            sector,_,product=inventory[tic]
            batch.append(dict(**r,sector=sector,product=product))
            if len(batch)==48:
                break
        for i,r in enumerate(batch):
            r["split"]="train" if i<int(.6*len(batch)) else "validation" if i<int(.8*len(batch)) else "test"
        chosen.extend(batch)
        print(group,len(batch),flush=True)
    write(DATA/"manifest.json",dict(snapshot_utc=datetime.now(timezone.utc).isoformat(),sources={"TOI":ta,"PS":pa},
         unresolved_excluded=unresolved,eligible_counts={g:len(r) for g,r in eligible.items()},rows=chosen))


def fetch(r):
    tic=f"{r['tic']:016d}"
    target="/".join(tic[i:i+4] for i in range(0,16,4))
    name=r["product"]
    url=f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{r['sector']:04d}/{target}/{name}"
    path=CACHE/name
    record=dict(product=name,url=url)
    try:
        if not path.exists():
            for attempt in range(2):
                try:
                    response=requests.get(url,timeout=(10,35))
                    response.raise_for_status()
                    if not response.content.startswith(b"SIMPLE") or len(response.content)>12_000_000:
                        raise ValueError("Unexpected FITS payload")
                    temporary=path.with_suffix(".part")
                    temporary.write_bytes(response.content)
                    temporary.replace(path)
                    break
                except requests.RequestException:
                    if attempt:
                        raise
        record["sha256"]=digest(path)
    except (ValueError,OSError,requests.RequestException) as exc:
        record["error"]=str(exc)
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["freeze","download"])
    if parser.parse_args().stage=="freeze":
        freeze()
    else:
        CACHE.mkdir(parents=True,exist_ok=True)
        rows=json.loads((DATA/"manifest.json").read_text())["rows"]
        with ThreadPoolExecutor(12) as pool:
            write(DATA/"receipts.json",list(pool.map(fetch,rows)))
