"""Enumerate public later sectors, then measure the previously saved ephemerides."""
import argparse
import json
import re
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.multiplanet.acquire import BASE, OUT
from science.multiplanet.search import companion_windows, subset
from science.storage import digest, utc_now, write_json
from science.vetting.phase4 import CONF, contrast, events

TARGETS = {"TOI-561", "TOI-776", "GJ 9827"}
MANIFEST = BASE / "later-sectors.json"
RESULT = OUT / "later-sectors"
CACHE = Path("data/phase6-later")


def read(path):
    return json.loads(path.read_text())


def discover():
    from astroquery.mast import Observations
    hosts = []
    for spec in read(BASE/"search.json"):
        if spec["host"] not in TARGETS:
            continue
        tic = spec["tic"]
        criteria = dict(obs_collection="TESS", provenance_name="SPOC", target_name=str(tic),
                        t_exptime=[119,121], dataproduct_type="timeseries", dataRights="PUBLIC")
        observations = Observations.query_criteria(**criteria)
        pattern = rf"tess\d{{13}}-s(\d{{4}})-{tic:016d}-(\d{{4}})-s"
        versions = {}
        for row in observations:
            oid = str(row["obs_id"])
            match = re.fullmatch(pattern, oid)
            if match:
                sector, version = map(int,match.groups())
                versions.setdefault(sector,[]).append((version,oid+"_lc.fits"))
        first = spec["products"][0]
        if first["product"] not in [p for _,p in versions.get(first["sector"],[])]:
            raise ValueError(f"Archive query failed the discovery product check for {tic}: {observations['obs_id']}")
        later = [dict(product=max(versions[s])[1],sector=s,tic=tic,cadence_seconds=120)
                 for s in sorted(versions) if s>first["sector"]]
        hosts.append(dict(host=spec["host"],tic=tic,criteria=criteria,matched_observations=len(observations),
                     discovery_product=first["product"],discovery_digest=digest(OUT/str(tic)/"blind.json"),products=later))
    write_json(MANIFEST,dict(retrieved_utc=utc_now(),service="MAST CAOM filtered observations",hosts=hosts))


def run(offline):
    specs={s["tic"]:s for s in read(BASE/"search.json")}
    rows=[]
    for host in read(MANIFEST)["hosts"]:
        tic=host["tic"]
        folder=OUT/str(tic)
        if digest(folder/"blind.json")!=host["discovery_digest"]:
            raise ValueError("Saved discovery record changed")
        k=read(folder/"blind.json")["runs"]["masked"]["peak"]
        with np.load(folder/"series.npz") as arrays:
            mid=np.median(arrays["time"])
        for i,product in enumerate(host["products"]):
            row=dict(host=host["host"],sector=product["sector"],primary=i==0,product=product["product"],
                     period_days=k["period_days"],epoch_btjd=k["epoch_btjd"],duration_hours=k["duration_hours"])
            rows.append(row)
            try:
                obs,meta=fetch(product,CACHE,offline=offline)
            except (OSError,ValueError) as exc:
                row.update(status="product unavailable",error=str(exc))
                continue
            lc,_=preprocess(obs,CONF,"reflect")
            keep,_,flags=companion_windows(lc.time,specs[tic])
            later=subset(lc,keep)
            measurements=events(later.time,later.flux,k["period_days"],k["epoch_btjd"],k["duration_hours"]/24)
            depths=[v for _,v in measurements]
            z=contrast(depths)
            n=round((np.median(later.time)-mid)/k["period_days"])
            row.update(sha256=meta["sha256"],source_url=meta["source_url"],usable=len(lc.time),retained=len(later.time),
                       mask_flags=flags,events=len(depths),cycle_depths=measurements,
                       median_ppm=float(np.median(depths)*1e6) if depths else None,contrast=z,
                       grid_step_shift_minutes=abs(n)*k["grid_step_days"]*1440,
                       status="insufficient" if z is None else "supported" if z>=3 else "below screen")
    write_json(RESULT/"measurements.json",rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("action",choices=["discover","measure","replay"])
    action=parser.parse_args().action
    if action=="discover":
        discover()
    else:
        run(action=="replay")
