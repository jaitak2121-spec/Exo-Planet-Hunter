"""Public two-minute SPOC census and fixed-clock replay for TOI-2096."""
import argparse
import re
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet.cross_system import CONF, MANIFEST, read, score
from science.storage import digest, utc_now, write_json

TIC = 142748283
INVENTORY = Path("experiments/phase6/toi2096-repeat/inventory.json")
OUT = Path("reports/phase6/toi2096-repeat")
CACHE = Path("data/phase6-toi2096-repeat")
FIT = Path("reports/phase6/capped-mask/TOI-2096/fit.json")
FIT_HASH = "c06ed08c2f881cade271568bb4758c60f01c620fcff732f24a14c5501f2cdc1d"


def discover(tic=TIC, known_sectors=(14,20,21,60), inventory=INVENTORY):
    from astroquery.mast import Observations
    criteria = dict(obs_collection="TESS", provenance_name="SPOC", target_name=str(tic),
                    t_exptime=[119,121], dataproduct_type="timeseries", dataRights="PUBLIC")
    rows = Observations.query_criteria(**criteria)
    versions = {}
    ids = sorted(map(str, rows["obs_id"]))
    for oid in ids:
        m = re.fullmatch(rf"tess\d{{13}}-s(\d{{4}})-{tic:016d}-(\d{{4}})-s", oid)
        if m:
            sector, version = map(int, m.groups())
            versions.setdefault(sector, []).append((version, oid + "_lc.fits"))
    if not set(known_sectors) <= versions.keys():
        raise ValueError("Census omitted a previously verified sector")
    products = [dict(tic=tic, sector=s, cadence_seconds=120, product=max(versions[s])[1]) for s in sorted(versions)]
    write_json(inventory, dict(service="MAST CAOM", retrieved=utc_now(), criteria=criteria,
                               observation_ids=ids, products=products))


def measure(offline, *, host="TOI-2096", fit_path=FIT, fit_hash=FIT_HASH, inventory=INVENTORY,
            cache=CACHE, output=OUT):
    if digest(fit_path) != fit_hash:
        raise ValueError("Frozen fit digest changed")
    fit = read(fit_path)["tracked"]
    previous = next(r for r in read(fit_path.with_name("test.json"))["rows"] if r["arm"]=="tracked")
    config = next(h for h in read(MANIFEST) if h["host"]==host)
    original = config["test"][0]
    training_end = max(p["sector"] for p in config["training"])
    obs, meta = fetch(original,Path(original["cache"]),offline=True)
    assert meta["sha256"] == original["sha256"]
    control, _ = preprocess(obs,CONF,"reflect")
    for kind, model in fit["winners"].items():
        check = score(control, [], model, fit["width"])
        assert check["depths_ppm"] == previous["models"][kind]["depths_ppm"]
        assert check["contrast"] == previous["models"][kind]["contrast"]
    rows, details = [], []
    for product in read(inventory)["products"]:
        sector = product["sector"]
        if sector<=training_end or sector==original["sector"]:
            continue
        obs, meta = fetch(product,cache,offline=offline)
        lc, _ = preprocess(obs,CONF,"reflect")
        models = {}
        for kind, model in fit["winners"].items():
            result = score(lc, [], model, fit["width"])
            depths = result["depths_ppm"]
            models[kind] = depths
            rows.append(dict(sector=sector,clock=kind,windows=len(depths),
                             median_ppm=np.median(depths) if depths else None,contrast=result["contrast"],
                             status="insufficient" if result["contrast"] is None else
                                    ("passes" if result["passes"] else "below screen")))
        details.append(dict(**product, sha256=meta["sha256"], source_url=meta["source_url"],
                            usable_cadences=len(lc.time), start_btjd=lc.time[0],end_btjd=lc.time[-1],depths_ppm=models))
    write_table(output/"scores.csv",rows)
    write_json(output/"measurements.json",dict(fit_sha256=fit_hash, inventory_sha256=digest(inventory),
               training_width_days=fit["width"],**{f"sector{original['sector']}_exact_replay": True},sectors=details))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["discover","measure","replay"])
    stage=parser.parse_args().stage
    if stage=="discover":
        discover()
    else:
        measure(stage=="replay")
