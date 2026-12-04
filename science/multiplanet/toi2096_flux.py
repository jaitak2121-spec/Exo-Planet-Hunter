"""Compare known-planet-masked SAP and PDCSAP at two frozen clocks."""
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet import toi2096_repeat as source
from science.multiplanet.capped_attribution import BASE, transit_window
from science.multiplanet.cross_system import CONF, score
from science.multiplanet.search import subset
from science.multiplanet.toi1749_stack import inputs
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-flux")
REFS = BASE / "clocks.csv"


def prepare_products(obs):
    products = {}
    for name in ("SAP", "PDCSAP"):
        conf = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": name+"_FLUX"}}
        products[name], _ = preprocess(obs, conf, "reflect")
    return products


def audit(spec, refs, fit, *, collect=None):
    obs, meta = fetch(spec, Path(spec["cache"]), offline=True)
    if meta["sha256"] != spec["sha256"]:
        raise ValueError("Frozen observation differs")
    products = prepare_products(obs)
    for kind, model in fit["winners"].items():
        native = score(products["PDCSAP"], [], model, fit["width"])
        if native["depths_ppm"] != spec["depths_ppm"][kind]:
            raise ValueError("Native PDCSAP baseline differs")
    common = np.intersect1d(products["SAP"].time, products["PDCSAP"].time)
    excluded = {r["planet"]:transit_window(common,r) for r in refs}
    clean = common[~np.logical_or.reduce(list(excluded.values()))]
    valid_times = np.isfinite(obs.time)
    mask = np.zeros(len(obs.time),dtype=bool)
    mask[valid_times] = np.logical_or.reduce([transit_window(obs.time[valid_times],r) for r in refs])
    before = prepare_products(replace(obs, quality=np.where(mask, 1, obs.quality)))
    rows, depths = [], {}
    for stage, curves, times in (("unmasked",products,common), ("mask_after_trend",products,clean),
                                 ("mask_before_trend",before,clean)):
        depths[stage] = {}
        for name, lc in curves.items():
            lc = subset(lc, np.isin(lc.time,times))
            if not np.array_equal(lc.time,times):
                raise ValueError("Unmatched timestamps")
            if collect is not None:
                collect[(stage, name)] = lc
            depths[stage][name] = {}
            for kind,model in fit["winners"].items():
                measurement = score(lc,[],model,fit["width"])
                values = measurement["depths_ppm"]
                depths[stage][name][kind] = values
                rows.append(dict(sector=spec["sector"], stage=stage, product=name, clock=kind,
                                 cadences=len(times), windows=len(values), median_ppm=np.median(values),
                                 contrast=measurement["contrast"], passes=measurement["passes"]))
    return rows, dict(product=spec["product"], sha256=meta["sha256"], native_usable={
        name:len(lc.time) for name,lc in products.items()}, common=len(common), masked_union=len(common)-len(clean),
        excluded_by_planet={k:int(v.sum()) for k,v in excluded.items()}, depths_ppm=depths)


def main():
    with REFS.open() as stream:
        refs = [r for r in csv.DictReader(stream) if r["planet"] in {"TOI-2096 b","TOI-2096 c"}]
    if sorted(r["planet"] for r in refs) != ["TOI-2096 b", "TOI-2096 c"]:
        raise ValueError("Incomplete planet ephemerides")
    fit = source.read(source.FIT)["tracked"]
    records, details = [], {}
    for spec in inputs(source, "TOI-2096", 5):
        if spec["sector"] in (53,60):
            rows, details[str(spec["sector"])] = audit(spec,refs,fit)
            records.extend(rows)
    write_table(OUT/"scores.csv", records)
    write_json(OUT/"measurements.json",dict(fit_sha256=source.FIT_HASH, ephemerides_sha256=digest(REFS),
                                            training_width_days=fit["width"], sectors=details))


if __name__ == "__main__":
    main()
