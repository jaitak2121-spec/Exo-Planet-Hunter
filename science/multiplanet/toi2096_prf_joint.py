"""Fit shared target and neighbor loss amplitudes across five TESS sectors."""
import csv
from pathlib import Path

import numpy as np

from science.multiplanet import toi2096_prf as prf
from science.multiplanet.toi2096_prf_five_sources import BASE
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-prf-joint")
CLOCKS = ("linear", "modulated", "known_c")


def compress(t, flux, model, width, region, templates, frozen, *, with_mask=False):
    samples = [prf.pixels.event_images(t, flux, model, width, i/32) for i in range(32)]
    stacks = np.array([np.nanmedian(a, axis=0) for a in samples])
    if frozen is not None and not np.array_equal(stacks[0], np.array(frozen,dtype=float), equal_nan=True):
        raise ValueError("Frozen image mismatch")
    keep = region & np.isfinite(stacks).all(axis=0)
    sigma = stacks[1:,keep].std(axis=0, ddof=1)
    weight = np.maximum(sigma, np.median(sigma)/2)**-2
    axes = np.array([templates[k][keep] for k in prf.SOURCES])
    axes -= np.average(axes, weights=weight, axis=1)[:,None]
    result = (axes*weight)@axes.T, stacks[:,keep]@(axes*weight).T, samples[0][:,keep], (axes*weight).T
    return (*result,keep) if with_mask else result


def fit(gram, projection):
    diagonal = np.diag(gram)
    single = np.maximum(projection,0)**2 / diagonal
    separate = np.maximum(projection,0) / diagonal
    interior = projection @ np.linalg.inv(gram)
    gain = np.where(np.all(interior >= 0,axis=-1), np.sum(interior*projection,axis=-1), -np.inf)
    choices = np.stack((single[...,0],single[...,1],gain),axis=-1)
    best = np.argmax(choices,axis=-1)
    amps = np.where((best==2)[...,None], interior, separate*np.stack((best==0,best==1),axis=-1))
    joint = choices.max(axis=-1)
    return dict(amplitudes=amps, joint=joint, target_only=single[...,0], neighbor_only=single[...,1],
                target_drop=joint-single[...,1], neighbor_drop=joint-single[...,0],
                difference=single[...,0]-single[...,1])


def evaluate(data, phases, rng):
    grams, projections, events, transforms = zip(*data)
    gram = np.sum(grams,axis=0)
    projection = np.array(projections)
    common = fit(gram,projection.sum(axis=0))
    randomized = fit(gram,projection[np.arange(len(data)),phases].sum(axis=1))
    boot = []
    for images, transform in zip(events,transforms):
        indices = rng.integers(len(images),size=(500,len(images)))
        boot.append(np.median(images[indices],axis=1)@transform)
    bootstrap = fit(gram,np.sum(boot,axis=0))
    omission = [fit(gram-g,projection[:,0].sum(axis=0)-p[0]) for g,p in zip(grams,projections)]
    summary = dict(event_counts=[len(x) for x in events], observed={k:v[0].tolist() for k,v in common.items()},
                   ranks={k:int(np.sum(common[k]>=common[k][0])) for k in ("joint","target_drop","neighbor_drop")},
                   bootstrap95={k:np.percentile(v,[2.5,97.5],axis=0).tolist() for k,v in bootstrap.items()},
                   leave_one_out=[{k:v.tolist() for k,v in r.items()} for r in omission],
                   common_phases={k:v.tolist() for k,v in common.items()})
    return summary, randomized


def load_sectors(*, fit_images=compress, perturbations=None):
    pixels = prf.pixels
    source = pixels.audit.source
    prior = source.read(pixels.BASE/"sources.json")
    if digest(pixels.BASE/"gaia.csv") != prior["gaia_sha256"]:
        raise ValueError("Gaia input differs")
    old_images = source.read(pixels.OUT/"diagnostics.json")
    receipts = prior["products"] + source.read(BASE/"pixels.json")
    calibrations = source.read(prf.BASE/"calibrations.json") + source.read(BASE/"calibrations.json")
    with pixels.audit.REFS.open() as stream:
        refs = [r for r in csv.DictReader(stream) if r["planet"] in {"TOI-2096 b","TOI-2096 c"}]
    frozen = source.read(source.FIT)["tracked"]
    specs = pixels.inputs(source,"TOI-2096",5)
    sectors = [s["sector"] for s in specs]
    each = []
    for spec in specs:
        n = spec["sector"]
        receipt = next(r for r in receipts if r["sector"]==n)
        old = old_images.get(str(n))
        each.append(prf.fit_sector(spec,receipt,[r for r in calibrations if r["sector"]==n],frozen,refs,
                                  old["diagnostics"] if old else None,fit_images=fit_images,perturbations=perturbations))
    return sectors, each


def main():
    sectors, each = load_sectors()
    source = prf.pixels.audit.source
    phases = np.random.default_rng(2096).integers(32,size=(9999,len(sectors)))
    rng = np.random.default_rng(2096)
    summary, random = {}, {}
    for clock in CLOCKS:
        summary[clock], random[clock] = evaluate([x[clock] for x in each],phases,rng)
    max_joint = np.maximum(random["linear"]["joint"],random["modulated"]["joint"])
    max_drop = np.maximum.reduce([random[c][k] for c in CLOCKS[:2] for k in ("target_drop","neighbor_drop")])
    for clock in CLOCKS[:2]:
        r = summary[clock]
        r["adjusted_p"] = {k:(1+int(np.sum(null>=r["observed"][k])))/10000 for k,null in
                           (("joint",max_joint),("target_drop",max_drop),("neighbor_drop",max_drop))}
    write_json(OUT/"fits.json",dict(sectors=sectors,clock_sha256=source.FIT_HASH,
                                  source_ids=prf.SOURCES, fits=summary))


if __name__=="__main__":
    main()
