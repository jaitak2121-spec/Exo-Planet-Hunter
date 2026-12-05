"""Paired injection recovery with perturbed input and fixed recovery PRFs."""
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet import toi2096_prf_injection as injection
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-prf-mismatch")
JOINT = injection.joint
PERTURBATIONS = (
    ("along_-0.10", -.10, 0., 1.), ("along_+0.10", .10, 0., 1.),
    ("along_-0.25", -.25, 0., 1.), ("along_+0.25", .25, 0., 1.),
    ("across_-0.25", 0., -.25, 1.), ("across_+0.25", 0., .25, 1.),
    ("width_0.80", 0., 0., .8), ("width_0.90", 0., 0., .9),
    ("width_1.10", 0., 0., 1.1), ("width_1.20", 0., 0., 1.2),
    ("along_-0.25_width_1.20", -.25, 0., 1.2),
    ("along_+0.25_width_1.20", .25, 0., 1.2),
)


def projections(t, flux, model, width, region, templates, frozen):
    gram, baseline, _, transform, keep = JOINT.compress(
        t,flux,model,width,region,templates,frozen,with_mask=True)
    shifts = {"nominal":gram}
    for label, *_ in PERTURBATIONS:
        shifts[label] = np.array([templates[label][name][keep] for name in injection.SOURCE_NAMES]) @ transform
    pixels = JOINT.prf.pixels
    windows = list(pixels.event_windows(t,model,width,1/32))
    box = np.zeros(len(t),dtype=bool)
    for inside, _, _ in windows:
        box[inside] = True
    if any(box[before].any() or box[after].any() for _,before,after in windows):
        raise ValueError("Injected mask overlaps a sideband")
    original = pixels.event_images(t,flux,model,width,1/32)
    for label in (PERTURBATIONS[-2][0],PERTURBATIONS[-1][0]):
        for name in injection.SOURCE_NAMES:
            loss = injection.DEPTHS[1]*templates[label][name]
            perturbed = flux.copy()
            perturbed[box] -= loss
            actual = pixels.event_images(t,perturbed,model,width,1/32)
            np.testing.assert_allclose(actual,original+loss,atol=1e-10,rtol=0)
    return gram, baseline, shifts


def main():
    prior_path = injection.OUT/"summary.json"
    prior = JOINT.prf.pixels.audit.source.read(prior_path)
    sectors, each = JOINT.load_sectors(fit_images=projections,perturbations=PERTURBATIONS)
    if sectors != prior["sectors"]:
        raise ValueError("Sector roster differs from matched experiment")
    shape = (9999,len(sectors))
    null_indices = np.random.default_rng(2096).integers(32,size=shape)
    trial_indices = np.random.default_rng(2026096).integers(32,size=shape)
    null, models = {}, {}
    for clock in injection.CLOCKS:
        grams, baselines, shifts = zip(*(s[clock] for s in each))
        gram = np.sum(grams,axis=0)
        pool = np.array(baselines)
        null[clock] = JOINT.fit(gram,pool[np.arange(len(sectors)),null_indices].sum(axis=1))
        summed = {k:np.sum([s[k] for s in shifts],axis=0) for k in shifts[0]}
        models[clock] = gram,pool[np.arange(len(sectors)),trial_indices].sum(axis=1),summed
    null_joint = np.sort(np.maximum.reduce([r["joint"] for r in null.values()]))
    null_drop = np.sort(np.maximum.reduce([r[k] for r in null.values() for k in ("target_drop","neighbor_drop")]))
    expected = {(r["clock"],r["source"],r["depth"]):r for r in prior["results"]}
    rows = []
    for clock,(gram,background,shifts) in models.items():
        controls = injection.evaluate(gram,background,null_joint,null_drop)
        if any(v != expected[clock,"none",0.][k] for k,v in controls.items()):
            raise ValueError("Uninjected counts differ from frozen baseline")
        for depth in injection.DEPTHS[:2]:
            for index,name in enumerate(injection.SOURCE_NAMES):
                correct_sign = 1 if index==0 else -1
                nominal, _, _ = injection.classify(gram,background+depth*shifts["nominal"][index],
                                                    null_joint,null_drop)
                for label, response in shifts.items():
                    projected = background+depth*response[index]
                    stats = injection.evaluate(gram,projected,null_joint,null_drop)
                    outcomes, _, supported = injection.classify(gram,projected,null_joint,null_drop)
                    if label=="nominal" and any(v != expected[clock,name,depth][k] for k,v in stats.items()):
                        raise ValueError("Nominal injection differs from frozen baseline")
                    rows.append(dict(clock=clock,source=name,depth=depth,scenario=label,**stats,
                            correct_picks=int(sum(outcomes==correct_sign)),
                            correct_supported=int(sum(supported & (outcomes==correct_sign))),
                            incorrect_supported=int(sum(supported & (outcomes==-correct_sign))),
                            changed_picks=int(sum(outcomes!=nominal))))
    write_table(OUT/"recovery.csv",rows)
    write_json(OUT/"summary.json",dict(sectors=sectors, scenarios=PERTURBATIONS,
                 prior_sha256=digest(prior_path),nominal_counts_verified=True,results=rows))


if __name__=="__main__":
    main()
