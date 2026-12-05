"""Source-recovery injections into real TOI-2096 pixel baselines."""
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet import toi2096_prf_joint as joint
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-prf-injection")
DEPTHS = (0.06978444723645064, 0.1525482455994084, 2.803545592007212)
SOURCE_NAMES = tuple(joint.prf.SOURCES)
CLOCKS = joint.CLOCKS[:2]


def compress_with_checks(t, flux, model, width, region, templates, frozen):
    pixels = joint.prf.pixels
    gram, baseline, _, _ = joint.compress(t,flux,model,width,region,templates,frozen)
    for index in range(32):
        windows = list(pixels.event_windows(t,model,width,index/32))
        box = np.zeros(len(t),dtype=bool)
        for inside, _, _ in windows:
            box[inside] = True
        for _, before, after in windows:
            if box[before].any() or box[after].any():
                raise ValueError("An injection overlaps a sideband")
        if index == 1:
            original = pixels.event_images(t,flux,model,width,index/32)
            for template in templates.values():
                loss = DEPTHS[1]*template
                injected = flux.copy()
                injected[box] -= loss
                actual = pixels.event_images(t,injected,model,width,index/32)
                np.testing.assert_allclose(actual,original+loss,atol=1e-10,rtol=0)
    return gram, baseline


def classify(gram, projection, null_joint, null_drop):
    result = joint.fit(gram,projection)
    winner = np.sign(result["difference"])
    p_joint = (1 + len(null_joint) - np.searchsorted(null_joint,result["joint"],side="left")) / 10000
    contribution = np.where(winner>0,result["target_drop"],result["neighbor_drop"])
    p_source = (1 + len(null_drop) - np.searchsorted(null_drop,contribution,side="left")) / 10000
    supported = (winner!=0) & (p_joint<=.05) & (p_source<=.05)
    return winner, p_joint<=.05, supported


def evaluate(gram, projection, null_joint, null_drop):
    winner, joint_pass, supported = classify(gram,projection,null_joint,null_drop)
    return dict(trials=len(winner),target_picks=int(sum(winner>0)),neighbor_picks=int(sum(winner<0)),
                ties=int(sum(winner==0)),joint_passes=int(sum(joint_pass)),
                target_supported=int(sum(supported & (winner>0))),
                neighbor_supported=int(sum(supported & (winner<0))))


def main():
    original_path = joint.OUT/"fits.json"
    original = joint.prf.pixels.audit.source.read(original_path)["fits"]
    observed_depths = (*original["modulated"]["observed"]["amplitudes"],
                       original["known_c"]["observed"]["amplitudes"][0])
    if observed_depths != DEPTHS:
        raise ValueError("Recorded injection amplitudes differ from the frozen fit")
    sectors, each = joint.load_sectors(fit_images=compress_with_checks)
    null_indices = np.random.default_rng(2096).integers(32,size=(9999,len(sectors)))
    trials = np.random.default_rng(2026096).integers(32,size=(9999,len(sectors)))
    inputs, null = {}, {}
    for clock in CLOCKS:
        grams, projections = zip(*(s[clock] for s in each))
        gram = np.sum(grams,axis=0)
        pool = np.array(projections)
        np.testing.assert_allclose(joint.fit(gram,pool[:,0].sum(axis=0))["amplitudes"],
                                   original[clock]["observed"]["amplitudes"],atol=1e-12)
        null[clock] = joint.fit(gram,pool[np.arange(len(sectors)),null_indices].sum(axis=1))
        inputs[clock] = gram,pool[np.arange(len(sectors)),trials].sum(axis=1),pool[:,0].sum(axis=0,keepdims=True)
    null_joint = np.sort(np.maximum.reduce([null[c]["joint"] for c in CLOCKS]))
    null_drop = np.sort(np.maximum.reduce([null[c][k] for c in CLOCKS for k in ("target_drop","neighbor_drop")]))
    rows, overlays = [], []
    for clock,(gram,background,on_clock) in inputs.items():
        rows.append(dict(clock=clock,source="none",depth=0.,**evaluate(gram,background,null_joint,null_drop)))
        for depth in DEPTHS:
            for index,name in enumerate(SOURCE_NAMES):
                result = evaluate(gram,background+depth*gram[index],null_joint,null_drop)
                overlays.append(dict(clock=clock,source=name,depth=depth,
                                     **evaluate(gram,on_clock+depth*gram[index],null_joint,null_drop)))
                correct = result[name+"_supported"]
                incorrect = result[SOURCE_NAMES[1-index]+"_supported"]
                rows.append(dict(clock=clock,source=name,depth=depth,**result,
                                 correct_supported=correct,incorrect_supported=incorrect))
    write_table(OUT/"recovery.csv",rows)
    write_json(OUT/"summary.json",dict(sectors=sectors,prior_fit_sha256=digest(original_path),
               explicit_injection_checks=5*len(joint.CLOCKS)*len(SOURCE_NAMES),results=rows,
               frozen_phase_overlays=overlays))


if __name__ == "__main__":
    main()
