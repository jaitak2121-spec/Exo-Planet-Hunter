"""Audit SAP/PDCSAP agreement and event noise in the sealed TOI-237 c forecast."""
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet import discovery_controls as discovery
from science.multiplanet import toi237_joint_timing as timing
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF, contrast
from science.detection.bls import phase_days

OUT = Path("reports/phase6/toi237-sector69-flux")
PROTOCOL = Path("experiments/phase6/toi237-sector69-flux/PROTOCOL.md")
KEYS = ("SAP", "PDCSAP")
OFFSETS = range(64)


def stats(depths):
    if len(depths) < 3:
        return dict(windows=len(depths), median_ppm=None, scatter_ppm=None, contrast=None)
    return dict(windows=len(depths), median_ppm=float(np.median(depths)),
                scatter_ppm=float(np.std(depths, ddof=1)), contrast=contrast(depths))


def profiles(curve, clock, offset, measurement):
    p = clock["period_days"]
    ep = clock["epoch_btjd"] + p * offset
    width = clock["duration_hours"] / 24
    phase = phase_days(curve.time, p, ep)
    cycles = np.rint((curve.time - ep) / p)
    rows = {}
    for n, depth in zip(measurement["cycles"], measurement["depths_ppm"], strict=True):
        active = cycles == n
        left = curve.flux[active & (phase < -.65 * width) & (phase > -2 * width)]
        right = curve.flux[active & (phase > .65 * width) & (phase < 2 * width)]
        core = curve.flux[active & (abs(phase) < width / 2)]
        a, b = map(np.median, (left, right))
        if min(len(left), len(right), len(core)) < 5:
            raise ValueError("Window extraction disagrees with the original phase scorer")
        np.testing.assert_allclose(((a + b) / 2 - np.median(core)) * 1e6, depth, atol=1e-8, rtol=0)
        side = np.r_[left - a, right - b]
        scatter = 1.4826 * float(np.median(abs(side - np.median(side))))
        rows[n] = dict(cycle=n, btjd=ep + n * p, depth_ppm=depth, sideband_scatter_ppm=scatter * 1e6,
                       sideband_step_ppm=float((b - a) * 1e6),
                       core_count=len(core), before_count=len(left), after_count=len(right))
    return rows


def same_noise_screen(paired):
    cycles = list(paired[KEYS[0]])
    if cycles != list(paired[KEYS[1]]):
        raise ValueError("Matched SAP and PDCSAP windows disagree")
    if len(cycles) < 5:
        return None
    values = np.array([[paired[name][n]["sideband_scatter_ppm"] for n in cycles] for name in KEYS])
    median = np.median(values, axis=1)
    if np.any(median <= 0.):
        raise ValueError("Sideband scatter cannot be normalized")
    ranks = (values / median[:, None]).mean(axis=0)
    worst = sorted(zip(ranks, cycles, strict=True), key=lambda x: (-x[0], x[1]))[:2]
    return [n for _, n in worst]


def main():
    host, _ = timing.inputs()
    training = read(timing.TRAINING)
    frozen_file = timing.OUT / "sector69.json"
    archive = read(frozen_file)
    if archive["training_sha256"] != digest(timing.TRAINING):
        raise ValueError("Frozen joint fit changed")
    frozen = archive["results"]["selected"]
    clock = training["selected"]
    obs, receipt = fetch(host["products"][2], discovery.CACHE, offline=True)
    if receipt["sha256"] != frozen["coverage"]["sha256"]:
        raise ValueError("Frozen sector 69 photometry changed")
    curves = {}
    for name in KEYS:
        conf = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        curves[name], _ = preprocess(obs, conf, "reflect")
    native = curves["PDCSAP"]
    retained, _, _ = companion_windows(native.time, host)
    if [score(subset(native, retained), clock, i / 64) for i in OFFSETS] != frozen["controls"]:
        raise ValueError("Frozen PDCSAP sector 69 phase scores did not reproduce")
    common = np.intersect1d(*(curve.time for curve in curves.values()))
    keep, _, _ = companion_windows(common, host)
    masked = {k: subset(curve, np.isin(curve.time, common[keep])) for k, curve in curves.items()}
    phase_rows, on_profiles = [], None
    for i in OFFSETS:
        measured = {k: score(curve, clock, i / 64) for k, curve in masked.items()}
        windows = {k: profiles(curve, clock, i / 64, measured[k]) for k, curve in masked.items()}
        rejected = same_noise_screen(windows)
        filtered = {} if rejected is None else {k: stats(
            [v["depth_ppm"] for n, v in w.items() if n not in rejected]
        ) for k, w in windows.items()}
        phase_rows.append(dict(phase=i / 64, omitted_cycles=rejected, matched=measured, screened=filtered))
        if i == 0:
            on_profiles = windows
    summary, table = {}, []
    for name, events in on_profiles.items():
        depths = [x["depth_ppm"] for x in events.values()]
        loo = []
        for i, x in enumerate(events.values()):
            row = stats(depths[:i] + depths[i + 1:])
            loo.append(dict(omitted_cycle=x["cycle"], **row))
            table.append(dict(product=name, **x, omitted_by_sideband_screen=x["cycle"] in (
                phase_rows[0]["omitted_cycles"] or []
            ), leave_one_out_median_ppm=row["median_ppm"], leave_one_out_contrast=row["contrast"]))
        summary[name] = dict(observed=stats(depths), noise_screen=phase_rows[0]["screened"].get(name),
                             matched_rank=phase_rank([valid_depth(r["matched"][name]) for r in phase_rows]),
                             screened_rank=phase_rank([r["screened"].get(name, {}).get("median_ppm")
                                                       for r in phase_rows]), leave_one_out=loo)
    write_table(OUT / "windows.csv", table)
    write_json(OUT / "audit.json", dict(protocol_sha256=digest(PROTOCOL), timing_fit_sha256=digest(timing.TRAINING),
               original_test_sha256=digest(frozen_file), fits_sha256=receipt["sha256"],
               native={k: len(c.time) for k, c in curves.items()}, common=len(common),
               masked_cadences=int((~keep).sum()), results=summary, phase_controls=phase_rows))


if __name__ == "__main__":
    main()
