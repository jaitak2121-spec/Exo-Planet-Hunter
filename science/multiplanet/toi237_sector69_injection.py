"""Inject the published TOI-237 c depth before preprocessing sector 69."""
from pathlib import Path

import numpy as np
from scipy.constants import G

from science.benchmark.injections import Transit, inject, transit_drop
from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.multiplanet import discovery_controls as discovery
from science.multiplanet import toi237_joint_timing as timing
from science.multiplanet import toi237_sector69_flux as audit
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.search import CADENCE, companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

OUT = Path("reports/phase6/toi237-sector69-injection")
PROTOCOL = Path("experiments/phase6/toi237-sector69-injection/PROTOCOL.md")
AUDIT = audit.OUT / "audit.json"
DEPTH_PPM = 3140
HOURS = .827
IMPACT = .25
EXPOSURES = 5
SOURCE = "https://doi.org/10.1093/mnras/stag710"


def model(clock, shift):
    period = clock["period_days"]
    radius = np.sqrt(DEPTH_PPM / 1e6)
    separation_squared = IMPACT**2 + ((1 + radius)**2 - IMPACT**2) / np.sin(np.pi * HOURS / (24 * period))**2
    density = float(3 * np.pi * separation_squared**1.5 / (G * 1000 * (period * 86400)**2))
    transit = Transit(period, clock["epoch_btjd"] + shift * period, DEPTH_PPM, density, IMPACT)
    np.testing.assert_allclose(transit.duration_days * 24, HOURS, atol=1e-12, rtol=0)
    return transit


def phase_summary(phases, index):
    observed = phases[index]
    values = [valid_depth(row) for row in phases]
    rank = phase_rank(values[index:] + values[:index])
    return dict(depth_ppm=observed["median_ppm"], contrast=observed["contrast"], windows=observed["count"],
                rank=rank["rank"], valid_offsets=rank["valid_offsets"], tail_fraction=rank["tail_fraction"],
                recovered=bool(observed["passes"]),
                strong=bool(observed["passes"] and rank["tail_fraction"] is not None and rank["tail_fraction"] <= .05))


def aggregate(rows):
    included = [r for r in rows if r["phase_index"] != 0]
    eligible = [r for r in included if r["windows"] >= 3]
    improvements = [r["depth_change_ppm"] for r in included if r["depth_change_ppm"] is not None]
    return dict(schedules=len(included), eligible=len(eligible),
                recovered=sum(r["recovered"] for r in included),
                recovered_and_top_5pct=sum(r["strong"] for r in included),
                uninjected_passes=sum(r["prior_recovered"] for r in included),
                uninjected_passes_and_top_5pct=sum(r["prior_strong"] for r in included),
                median_depth_change_ppm=float(np.median(improvements)),
                depth_change_range_ppm=[min(improvements), max(improvements)],
                windows_range=[min(r["windows"] for r in included), max(r["windows"] for r in included)])


def run():
    host, _ = timing.inputs()
    obs, receipt = fetch(host["products"][2], discovery.CACHE, offline=True)
    archived = read(AUDIT)
    if archived["fits_sha256"] != receipt["sha256"] or archived["timing_fit_sha256"] != digest(timing.TRAINING):
        raise ValueError("Frozen FITS or timing inputs differ")
    clock = read(timing.TRAINING)["selected"]
    configs = {name: {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": name + "_FLUX"}}
               for name in audit.KEYS}
    curves = {name: preprocess(obs, config, "reflect")[0] for name, config in configs.items()}
    common = np.intersect1d(*(c.time for c in curves.values()))
    keep, _, _ = companion_windows(common, host)
    times = common[keep]
    if len(common) != archived["common"] or int((~keep).sum()) != archived["masked_cadences"]:
        raise ValueError("Uninjected cadence selection differs")
    rows, results = [], {}
    for name, curve in curves.items():
        cut = subset(curve, np.isin(curve.time, times))
        controls = [score(cut, clock, p / 64) for p in audit.OFFSETS]
        if controls != [r["matched"][name] for r in archived["phase_controls"]]:
            raise ValueError(f"Uninjected {name} phase measurements changed")
        continuum = curve.summary["normalization_electrons_per_second"]
        per_product = []
        for i in audit.OFFSETS:
            transit = model(clock, i / 64)
            modified = inject(obs, name + "_FLUX", transit, continuum, CADENCE, EXPOSURES)
            injected, _ = preprocess(modified, configs[name], "reflect")
            if not np.array_equal(injected.time, curve.time):
                raise ValueError("Injection changed valid cadence selection")
            masked = subset(injected, np.isin(injected.time, times))
            measured = [score(masked, clock, p / 64) for p in audit.OFFSETS]
            outcome = phase_summary(measured, i)
            prior = phase_summary(controls, i)
            delta = (outcome["depth_ppm"] - prior["depth_ppm"]
                     if outcome["depth_ppm"] is not None and prior["depth_ppm"] is not None else None)
            row = dict(product=name, phase_index=i, phase_fraction=i / 64,
                       injected_cadences=int(np.count_nonzero(transit_drop(times, transit, CADENCE, EXPOSURES))),
                       **outcome, **{"prior_" + k: v for k, v in prior.items()}, depth_change_ppm=delta)
            per_product.append(row)
        rows.extend(per_product)
        results[name] = dict(shifted=aggregate(per_product), frozen_overlay=per_product[0])
        print(name, results[name]["shifted"], flush=True)
    write_table(OUT / "trials.csv", rows)
    write_json(OUT / "summary.json", dict(
        fingerprints={str(p): digest(p) for p in (PROTOCOL, AUDIT, timing.TRAINING)},
        sector=69, depth_ppm=DEPTH_PPM, injected_duration_hours=HOURS, impact=IMPACT,
        published_source=SOURCE, frozen_clock=clock, results=results))


if __name__ == "__main__":
    run()
