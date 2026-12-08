"""Stress-test source attribution at the measured HD 23472 aperture depth."""
import csv
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet import hd23472_sector69_prf_injection as injection
from science.multiplanet.toi904_prf_mismatch import SCENARIOS, paired, perturb
from science.multiplanet.two_sector import read
from science.storage import digest, write_json

BASE = Path("experiments/phase6/hd23472-sector69-prf-mismatch")
OUT = Path("reports/phase6/hd23472-sector69-prf-mismatch")
MATCHED = injection.OUT / "trials.csv"
MATCHED_SUMMARY = injection.OUT / "summary.json"


def check_nominal(row, reference):
    exact = ("winner", "supported")
    integers = ("events", "core_cadences", "best_rank", "abs_delta_rank")
    floating = ("phase_fraction", "target_score", "neighbor_score", "delta", "lower_95", "upper_95",
                "cutout_loss_e_per_s", "aperture_loss_e_per_s")
    if any(row[k] != reference[k] for k in exact) or any(row[k] != int(reference[k]) for k in integers):
        raise ValueError(f'Archived outcome differs at phase {row["phase_index"]} for {row["injected_source"]}')
    np.testing.assert_allclose([row[k] for k in floating], [float(reference[k]) for k in floating],
                               rtol=1e-12, atol=1e-12)


def summarize(rows):
    summary = []
    for scenario, *_ in SCENARIOS:
        for source in injection.NAMES:
            group = [r for r in rows if r["phase_index"] != 0 and r["scenario"] == scenario
                     and r["injected_source"] == source]
            other = next(name for name in injection.NAMES if name != source)
            summary.append(dict(scenario=scenario, injected_source=source, trials=len(group),
                                correct_picks=sum(r["winner"] == source for r in group),
                                wrong_picks=sum(r["winner"] == other for r in group),
                                ties=sum(r["winner"] == "tie" for r in group),
                                correct_supported=sum(r["supported"] == source for r in group),
                                wrong_supported=sum(r["supported"] == other for r in group),
                                changed_winners=sum(r["changed_winner"] for r in group),
                                swapped_stars=sum(r["swapped_star"] for r in group),
                                changed_support=sum(r["changed_support"] for r in group)))
    return summary


def run():
    samples, nominal, aperture, continuum, prior_image, prior = injection.inputs()
    profiles = perturb(read(injection.FIT), nominal, calibrations=injection.prf.CALIBRATIONS,
                       cache=injection.prf.CACHE, names=injection.NAMES)
    with MATCHED.open() as stream:
        references = {(int(row["phase_index"]), row["injected_source"]): row for row in csv.DictReader(stream)}
    phases = [i for i, sample in enumerate(samples) if len(sample) >= 3]
    previous = read(MATCHED_SUMMARY)
    if phases != previous["usable_phases"] or set(references) != {
            (phase, source) for phase in phases for source in ("none", *injection.NAMES)}:
        raise ValueError("Matched trial schedule changed")
    originals = {i: injection.images(samples[i], 0.) for i in phases}
    stacks = np.array([np.nanmedian(originals[i], axis=0) for i in phases])
    if not np.array_equal(stacks[0], np.array(prior_image["image"], dtype=float), equal_nan=True):
        raise ValueError("Frozen difference image changed")
    use = np.array(prior["pixel_mask"], dtype=bool)
    aperture_loss = injection.DEPTH_PPM * continuum / 1e6
    if aperture_loss != previous["aperture_loss_e_per_s"]:
        raise ValueError("Measured aperture dose changed")
    rows, controls = [], []
    for j, i in enumerate(phases):
        count = len(samples[i])
        other = stacks[np.arange(len(phases)) != j][:, use]
        sigma = other.std(axis=0, ddof=1)
        if np.median(sigma) <= 0:
            raise ValueError("Off-phase variance is degenerate")
        weights = np.maximum(sigma, np.median(sigma) / 2)**-2
        bootstrap = np.random.default_rng(904).integers(count, size=(500, count))
        args = dict(other=other, templates=nominal[:, use], weights=weights, bootstrap_indices=bootstrap)
        common = dict(phase_index=i, phase_fraction=injection.origin.OFFSETS[i], events=count,
                      core_cadences=sum(len(core) for core, _ in samples[i]))
        control = dict(common, injected_source="none", cutout_loss_e_per_s=0., aperture_loss_e_per_s=0.,
                       **injection.classify(originals[i][:, use], **args))
        check_nominal(control, references[i, "none"])
        controls.append(control)
        for scenario, responses in profiles.items():
            doses = aperture_loss / responses[:, aperture].sum(axis=1)
            for source, dose, profile in zip(injection.NAMES, doses, responses, strict=True):
                loss = dose * profile
                injected = injection.images(samples[i], loss)
                np.testing.assert_allclose(injected, originals[i] + loss, atol=1e-10, rtol=0)
                np.testing.assert_allclose(loss[aperture].sum(), aperture_loss, atol=1e-12, rtol=0)
                result = dict(common, scenario=scenario, injected_source=source, cutout_loss_e_per_s=float(dose),
                              aperture_loss_e_per_s=float(loss[aperture].sum()),
                              **injection.classify(injected[:, use], **args))
                ref = references[i, source]
                if scenario == "nominal":
                    check_nominal(result, ref)
                rows.append(dict(result, **paired(result, ref)))
    recovery = summarize(rows)
    paths = (BASE / "PROTOCOL.md", MATCHED, MATCHED_SUMMARY, injection.FIT, injection.prf.CALIBRATIONS,
             injection.origin.RECEIPT)
    write_table(OUT / "trials.csv", rows)
    write_table(OUT / "recovery.csv", recovery)
    write_json(OUT / "summary.json", dict(
        source_sha256={str(path): digest(path) for path in paths}, aperture_depth_ppm=injection.DEPTH_PPM,
        aperture_loss_e_per_s=aperture_loss, fit_pixels=int(use.sum()), usable_phases=phases,
        scenarios=[dict(name=name, along_pixels=x, across_pixels=y, width_factor=width)
                   for name, x, y, width in SCENARIOS],
        nominal_trials_verified=len(controls) + sum(r["scenario"] == "nominal" for r in rows),
        injection_trials=len(rows), uninjected_shifted_supported=sum(r["supported"] != "none" for r in controls[1:]),
        recovery=recovery, frozen_phase_overlays=[r for r in rows if r["phase_index"] == 0]))
    print(f"{len(rows)} injected trials, {len(phases)} usable phases", flush=True)


if __name__ == "__main__":
    run()
