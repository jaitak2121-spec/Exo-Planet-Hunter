"""Stress-test TOI-904 PRF recovery with changed injection profiles and fixed fits."""
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates

from science.benchmark.run import write_table
from science.multiplanet import toi904_prf_injection as inj
from science.multiplanet.two_sector import read
from science.storage import digest, write_json

BASE = Path("experiments/phase6/toi904-sector27-prf-mismatch")
OUT = Path("reports/phase6/toi904-sector27-prf-mismatch")
SCENARIOS = (
    ("nominal", 0., 0., 1.),
    ("along_-0.10", -.10, 0., 1.), ("along_+0.10", .10, 0., 1.),
    ("along_-0.25", -.25, 0., 1.), ("along_+0.25", .25, 0., 1.),
    ("across_-0.25", 0., -.25, 1.), ("across_+0.25", 0., .25, 1.),
    ("width_0.80", 0., 0., .8), ("width_0.90", 0., 0., .9),
    ("width_1.10", 0., 0., 1.1), ("width_1.20", 0., 0., 1.2),
    ("along_-0.25_width_1.20", -.25, 0., 1.2),
    ("along_+0.25_width_1.20", .25, 0., 1.2),
)
DOSES = ("measured_prf", "measured_aperture")


def perturb(prior, nominal, *, calibrations=inj.prf.CALIBRATIONS, cache=inj.prf.CACHE, names=inj.NAMES):
    """Use the archived detector interpolation before shifting the oversampled PRF."""
    records = read(calibrations)["calibrations"]
    weights = {row["file"]: row["weight"] for row in prior["interpolation"]}
    if set(weights) != {row["file"] for row in records} or not np.isclose(sum(weights.values()), 1.):
        raise ValueError("Archived interpolation weights are invalid")
    blend = np.zeros((117, 117))
    for row in records:
        path = cache / row["file"]
        if digest(path) != row["sha256"]:
            raise ValueError("Calibrated response changed")
        blend += weights[row["file"]] * fits.getdata(path)
    positions = np.array([prior["positions"][source] for source in names])
    along = positions[1] - positions[0]
    along /= np.linalg.norm(along)
    across = np.array([-along[1], along[0]])
    yy, xx = np.indices(nominal.shape[1:])
    profiles = {}
    for name, x, y, width in SCENARIOS:
        shifted = positions + x * along + y * across
        responses = []
        for sx, sy in shifted:
            pixels = map_coordinates(blend, [58 + 9 * (yy - sy) / width, 58 + 9 * (xx - sx) / width],
                                     order=1, mode="constant", cval=0.)
            responses.append(pixels / pixels.sum())
        profiles[name] = np.array(responses)
    np.testing.assert_array_equal(profiles["nominal"], nominal)
    return profiles


def key(row):
    return int(row["phase_index"]), row["condition"], row["injected_source"]


def check_nominal(row, reference):
    for name in ("winner", "supported"):
        if row[name] != reference[name]:
            raise ValueError(f"Nominal classification changed for {key(row)}")
    for name in ("covered_events", "injected_cadences", "best_rank", "abs_delta_rank"):
        if row[name] != int(reference[name]):
            raise ValueError(f"Nominal count or rank changed for {key(row)}: {name}")
    names = ("target_score", "neighbor_score", "delta", "lower_95", "upper_95",
             "loss_e_per_s", "aperture_loss_e_per_s")
    np.testing.assert_allclose([row[k] for k in names], [float(reference[k]) for k in names],
                               rtol=1e-12, atol=1e-12)


def paired(outcome, reference):
    winner, nominal = outcome["winner"], reference["winner"]
    return dict(nominal_winner=nominal, nominal_supported=reference["supported"],
                changed_winner=winner != nominal,
                swapped_star=winner != nominal and "tie" not in (winner, nominal),
                changed_support=outcome["supported"] != reference["supported"])


def summaries(rows):
    results = []
    for name, *_ in SCENARIOS:
        for condition in DOSES:
            for source in inj.NAMES:
                group = [r for r in rows if r["phase_index"] != 0 and r["scenario"] == name
                         and r["condition"] == condition and r["injected_source"] == source]
                other = next(k for k in inj.NAMES if k != source)
                results.append(dict(scenario=name, condition=condition, injected_source=source,
                                    trials=len(group), cutout_loss=group[0]["loss_e_per_s"],
                                    aperture_loss=group[0]["aperture_loss_e_per_s"],
                                    correct_picks=sum(r["winner"] == source for r in group),
                                    wrong_picks=sum(r["winner"] == other for r in group),
                                    ties=sum(r["winner"] == "tie" for r in group),
                                    correct_supported=sum(r["supported"] == source for r in group),
                                    wrong_supported=sum(r["supported"] == other for r in group),
                                    changed_winners=sum(r["changed_winner"] for r in group),
                                    swapped_stars=sum(r["swapped_star"] for r in group),
                                    changed_support=sum(r["changed_support"] for r in group)))
    return results


def main():
    prior, prior_pixels, samples, nominal, aperture, use = inj.load_data()
    profiles = perturb(prior, nominal)
    with (inj.OUT / "trials.csv").open() as stream:
        reference = {key(r): r for r in csv.DictReader(stream)}
    unmodified = [inj.images(events, 0.) for events in samples]
    base = np.array([np.nanmedian(events, axis=0) for events in unmodified])
    np.testing.assert_array_equal(base[0], np.array(prior_pixels["frozen_clock"]["image"], dtype=float))
    aperture_loss = inj.DEPTH_PPM * inj.CONTINUUM / 1e6
    rows, controls = [], []
    for index, events in enumerate(samples):
        comparison = base[np.arange(len(base)) != index][:, use]
        sigma = comparison.std(axis=0, ddof=1)
        if np.median(sigma) <= 0:
            raise ValueError("Off-phase variance is degenerate")
        weights = np.maximum(sigma, np.median(sigma) / 2)**-2
        count = len(events)
        bootstrap = np.random.default_rng(904).integers(count, size=(500, count))
        fit_kwargs = dict(other=comparison, templates=nominal[:, use], weights=weights,
                          bootstrap_indices=bootstrap)
        info = dict(phase_index=index, phase_fraction=index / 64, covered_events=count,
                    injected_cadences=sum(len(core) for core, _ in events))
        ctrl = dict(info, condition="uninjected", injected_source="none", loss_e_per_s=0.,
                    aperture_loss_e_per_s=0., **inj.classify(unmodified[index][:, use], **fit_kwargs))
        check_nominal(ctrl, reference[key(ctrl)])
        controls.append(ctrl)
        for scenario, response in profiles.items():
            throughput = response[:, aperture].sum(axis=1)
            for condition in DOSES:
                for j, source in enumerate(inj.NAMES):
                    depth = inj.DEPTH if condition == "measured_prf" else aperture_loss / throughput[j]
                    loss = depth * response[j]
                    injected = inj.images(events, loss)
                    np.testing.assert_allclose(injected, unmodified[index] + loss, atol=1e-10, rtol=0)
                    outcome = inj.classify(injected[:, use], **fit_kwargs)
                    row = dict(info, scenario=scenario, condition=condition, injected_source=source,
                               loss_e_per_s=float(depth), aperture_loss_e_per_s=float(depth * throughput[j]),
                               **outcome)
                    original = reference[key(row)]
                    if scenario == "nominal":
                        check_nominal(row, original)
                    rows.append(dict(row, **paired(row, original)))
    results = summaries(rows)
    write_table(OUT / "trials.csv", rows)
    write_table(OUT / "recovery.csv", results)
    inputs = (BASE / "PROTOCOL.md", inj.OUT / "trials.csv", inj.OUT / "summary.json",
              inj.prf.OUT / "results.json", inj.prf.CALIBRATIONS, inj.origin.RECEIPT)
    write_json(OUT / "summary.json", dict(
        sha256={str(p): digest(p) for p in inputs},
        scenarios=[dict(name=name, along_pixels=x, across_pixels=y, width_factor=w)
                   for name, x, y, w in SCENARIOS],
        fit_pixels=int(use.sum()), verified_nominal=len(controls) + sum(r["scenario"] == "nominal" for r in rows),
        explicit_injection_checks=len(rows),
        controls_off_phase_supported=sum(r["supported"] != "none" for r in controls[1:]),
        recovery=results, frozen_phase_overlays=[r for r in rows if r["phase_index"] == 0]))


if __name__ == "__main__":
    main()
