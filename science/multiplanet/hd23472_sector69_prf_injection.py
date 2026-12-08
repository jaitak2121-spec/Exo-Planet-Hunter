"""Inject the measured aperture depth into the real sector 69 pixel samples."""
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess, write_table
from science.multiplanet import hd23472_sector69_origin as origin
from science.multiplanet import hd23472_sector69_prf as prf
from science.multiplanet.search import companion_windows
from science.multiplanet.toi904_origin import cube
from science.multiplanet.toi904_prf import templates as calibrated_templates
from science.multiplanet.toi904_prf_injection import classify, images, sample_windows
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/hd23472-sector69-prf-injection")
OUT = Path("reports/phase6/hd23472-sector69-prf-injection")
PIXELS = origin.OUT / "pixels.json"
PHOTOMETRY = origin.OUT / "photometry.json"
FIT = prf.OUT / "results.json"
DEPTH_PPM = 72.7326503403014
NAMES = tuple(prf.SOURCES)


def inputs():
    host, spec, obs, receipt, clock, _ = origin.inputs()
    pixels, photometry, fit = read(PIXELS), read(PHOTOMETRY), read(FIT)
    if (fit["prior_pixel_sha256"] != digest(PIXELS) or
            fit["calibration_sha256"] != digest(prf.CALIBRATIONS) or
            pixels["photometry_sha256"] != digest(PHOTOMETRY) or
            pixels["receipt_sha256"] != digest(origin.RECEIPT) or
            photometry["light_curve_sha256"] != receipt["sha256"] or fit["clock"] != clock or
            fit["source_ids"] != prf.SOURCES):
        raise ValueError("Frozen photometry, pixels or PRF provenance changed")
    times = []
    for name in ("SAP", "PDCSAP"):
        conf = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": name + "_FLUX"}}
        times.append(preprocess(obs, conf, "reflect")[0].time)
    common = np.intersect1d(*times)
    t, flux, aperture, _, sources, target_id = cube(
        spec, obs, common, cache=origin.CACHE, receipt_file=origin.RECEIPT, gaia_file=origin.FIELD)
    keep, _, _ = companion_windows(t, host)
    if (len(t) != pixels["matched_cadences"] or int((~keep).sum()) != pixels["removed_by_mask"] or
            sources != pixels["sources"] or target_id != prf.SOURCES["target"] or
            aperture.tolist() != pixels["aperture"]):
        raise ValueError("Frozen cadence selection, sources or aperture changed")
    response = np.array(fit["templates"])
    templates, positions, weights = calibrated_templates(sources, source_ids=prf.SOURCES, **prf.CAL_INPUTS)
    if not np.array_equal(response, templates) or positions != fit["positions"] or weights != fit["interpolation"]:
        raise ValueError("Calibrated templates did not reproduce")
    depth = pixels["raw_aperture"]["measurements"]["controls"][0]["median_ppm"]
    if depth != DEPTH_PPM:
        raise ValueError("Frozen measured aperture depth changed")
    continuum = float(np.median(flux[keep][:, aperture].sum(axis=1)))
    samples = sample_windows(t[keep], flux[keep], clock, aperture, offsets=origin.OFFSETS, minimum=0)
    residual = fit["residual"]
    if [len(sample) for sample in samples] != [phase["events"] for phase in residual["phase_controls"]]:
        raise ValueError("Frozen event coverage changed")
    return samples, response, aperture, continuum, pixels["difference"], residual


def aggregate(rows, source):
    trials = [row for row in rows if row["phase_index"] and row["injected_source"] == source]
    return dict(injected_source=source, trials=len(trials),
                nominal={label: sum(row["winner"] == label for row in trials) for label in (*NAMES, "tie")},
                supported={label: sum(row["supported"] == label for row in trials) for label in (*NAMES, "none")},
                direction_disagreements=sum(row["supported"] not in ("none", row["winner"]) for row in trials))


def run():
    samples, responses, aperture, continuum, difference, prior = inputs()
    phases = [i for i, sample in enumerate(samples) if len(sample) >= 3]
    if 0 not in phases or len(phases) != prior["best_score_rank"]["valid_offsets"] or len(phases) < 40:
        raise ValueError("Unexpected usable phase coverage")
    originals = {i: images(samples[i], 0.) for i in phases}
    stacks = np.array([np.nanmedian(originals[i], axis=0) for i in phases])
    if not np.array_equal(stacks[0], np.array(difference["image"], dtype=float), equal_nan=True):
        raise ValueError("Uninjected image differs from the frozen image")
    use = np.array(prior["pixel_mask"], dtype=bool)
    throughput = responses[:, aperture].sum(axis=1)
    aperture_loss = DEPTH_PPM * continuum / 1e6
    doses = aperture_loss / throughput
    rows = []
    for j, i in enumerate(phases):
        count = len(samples[i])
        other = stacks[np.arange(len(phases)) != j][:, use]
        sigma = other.std(axis=0, ddof=1)
        if np.median(sigma) <= 0:
            raise ValueError("Off-phase variance is degenerate")
        weights = np.maximum(sigma, np.median(sigma) / 2)**-2
        bootstrap = np.random.default_rng(904).integers(count, size=(500, count))
        args = dict(other=other, templates=responses[:, use], weights=weights, bootstrap_indices=bootstrap)
        original = classify(originals[i][:, use], **args)
        if i == 0:
            np.testing.assert_allclose(
                [original[f"{source}_score"] for source in NAMES],
                [prior["on"]["fits"][name]["improvement"] for name in NAMES], rtol=1e-13, atol=1e-13)
            np.testing.assert_allclose([original["lower_95"], original["upper_95"]], prior["bootstrap_delta_95"],
                                       rtol=1e-13, atol=1e-13)
            if (original["best_rank"] != prior["best_score_rank"]["rank"] or
                    original["abs_delta_rank"] != prior["absolute_delta_rank"]["rank"] or
                    original["supported"] != (prior["preferred_source"] or "none")):
                raise ValueError("Uninjected phase-zero classification changed")
        info = dict(phase_index=i, phase_fraction=origin.OFFSETS[i], events=count,
                    core_cadences=sum(len(core) for core, _ in samples[i]))
        rows.append(dict(info, injected_source="none", cutout_loss_e_per_s=0., aperture_loss_e_per_s=0., **original))
        for name, dose, response in zip(NAMES, doses, responses, strict=True):
            loss = dose * response
            injected = images(samples[i], loss)
            np.testing.assert_allclose(injected, originals[i] + loss, atol=1e-10, rtol=0)
            result = classify(injected[:, use], **args)
            rows.append(dict(info, injected_source=name, cutout_loss_e_per_s=float(dose),
                             aperture_loss_e_per_s=float(loss[aperture].sum()), **result))
    summary = [aggregate(rows, name) for name in ("none", *NAMES)]
    paths = (BASE / "PROTOCOL.md", FIT, PIXELS, PHOTOMETRY, origin.RECEIPT, prf.CALIBRATIONS)
    write_table(OUT / "trials.csv", rows)
    write_json(OUT / "summary.json", dict(
        source_sha256={str(p): digest(p) for p in paths}, source_ids=prf.SOURCES, fit_pixels=int(use.sum()),
        aperture_depth_ppm=DEPTH_PPM, continuum_e_per_s=continuum, aperture_loss_e_per_s=aperture_loss,
        source_aperture_throughputs=dict(zip(NAMES, throughput.tolist(), strict=True)),
        source_cutout_losses_e_per_s=dict(zip(NAMES, doses.tolist(), strict=True)),
        phase_count=len(origin.OFFSETS), usable_phases=phases, bootstrap_draws=500, shifted=summary,
        frozen_phase_overlays=[row for row in rows if row["phase_index"] == 0]))
    print(summary, flush=True)


if __name__ == "__main__":
    run()
