"""Recover injected sources in the real TOI-904 sector 27 pixel time series."""
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.data_access.tess import fetch
from science.multiplanet import toi904_origin as origin
from science.multiplanet import toi904_prf as prf
from science.multiplanet.search import companion_windows
from science.multiplanet.toi2096_pixels import event_windows
from science.multiplanet.two_sector import read
from science.storage import digest, write_json

BASE = Path("experiments/phase6/toi904-sector27-prf-injection")
OUT = Path("reports/phase6/toi904-sector27-prf-injection")
DEPTH = 1.1366121255141286
DEPTH_PPM = 440.94784860870817
CONTINUUM = 6344.650188446045
KNOWN_DEPTH = 7.236831901097609
NAMES = tuple(prf.SOURCES)


def sample_windows(t, flux, clock, aperture, *, offsets=origin.OFFSETS, minimum=3):
    """Keep the exact calibrated pixel samples for each usable event's three windows."""
    p, e, width = (clock[k] for k in ("period_days", "epoch_btjd", "duration_hours"))
    model = dict(coefficients=[e, p, 0., 0.], frequency=0.)
    samples = []
    for phase in offsets:
        events = []
        windows = list(event_windows(t, model, width / 24, phase))
        transit = np.zeros(len(t), dtype=bool)
        for core, _, _ in windows:
            transit[core] = True
        for core, left, right in windows:
            if min(len(core), len(left), len(right)) < 5:
                continue
            if transit[left].any() or transit[right].any():
                raise ValueError("An injected transit overlaps an event sideband")
            exposures = tuple(flux[k] for k in (core, left, right))
            core_med, before, after = [np.nanmedian(a, axis=0) for a in exposures]
            if all(np.isfinite(a[aperture]).all() for a in (core_med, before, after)):
                events.append((exposures[0], (before + after) / 2))
        if len(events) < minimum:
            raise ValueError(f"Insufficient windows at frozen control offset {phase}")
        samples.append(events)
    return samples


def images(samples, loss):
    return np.array([baseline - np.nanmedian(core - loss, axis=0) for core, baseline in samples])


def projection(stacks, templates, weights):
    centered = templates - np.average(templates, weights=weights, axis=1)[:, None]
    norms = np.sum(centered**2 * weights, axis=1)
    if np.any(norms <= 0):
        raise ValueError("Unidentifiable source template")
    fit = np.maximum((stacks * weights) @ centered.T, 0)
    return fit**2 / norms


def classify(events, other, templates, weights, bootstrap_indices):
    median = np.nanmedian(events, axis=0, keepdims=True)
    boot = np.nanmedian(events[bootstrap_indices], axis=1)
    trial = projection(np.concatenate((median, boot)), templates, weights)
    controls = projection(other, templates, weights)
    on, off = trial[0], trial[1:]
    delta = float(on[0] - on[1])
    delta_boot = off[:, 0] - off[:, 1]
    lo, hi = map(float, np.percentile(delta_boot, [2.5, 97.5]))
    rank_best = int(1 + np.count_nonzero(controls.max(axis=1) >= max(on)))
    rank_delta = int(1 + np.count_nonzero(abs(controls[:, 0] - controls[:, 1]) >= abs(delta)))
    phase_count = len(controls) + 1
    winner = "target" if delta > 0 else "neighbor" if delta < 0 else "tie"
    supported = "none"
    if rank_best / phase_count <= .05 and rank_delta / phase_count <= .05 and lo * hi > 0:
        supported = "target" if lo > 0 else "neighbor"
    return dict(target_score=float(on[0]), neighbor_score=float(on[1]), delta=delta,
                best_rank=rank_best, abs_delta_rank=rank_delta, lower_95=lo, upper_95=hi,
                winner=winner, supported=supported)


def load_data():
    target, spec = origin.inputs()
    prior_pixels = read(origin.OUT / "pixels.json")
    prior = read(prf.OUT / "results.json")
    aperture_product = read(origin.OUT / "photometry.json")
    if prior["prior_pixel_sha256"] != digest(origin.OUT / "pixels.json") or prior[
        "calibrations_sha256"
    ] != digest(prf.CALIBRATIONS):
        raise ValueError("Frozen pixel or PRF receipts changed")
    if (prior["frozen_clock"]["on"]["fits"]["target"]["amplitude_e_per_s"],
        aperture_product["measurements"]["PDCSAP"]["masked"]["rank"]["statistic_ppm"],
        prior_pixels["raw_aperture_diagnostic"]["median_flux_e_per_s"],
        prior["known_b"]["on"]["fits"]["target"]["amplitude_e_per_s"]) != (
            DEPTH, DEPTH_PPM, CONTINUUM, KNOWN_DEPTH
    ):
        raise ValueError("Measured amplitudes changed")
    obs, receipt = fetch(spec, origin.PHOTOMETRY_CACHE, offline=True)
    if receipt["sha256"] != aperture_product["sha256"]:
        raise ValueError("Frozen light curve changed")
    common = np.intersect1d(*[
        origin.preprocess(obs, {**origin.CONF, "preprocessing": {
            **origin.CONF["preprocessing"], "flux": f"{name}_FLUX"
        }}, "reflect")[0].time for name in ("SAP", "PDCSAP")
    ])
    t, flux, aperture, _, sources, target_id = origin.cube(spec, obs, common)
    if sources != prior_pixels["sources"] or target_id != prf.SOURCES["target"]:
        raise ValueError("Frozen source positions changed")
    responses = np.array(prior["templates"])
    use = np.array(prior["frozen_clock"]["pixel_mask"], dtype=bool)
    mask, _, _ = companion_windows(t, target)
    samples = sample_windows(t[mask], flux[mask], target["peak"], aperture)
    return prior, prior_pixels, samples, responses, aperture, use


def aggregate(trials, condition, source):
    rows = [row for row in trials if row["phase_index"] != 0
            and row["condition"] == condition and row["injected_source"] == source]
    return dict(condition=condition, injected_source=source, trials=len(rows),
                loss_e_per_s=rows[0]["loss_e_per_s"],
                aperture_loss_e_per_s=rows[0]["aperture_loss_e_per_s"],
                target_picks=sum(r["winner"] == "target" for r in rows),
                neighbor_picks=sum(r["winner"] == "neighbor" for r in rows),
                ties=sum(r["winner"] == "tie" for r in rows),
                target_supported=sum(r["supported"] == "target" for r in rows),
                neighbor_supported=sum(r["supported"] == "neighbor" for r in rows),
                unsupported=sum(r["supported"] == "none" for r in rows),
                score_bootstrap_disagreement=sum(r["supported"] not in {"none", r["winner"]} for r in rows))


def main():
    prior, prior_pixels, samples, responses, aperture, use = load_data()
    no_injection = [images(events, 0.) for events in samples]
    base = np.array([np.nanmedian(events, axis=0) for events in no_injection])
    if not np.array_equal(base[0], np.array(prior_pixels["frozen_clock"]["image"], dtype=float), equal_nan=True):
        raise ValueError("Uninjected image differs from archived data")
    throughput = responses[:, aperture].sum(axis=1)
    aperture_loss = DEPTH_PPM * CONTINUUM / 1e6
    doses = dict(measured_prf=np.full(2, DEPTH), measured_aperture=aperture_loss / throughput,
                 known_b_scale=np.full(2, KNOWN_DEPTH))
    rows = []
    for index, event_samples in enumerate(samples):
        comparison = base[np.arange(len(base)) != index][:, use]
        sigma = comparison.std(axis=0, ddof=1)
        if np.median(sigma) <= 0:
            raise ValueError("Off-phase variance is degenerate")
        weights = np.maximum(sigma, np.median(sigma) / 2)**-2
        count = len(event_samples)
        bootstrap = np.random.default_rng(904).integers(count, size=(500, count))
        kwargs = dict(other=comparison, templates=responses[:, use], weights=weights,
                      bootstrap_indices=bootstrap)
        original = classify(no_injection[index][:, use], **kwargs)
        if index == 0:
            baseline = prior["frozen_clock"]
            np.testing.assert_allclose([original[f"{name}_score"] for name in NAMES],
                                       [baseline["on"]["fits"][name]["improvement"] for name in NAMES],
                                       rtol=1e-13, atol=1e-13)
            assert original["best_rank"] == baseline["best_score_rank"]["rank"]
            assert original["abs_delta_rank"] == baseline["absolute_delta_rank"]["rank"]
            np.testing.assert_allclose([original["lower_95"], original["upper_95"]],
                                       baseline["bootstrap_delta_95"], rtol=1e-13, atol=1e-13)
        info = dict(phase_index=index, phase_fraction=index / 64, covered_events=count,
                    injected_cadences=sum(len(core) for core, _ in event_samples))
        rows.append(dict(info, condition="uninjected", injected_source="none", loss_e_per_s=0.0,
                         aperture_loss_e_per_s=0.0, **original))
        for condition, depths in doses.items():
            for j, (name, depth) in enumerate(zip(NAMES, depths, strict=True)):
                loss = depth * responses[j]
                injected = images(event_samples, loss)
                np.testing.assert_allclose(injected, no_injection[index] + loss, atol=1e-10, rtol=0)
                outcome = classify(injected[:, use], **kwargs)
                rows.append(dict(info, condition=condition, injected_source=name, loss_e_per_s=float(depth),
                                 aperture_loss_e_per_s=float(depth * throughput[j]), **outcome))
    summary = [aggregate(rows, "uninjected", "none")]
    summary.extend(aggregate(rows, condition, source) for condition in doses for source in NAMES)
    paths = (BASE / "PROTOCOL.md", prf.OUT / "results.json", origin.OUT / "pixels.json", origin.RECEIPT)
    write_table(OUT / "trials.csv", rows)
    write_json(OUT / "summary.json", dict(
        sha256={str(p): digest(p) for p in paths}, fit_pixels=int(use.sum()),
        retained_aperture_fractions=dict(zip(NAMES, map(float, throughput), strict=True)),
        comparison_offsets=64, bootstrap_events=500, explicit_injection_checks=len(samples) * len(doses) * len(NAMES),
        other_phases=summary, frozen_phase_overlays=[row for row in rows if row["phase_index"] == 0]))


if __name__ == "__main__":
    main()
