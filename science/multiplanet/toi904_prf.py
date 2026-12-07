"""Fit calibrated fixed-position PRFs to the frozen TOI-904 sector 27 images."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates

from science.data_access.tess import fetch
from science.multiplanet import toi904_origin as origin
from science.multiplanet.search import companion_windows
from science.multiplanet.toi2096_prf_sources import ROOT
from science.multiplanet.two_sector import read
from science.storage import digest, get_public, write_bytes, write_json

BASE = Path("experiments/phase6/toi904-sector27-prf")
OUT = Path("reports/phase6/toi904-sector27-prf")
CACHE = Path("data/phase6-toi904-sector27-prf")
CALIBRATIONS = BASE / "calibrations.json"
SOURCES = {"target": "4620844400530949376", "neighbor": "4620844400530954624"}
ROWS = (1, 513, 1025, 1536, 2048)
COLUMNS = (45, 557, 1069, 1580, 2092)


def detector(*, pixel_cache=origin.CACHE, pixel_receipt=origin.RECEIPT):
    receipt = read(pixel_receipt)
    pixel_file = pixel_cache / receipt["product"]
    if digest(pixel_file) != receipt["sha256"]:
        raise ValueError("Frozen target pixel checksum changed")
    with fits.open(pixel_file) as hdus:
        rows, cols = hdus["APERTURE"].shape
        h = hdus[1].header
        x = h["1CRV5P"] + 1 - h["1CRP5P"] + (cols - 1) / 2
        y = h["2CRV5P"] + 1 - h["2CRP5P"] + (rows - 1) / 2
        return dict(camera=hdus[0].header["CAMERA"], ccd=hdus[0].header["CCD"],
                    xy=[x, y], shape=[rows, cols])


def brackets(info):
    x, y = info["xy"]
    cols = (max(c for c in COLUMNS if c <= x), min(c for c in COLUMNS if c > x))
    rows = (max(r for r in ROWS if r <= y), min(r for r in ROWS if r > y))
    return cols, rows


def download(*, cache=CACHE, calibrations=CALIBRATIONS, pixel_cache=origin.CACHE, pixel_receipt=origin.RECEIPT):
    info = detector(pixel_cache=pixel_cache, pixel_receipt=pixel_receipt)
    cam, ccd = info["camera"], info["ccd"]
    cols, rows = brackets(info)

    def acquire(node):
        row, col = node
        name = f"tess2019107181902-prf-{cam}-{ccd}-row{row:04d}-col{col:04d}.fits"
        url = f"{ROOT}/cam{cam}_ccd{ccd}/{name}"
        path = cache / name
        if not path.exists():
            body, _ = get_public(url, limit=1024**2)
            if not body.startswith(b"SIMPLE"):
                raise ValueError("Expected FITS calibration")
            write_bytes(path, body)
        return dict(row=row, col=col, url=url, file=name, sha256=digest(path))

    with ThreadPoolExecutor(max_workers=4) as pool:
        nodes = list(pool.map(acquire, product(rows, cols)))
    record = dict(detector=info, calibrations=nodes)
    if calibrations.exists() and record != read(calibrations):
        raise ValueError("Frozen calibration changed")
    write_json(calibrations, record)


def templates(sources, *, cache=CACHE, calibrations=CALIBRATIONS, pixel_cache=origin.CACHE,
              pixel_receipt=origin.RECEIPT, source_ids=SOURCES):
    record = read(calibrations)
    info = detector(pixel_cache=pixel_cache, pixel_receipt=pixel_receipt)
    if info != record["detector"]:
        raise ValueError("Calibration detector differs")
    cols, rows = brackets(info)
    if {(r["row"], r["col"]) for r in record["calibrations"]} != set(product(rows, cols)):
        raise ValueError("Calibration samples do not enclose the cutout")
    x, y = info["xy"]
    blend = np.zeros((117, 117))
    fractions = []
    for row in record["calibrations"]:
        path = cache / row["file"]
        if digest(path) != row["sha256"]:
            raise ValueError("Calibration checksum changed")
        data, header = fits.getdata(path, header=True)
        if tuple(header[k] for k in ("CAM", "CCD", "CCD_RREF", "CCD_CREF", "NSAMP")) != (
            info["camera"], info["ccd"], row["row"], row["col"], 9
        ) or data.shape != blend.shape or not np.isfinite(data).all():
            raise ValueError("Unexpected MAST PRF calibration")
        fx = 1 - abs(x - row["col"]) / (cols[1] - cols[0])
        fy = 1 - abs(y - row["row"]) / (rows[1] - rows[0])
        fractions.append(dict(file=row["file"], weight=fx * fy))
        blend += fx * fy * data
    yy, xx = np.indices(info["shape"])
    positions = {label: next(src["xy"] for src in sources if src["source_id"] == source_id)
                 for label, source_id in source_ids.items()}
    responses = []
    for sx, sy in positions.values():
        sampled = map_coordinates(blend, [58 + 9 * (yy - sy), 58 + 9 * (xx - sx)],
                                  order=1, mode="constant", cval=0.)
        if sampled.sum() <= 0:
            raise ValueError("PRF normalization is undefined")
        responses.append(sampled / sampled.sum())
    return np.array(responses), positions, fractions


def tail(values):
    rank = origin.phase_rank(values)
    rank["statistic"] = rank.pop("statistic_ppm")
    return rank


def fit(t, flux, clock, aperture, region, responses, prior, minimum, *, offsets=origin.OFFSETS,
        leave_one_event_out=False):
    model = dict(coefficients=[clock["epoch_btjd"], clock["period_days"], 0., 0.], frequency=0.)
    width = clock["duration_hours"] / 24
    stacks, phases, on_events, counts = [], [], None, []
    for index, phase in enumerate(offsets):
        events = origin.event_images(t, flux, model, width, phase)
        if len(events):
            events = events[np.isfinite(events[:, aperture]).all(axis=1)]
        counts.append(len(events))
        if len(events) < minimum:
            continue
        image = np.nanmedian(events, axis=0)
        if index == 0:
            on_events = events
            if not np.array_equal(image, np.array(prior["image"], dtype=float), equal_nan=True):
                raise ValueError("Difference image did not reproduce frozen image")
        stacks.append(image)
        phases.append(index)
    if on_events is None or len(stacks) < 40:
        return dict(status="insufficient data", count_by_phase=counts, valid_phases=len(stacks))
    stack = np.array(stacks)
    use = region & np.isfinite(stack).all(axis=0)
    if use.sum() < 3:
        return dict(status="insufficient finite pixels", count_by_phase=counts)
    stack = stack[:, use]
    sigma = stack[1:].std(axis=0, ddof=1)
    if np.median(sigma) <= 0:
        raise ValueError("Off-phase variance is degenerate")
    weights = np.maximum(sigma, np.median(sigma) / 2)**-2
    profiles = responses[:, use]
    centered = profiles - np.average(profiles, weights=weights, axis=1)[:, None]
    norm = np.sum(centered**2 * weights, axis=1)
    if np.any(norm <= 0):
        raise ValueError("Unidentifiable pixel template")
    correlation = np.sum(centered[0] * centered[1] * weights) / np.sqrt(np.prod(norm))

    def evaluate(images):
        projection = (images * weights) @ centered.T
        amplitudes = np.maximum(projection, 0.) / norm
        scores = amplitudes**2 * norm
        backgrounds = np.average(images, weights=weights, axis=1)[:, None] - amplitudes * np.average(
            profiles, weights=weights, axis=1
        )
        return amplitudes, scores, backgrounds

    amps, scores, backgrounds = evaluate(stack)
    differences = scores[:, 0] - scores[:, 1]
    records = dict.fromkeys(range(len(offsets)))
    for j, i in enumerate(phases):
        fits_by_source = {name: dict(amplitude_e_per_s=float(amps[j, k]), improvement=float(scores[j, k]),
                                     background_e_per_s=float(backgrounds[j, k]))
                          for k, name in enumerate(SOURCES)}
        records[i] = dict(fits=fits_by_source, delta_target_minus_neighbor=float(differences[j]),
                          best_score=float(scores[j].max()))
    best_rank = tail([None if r is None else r["best_score"] for r in records.values()])
    delta_rank = tail([None if r is None else abs(r["delta_target_minus_neighbor"]) for r in records.values()])
    fixed = {name: tail([None if r is None else r["fits"][name]["improvement"] for r in records.values()])
             for name in SOURCES}
    rng = np.random.default_rng(904)
    images = on_events[:, use]
    indices = rng.integers(len(images), size=(500, len(images)))
    _, boot_score, _ = evaluate(np.nanmedian(images[indices], axis=1))
    boot_delta = boot_score[:, 0] - boot_score[:, 1]
    lower, upper = np.percentile(boot_delta, [2.5, 97.5])
    selection = None
    if best_rank["tail_fraction"] <= .05 and delta_rank["tail_fraction"] <= .05 and lower * upper > 0:
        selection = "target" if lower > 0 else "neighbor"
    result = dict(status="inconclusive" if selection is None else "spatially consistent under tested models",
                preferred_source=selection, events=len(images), pixels=int(use.sum()),
                pixel_mask=use.tolist(), template_correlation=float(correlation),
                on=records[0], phase_controls=[dict(index=i, phase=phase, events=counts[i], outcome=records[i])
                                               for i, phase in enumerate(offsets)],
                best_score_rank=best_rank, absolute_delta_rank=delta_rank, fixed_source_ranks=fixed,
                bootstrap_delta_95=[float(lower), float(upper)],
                bootstrap_target_fraction=float(np.mean(boot_delta > 0)),
                bootstrap_tie_fraction=float(np.mean(boot_delta == 0)))
    if leave_one_event_out:
        omitted = np.array([np.median(np.delete(images, i, axis=0), axis=0) for i in range(len(images))])
        _, omission_scores, _ = evaluate(omitted)
        result["leave_one_event_out_delta"] = (omission_scores[:, 0] - omission_scores[:, 1]).tolist()
    return result


def run():
    target, spec = origin.inputs()
    original = read(origin.OUT / "pixels.json")
    photometry = read(origin.OUT / "photometry.json")
    if original["photometry_sha256"] != digest(origin.OUT / "photometry.json"):
        raise ValueError("Frozen photometry checksum changed")
    obs, receipt = fetch(spec, origin.PHOTOMETRY_CACHE, offline=True)
    if receipt["sha256"] != photometry["sha256"]:
        raise ValueError("Light curve checksum changed")
    available = []
    for name in ("SAP", "PDCSAP"):
        config = {**origin.CONF, "preprocessing": {**origin.CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        available.append(origin.preprocess(obs, config, "reflect")[0].time)
    common = np.intersect1d(*available)
    t, flux, aperture, _, sources, target_id = origin.cube(spec, obs, common)
    if sources != original["sources"] or target_id != SOURCES["target"] or aperture.tolist() != original["aperture"]:
        raise ValueError("Frozen source positions or aperture changed")
    region = np.array(original["region"], dtype=bool)
    response, positions, fractions = templates(sources)
    keep, _, _ = companion_windows(t, target)
    b, c = target["companions"]
    c_only, _, _ = companion_windows(t, dict(target, companions=[c]))
    known_clock = dict(epoch_btjd=b["epoch"], period_days=b["period"], duration_hours=b["hours"])
    residual = fit(t[keep], flux[keep], target["peak"], aperture, region, response, original["frozen_clock"], 3)
    known = fit(t[c_only], flux[c_only], known_clock, aperture, region, response, original["known_b"], 2)
    write_json(OUT / "results.json", dict(protocol_sha256=digest(BASE / "PROTOCOL.md"),
               prior_pixel_sha256=digest(origin.OUT / "pixels.json"), calibrations_sha256=digest(CALIBRATIONS),
               positions=positions, source_ids=SOURCES, interpolation=fractions, templates=response.tolist(),
               frozen_clock=residual, known_b=known))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "fit"))
    {"download": download, "fit": run}[parser.parse_args().stage]()
