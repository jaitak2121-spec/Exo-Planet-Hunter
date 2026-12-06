"""Evaluate TOI-904 sector 93 photometry and pixel origin at the sealed refined clock."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from science.multiplanet import toi904_origin as origin
from science.multiplanet import toi904_prf as prf
from science.multiplanet import toi904_refined_stack as refined
from science.multiplanet import toi904_stack as stack
from science.storage import digest, write_json

BASE = Path("experiments/phase6/toi904-sector93-origin")
OUT = Path("reports/phase6/toi904-sector93-origin")
CACHE = Path("data/phase6-toi904-sector93-origin")
RECEIPT = OUT / "pixel-receipt.json"
CALIBRATIONS = BASE / "calibrations.json"
PRF_INPUTS = dict(cache=CACHE, calibrations=CALIBRATIONS, pixel_cache=CACHE, pixel_receipt=RECEIPT)


def inputs():
    archived = origin.read(refined.OUT / "results.json")
    if archived["sha256"][str(refined.TRAINING)] != digest(refined.TRAINING):
        raise ValueError("Refined training record differs")
    trained = origin.read(refined.TRAINING)["selected"]
    clock = {key: trained[key] for key in refined.CLOCK_FIELDS}
    if clock != archived["clocks"]["refined"]:
        raise ValueError("Refined clock differs")
    spec = next(row for row in origin.read(stack.MANIFEST)["products"] if row["sector"] == 93)
    prior = next(row for row in archived["refined_sector_results"] if row["sector"] == 93)
    return spec, dict(stack.target(), peak=clock), prior


def photometry(spec, target, prior):
    obs, receipt = origin.fetch(spec, stack.CACHE, offline=True)
    archived = origin.read(stack.RECEIPTS)
    if receipt != next(row for row in archived["records"] if row["product"] == spec["product"]):
        raise ValueError("Sector 93 light-curve receipt changed")
    curves = {}
    for name in ("SAP", "PDCSAP"):
        config = {**origin.CONF, "preprocessing": {**origin.CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        curves[name], _ = origin.preprocess(obs, config, "reflect")
    common = np.intersect1d(*(curve.time for curve in curves.values()))
    keep, _, flags = origin.companion_windows(common, target)
    native = curves["PDCSAP"]
    native_keep, _, _ = origin.companion_windows(native.time, target)
    native_masked = origin.subset(native, native_keep)
    if (receipt["sha256"] != prior["sha256"] or
        [origin.score(native_masked, target["peak"], p) for p in origin.OFFSETS] != prior["samples"]):
        raise ValueError("Frozen sector 93 refined-clock results changed")
    stats = {}
    for name, curve in curves.items():
        stats[name] = {}
        for method, series in (("masked", common[keep]), ("unmasked", common)):
            cut = origin.subset(curve, np.isin(curve.time, series))
            results = [origin.score(cut, target["peak"], p) for p in origin.OFFSETS]
            depth = results[0]["depths_ppm"]
            leave = [float(np.median(depth[:i] + depth[i + 1:])) for i in range(len(depth))] if len(depth) > 2 else []
            stats[name][method] = dict(rank=origin.phase_rank([origin.valid_depth(row) for row in results]),
                                       phase_results=results, leave_one_out_ppm=leave)
    write_json(OUT / "photometry.json", dict(clock=target["peak"], sha256=receipt["sha256"],
               refined_stack_sha256=digest(refined.OUT / "results.json"),
               protocol_sha256=digest(BASE / "PROTOCOL.md"), common_cadences=len(common),
               native={key: len(curve.time) for key, curve in curves.items()},
               masked_cadences=int((~keep).sum()), mask_flags=flags, stats=stats))
    return obs, common


def pixels(spec, target, obs, common):
    t, flux, aperture, target_xy, sources, target_id = origin.cube(
        spec, obs, common, cache=CACHE, receipt_file=RECEIPT)
    if target_id != prf.SOURCES["target"]:
        raise ValueError("Gaia target identification differs")
    region = origin.maximum_filter(aperture, size=3, mode="constant")
    keep, _, flags = origin.companion_windows(t, target)
    b, c = target["companions"]
    known_clock = dict(epoch_btjd=b["epoch"], period_days=b["period"], duration_hours=b["hours"])
    c_only, _, _ = origin.companion_windows(t, dict(target, companions=[c]))
    groups = (("refined", target["peak"], keep, 3), ("known_b", known_clock, c_only, 2))
    results = {}
    # The difference images remain usable if the PRF files are unavailable.
    ids = {row["source_id"] for row in sources}
    calibration_ready = CALIBRATIONS.exists() and set(prf.SOURCES.values()) <= ids
    if calibration_ready:
        responses, positions, weights = prf.templates(sources, **PRF_INPUTS)
    else:
        responses, positions, weights = None, {}, []
    for name, clock, mask, minimum in groups:
        diff = origin.difference(t[mask], flux[mask], clock, aperture, region, sources, minimum)
        fit = prf.fit(t[mask], flux[mask], clock, aperture, region, responses, diff, minimum) if calibration_ready else None
        results[name] = dict(difference=diff, prf_fit=fit)
    indices = np.searchsorted(common, t - 1e-6)
    if np.any(indices >= len(common)) or not np.allclose(common[indices], t, atol=1e-6, rtol=0):
        raise ValueError("Pixel time does not match the common photometry")
    summed = flux[:, aperture].sum(axis=1)
    sap = obs.photometry["SAP_FLUX"][np.isin(obs.time, common)][indices]
    diff_rms = float(np.sqrt(np.mean(((summed - sap) / np.median(sap))**2)) * 1e6)
    raw = SimpleNamespace(time=t[keep], flux=summed[keep] / np.median(summed[keep]))
    raw_result = [origin.score(raw, target["peak"], offset) for offset in origin.OFFSETS]
    write_json(OUT / "pixels.json", dict(
        pixel_receipt_sha256=digest(RECEIPT), photometry_sha256=digest(OUT / "photometry.json"),
        calibration_sha256=digest(CALIBRATIONS) if calibration_ready else None,
        matched_cadences=len(t), masked_cadences=int((~keep).sum()), mask_flags=flags,
        target_xy=target_xy, target_gaia=target_id, compared_positions=positions, interpolation=weights,
        aperture=aperture.tolist(), region=region.tolist(), sources=sources,
        raw_aperture=dict(sap_rms_ppm=diff_rms, on=raw_result[0],
                          rank=origin.phase_rank([origin.valid_depth(row) for row in raw_result])),
        results=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "photometry", "pixels"))
    spec, target, prior = inputs()
    stage = parser.parse_args().stage
    if stage == "download":
        origin.acquisition(spec, cache=CACHE, receipt_file=RECEIPT)
        prf.download(**PRF_INPUTS)
    else:
        obs, common = photometry(spec, target, prior)
        if stage == "pixels":
            pixels(spec, target, obs, common)
