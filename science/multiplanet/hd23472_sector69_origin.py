"""Audit the HD 23472 sector 69 dip in two light curves and target pixels."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.ndimage import maximum_filter

from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.multiplanet import hd23472_frozen_repeat as inventory
from science.multiplanet import hd23472_six_sector as fit
from science.multiplanet import toi904_origin as pixel
from science.multiplanet.archival_search import score
from science.multiplanet.archival_weak_repeat import phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, get_public, write_bytes, write_json
from science.vetting.acquire_followup import GAIA
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/hd23472-sector69-origin")
OUT = Path("reports/phase6/hd23472-sector69-origin")
CACHE = Path("data/phase6-hd23472-sector69-origin")
FIELD = BASE / "gaia.csv"
RECEIPT = OUT / "pixel-receipt.json"
OFFSETS = tuple(i / 128 for i in range(128))


def inputs():
    host, _ = inventory.inputs()
    training = read(fit.FIT)
    evaluation = fit.OUT / "evaluation.json"
    archived = read(evaluation)
    coverage = read(inventory.COVERAGE)
    clock = {key: training["selected"][key] for key in fit.KEYS}
    if (archived["training_sha256"] != digest(fit.FIT) or
            coverage["fingerprints"] != inventory.fingerprints() or
            clock != {key: archived["summary"]["six_sector"][key] for key in fit.KEYS}):
        raise ValueError("Archived fit, coverage or evaluation changed")
    row = next(row for row in coverage["sectors"] if row["spec"]["sector"] == 69)
    obs, receipt = fetch(row["spec"], inventory.CACHE, offline=True)
    if receipt["sha256"] != row["receipt"]["sha256"]:
        raise ValueError("Sector 69 light curve changed")
    prior = next(r["measurements"] for r in archived["six_sector"]["sectors"] if r["sector"] == 69)
    return host, row["spec"], obs, receipt, clock, prior


def acquire(spec, obs):
    if not FIELD.exists():
        ra, dec = obs.headers["RA_OBJ"], obs.headers["DEC_OBJ"]
        query = ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia_dr3_source "
                 f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.10)) "
                 "AND phot_g_mean_mag IS NOT NULL ORDER BY phot_g_mean_mag,source_id")
        data, url = get_public(GAIA, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                               limit=2 * 1024**2)
        write_bytes(FIELD, data)
        write_json(BASE / "gaia-query.json", dict(url=url, sha256=digest(FIELD)))
    pixel.acquisition(spec, cache=CACHE, receipt_file=RECEIPT, gaia_file=FIELD)


def measurements(curve, clock):
    rows = [score(curve, clock, shift) for shift in OFFSETS]
    values = rows[0]["depths_ppm"]
    omissions = [float(np.median(values[:i] + values[i + 1:])) for i in range(len(values))] if len(values) >= 3 else []
    return dict(rank=phase_rank([valid_depth(row) for row in rows]), controls=rows,
                leave_one_event_out_ppm=omissions)


def photometry(host, obs, receipt, clock, prior):
    curves = {}
    for name in ("SAP", "PDCSAP"):
        config = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        curves[name], _ = preprocess(obs, config, "reflect")
    native = curves["PDCSAP"]
    keep, _, _ = companion_windows(native.time, host)
    if measurements(subset(native, keep), clock)["controls"] != prior:
        raise ValueError("Archived 128-phase PDCSAP did not reproduce")
    common = np.intersect1d(curves["SAP"].time, native.time)
    keep, _, flags = companion_windows(common, host)
    matched = {name: measurements(subset(curve, np.isin(curve.time, common[keep])), clock)
               for name, curve in curves.items()}
    positive = all(row["controls"][0]["median_ppm"] is not None and row["controls"][0]["median_ppm"] > 0
                   for row in matched.values())
    supported = all(row["controls"][0]["passes"] and row["rank"]["tail_fraction"] is not None
                    and row["rank"]["tail_fraction"] <= .05 for row in matched.values())
    write_json(OUT / "photometry.json", dict(clock=clock, light_curve_sha256=receipt["sha256"],
               evaluation_sha256=digest(fit.OUT / "evaluation.json"), protocol_sha256=digest(BASE / "PROTOCOL.md"),
               common_cadences=len(common), native_cadences={name: len(curve.time) for name, curve in curves.items()},
               removed_by_mask=int((~keep).sum()), mask_flags=flags, positive_in_both=positive,
               strong_in_both=supported, matched=matched))
    return common


def pixel_diagnostics(host, spec, obs, common, clock):
    t, flux, aperture, target_xy, sources, target_id = pixel.cube(
        spec, obs, common, cache=CACHE, receipt_file=RECEIPT, gaia_file=FIELD)
    region = maximum_filter(aperture, size=3, mode="constant")
    keep, _, flags = companion_windows(t, host)
    diagnostic = pixel.difference(t[keep], flux[keep], clock, aperture, region, sources, 3, offsets=OFFSETS)
    known = {}
    for companion in host["companions"]:
        cut, _, _ = companion_windows(t, dict(host, companions=[c for c in host["companions"] if c != companion]))
        known_clock = dict(epoch_btjd=companion["epoch"], period_days=companion["period"],
                           duration_hours=companion["hours"])
        known[companion["name"]] = pixel.difference(t[cut], flux[cut], known_clock, aperture, region,
                                                   sources, 2, offsets=OFFSETS)
    positions = np.searchsorted(common, t - 1e-6)
    if np.any(positions >= len(common)) or not np.allclose(common[positions], t, atol=1e-6, rtol=0):
        raise ValueError("Raw aperture sum could not be matched to SAP")
    raw_sap = obs.photometry["SAP_FLUX"][np.isin(obs.time, common)][positions]
    summed = flux[:, aperture].sum(axis=1)
    relative = (summed - raw_sap) / np.median(raw_sap) * 1e6
    raw = SimpleNamespace(time=t[keep], flux=summed[keep] / np.median(summed[keep]))
    nearby = [r for r in diagnostic["source_proximity"] if r["distance_pixels"] is not None
              and r["distance_pixels"] <= 1]
    high = all(r["valid_offsets"] >= 96 and r["tail_fraction"] is not None and r["tail_fraction"] <= .05
               and r["statistic_e_per_s"] > 0 for r in (diagnostic["aperture_rank"], diagnostic["peak_rank"]))
    assigned = nearby[0]["source_id"] if high and len(nearby) == 1 and nearby[0]["bootstrap_within_one"] >= .8 else None
    write_json(OUT / "pixels.json", dict(receipt_sha256=digest(RECEIPT),
               photometry_sha256=digest(OUT / "photometry.json"), target_xy=target_xy, target_gaia=target_id,
               matched_cadences=len(t), removed_by_mask=int((~keep).sum()), mask_flags=flags,
               sources=sources, aperture=aperture.tolist(), region=region.tolist(), difference=diagnostic,
               known_planet_controls=known, raw_aperture=dict(
                   rms_difference_from_sap_ppm=float(np.sqrt(np.mean(relative**2))),
                   measurements=measurements(raw, clock)), spatially_consistent_source=assigned))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "photometry", "pixels"))
    stage = parser.parse_args().stage
    host, spec, obs, receipt, clock, prior = inputs()
    if stage == "download":
        acquire(spec, obs)
    else:
        common = photometry(host, obs, receipt, clock, prior)
        if stage == "pixels":
            pixel_diagnostics(host, spec, obs, common, clock)
