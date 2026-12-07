"""Compare two fixed PRFs in HD 23472's archived sector 69 pixel images."""
import argparse
from pathlib import Path

import numpy as np

from science.benchmark.run import preprocess
from science.multiplanet import hd23472_sector69_origin as archived
from science.multiplanet import toi904_origin as origin
from science.multiplanet import toi904_prf as prf
from science.multiplanet.search import companion_windows
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/hd23472-sector69-prf")
OUT = Path("reports/phase6/hd23472-sector69-prf")
CACHE = Path("data/phase6-hd23472-sector69-prf")
CALIBRATIONS = BASE / "calibrations.json"
CAL_INPUTS = dict(cache=CACHE, calibrations=CALIBRATIONS,
                  pixel_cache=archived.CACHE, pixel_receipt=archived.RECEIPT)
SOURCES = dict(target="4674216245427964416", neighbor="4674216245427964672")


def checked_fit(t, flux, clock, aperture, region, templates, prior, minimum, omissions=False):
    result = prf.fit(t, flux, clock, aperture, region, templates, prior, minimum,
                     offsets=archived.OFFSETS, leave_one_event_out=omissions)
    counts = ([row["events"] for row in result["phase_controls"]] if "phase_controls" in result
              else result["count_by_phase"])
    if counts != [row["events"] for row in prior["controls"]]:
        raise ValueError("Archived phase coverage changed")
    return result


def run():
    host, spec, obs, receipt, clock, _ = archived.inputs()
    phot_path = archived.OUT / "photometry.json"
    pix_path = archived.OUT / "pixels.json"
    phot, pix = read(phot_path), read(pix_path)
    if (pix["photometry_sha256"] != digest(phot_path) or pix["receipt_sha256"] != digest(archived.RECEIPT)
            or phot["clock"] != clock or phot["light_curve_sha256"] != receipt["sha256"]):
        raise ValueError("Frozen pixel or photometry provenance changed")
    time = []
    for name in ("SAP", "PDCSAP"):
        config = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        time.append(preprocess(obs, config, "reflect")[0].time)
    common = np.intersect1d(*time)
    if len(common) != phot["common_cadences"]:
        raise ValueError("Frozen common photometric coverage changed")
    t, flux, aperture, target_xy, sources, target_id = origin.cube(
        spec, obs, common, cache=archived.CACHE, receipt_file=archived.RECEIPT, gaia_file=archived.FIELD)
    if (sources != pix["sources"] or target_id != SOURCES["target"] or target_xy != pix["target_xy"]
            or aperture.tolist() != pix["aperture"] or len(t) != pix["matched_cadences"]):
        raise ValueError("Frozen source positions, pixel aperture or cadence selection changed")
    region = np.array(pix["region"], dtype=bool)
    templates, positions, weights = prf.templates(sources, source_ids=SOURCES, **CAL_INPUTS)
    keep, _, _ = companion_windows(t, host)
    if int((~keep).sum()) != pix["removed_by_mask"]:
        raise ValueError("Frozen five-planet mask changed")
    residual = checked_fit(t[keep], flux[keep], clock, aperture, region, templates, pix["difference"], 3,
                           omissions=True)
    companion = next(c for c in host["companions"] if c["name"] == "HD 23472 f")
    other = [c for c in host["companions"] if c != companion]
    keep_f, _, _ = companion_windows(t, dict(host, companions=other))
    f_clock = dict(period_days=companion["period"], epoch_btjd=companion["epoch"],
                   duration_hours=companion["hours"])
    control = checked_fit(t[keep_f], flux[keep_f], f_clock, aperture, region, templates,
                          pix["known_planet_controls"]["HD 23472 f"], 2)
    write_json(OUT / "results.json", dict(protocol_sha256=digest(BASE / "PROTOCOL.md"),
               prior_pixel_sha256=digest(pix_path), calibration_sha256=digest(CALIBRATIONS),
               source_ids=SOURCES, positions=positions, interpolation=weights, templates=templates.tolist(),
               clock=clock, residual=residual, known_f=control))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "fit"))
    if parser.parse_args().stage == "download":
        prf.download(**CAL_INPUTS)
    else:
        run()
