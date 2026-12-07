"""Compare TOI-904 sector 27 SAP/PDCSAP and locate its frozen-phase pixel deficit."""
import argparse
import csv
from io import BytesIO
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter

from science.benchmark.run import preprocess
from science.data_access.tess import fetch, product_url
from science.multiplanet.archival_search import COHORT, score
from science.multiplanet.archival_weak_repeat import CACHE as PHOTOMETRY_CACHE
from science.multiplanet.archival_weak_repeat import MANIFEST, OUT as REPEAT, phase_rank, valid_depth
from science.multiplanet.search import companion_windows, subset
from science.multiplanet.toi2096_pixels import event_images, peak
from science.multiplanet.two_sector import read
from science.storage import digest, get_public, write_bytes, write_json
from science.vetting.phase4 import CONF

BASE = Path("experiments/phase6/toi904-sector27-origin")
OUT = Path("reports/phase6/toi904-sector27-origin")
CACHE = Path("data/phase6-toi904-sector27-origin")
GAIA = COHORT.with_name("gaia-261257684.csv")
RECEIPT = OUT / "pixel-receipt.json"
OFFSETS = tuple(i / 64 for i in range(64))


def inputs():
    target = next(row for row in read(MANIFEST)["targets"] if row["host"] == "TOI-904")
    spec = next(row for row in target["products"] if row["sector"] == 27)
    return target, spec


def acquisition(spec, *, cache=CACHE, receipt_file=RECEIPT, gaia_file=GAIA):
    url = product_url(spec["tic"], spec["sector"], spec["product"]).replace("_lc.fits", "_tp.fits")
    url = url.replace("https://archive.stsci.edu/missions/tess/", "https://stpubdata.s3.amazonaws.com/tess/public/")
    path = cache / url.split("/")[-1]
    if not path.exists():
        body, _ = get_public(url, limit=256 * 1024**2)
        with fits.open(BytesIO(body), memmap=False) as hdus:
            hdus.verify("exception")
            if (hdus[0].header["TICID"], hdus[0].header["SECTOR"]) != (spec["tic"], spec["sector"]):
                raise ValueError("Unexpected target pixel identity")
        write_bytes(path, body)
    write_json(receipt_file, dict(product=path.name, sha256=digest(path), url=url, gaia_sha256=digest(gaia_file)))


def photometry(target, spec):
    observation, receipt = fetch(spec, PHOTOMETRY_CACHE, offline=True)
    expected = read(REPEAT / "receipts.json")["products"][spec["product"]]
    if receipt != expected:
        raise ValueError("Original sector 27 photometry differs")
    products = {}
    for name in ("SAP", "PDCSAP"):
        config = {**CONF, "preprocessing": {**CONF["preprocessing"], "flux": f"{name}_FLUX"}}
        products[name], _ = preprocess(observation, config, "reflect")
    common = np.intersect1d(products["SAP"].time, products["PDCSAP"].time)
    keep, _, flags = companion_windows(common, target)
    prior = next(row for row in read(REPEAT / "results.json")["hosts"] if row["host"] == target["host"])
    native = products["PDCSAP"]
    native_keep, _, _ = companion_windows(native.time, target)
    if score(subset(native, native_keep), target["peak"]) != prior["sectors"][0]["observed"]:
        raise ValueError("Original PDCSAP repeat measurement differs")
    results = {}
    for name, curve in products.items():
        results[name] = {}
        for label, timestamps in (("masked", common[keep]), ("unmasked", common)):
            selected = subset(curve, np.isin(curve.time, timestamps))
            rows = [score(selected, target["peak"], shift) for shift in OFFSETS]
            depths = rows[0]["depths_ppm"]
            leave_out = [float(np.median(depths[:i] + depths[i + 1:])) for i in range(len(depths))] if len(depths) >= 3 else []
            results[name][label] = dict(rank=phase_rank([valid_depth(row) for row in rows]),
                                        leave_one_out_ppm=leave_out, controls=rows)
    write_json(OUT / "photometry.json", dict(manifest_sha256=digest(MANIFEST), sha256=receipt["sha256"],
               common_cadences=len(common), masked_cadences=int((~keep).sum()), flags=flags,
               native={k: len(v.time) for k, v in products.items()}, measurements=results))
    return observation, common


def gaia_sources(wcs, year, shape, gaia_file=GAIA):
    sources = []
    with gaia_file.open() as stream:
        for row in csv.DictReader(stream):
            ra, dec = float(row["ra"]), float(row["dec"])
            if row["pmra"] and row["pmdec"]:
                ra += (year - 2016) * float(row["pmra"]) / (3.6e6 * np.cos(np.deg2rad(dec)))
                dec += (year - 2016) * float(row["pmdec"]) / 3.6e6
            x, y = map(float, wcs.world_to_pixel_values(ra, dec))
            if -.5 <= x < shape[1] - .5 and -.5 <= y < shape[0] - .5:
                sources.append(dict(source_id=row["source_id"], xy=[x, y], g=float(row["phot_g_mean_mag"])))
    return sources


def cube(spec, observation, common, *, cache=CACHE, receipt_file=RECEIPT, gaia_file=GAIA):
    receipt = read(receipt_file)
    path = cache / receipt["product"]
    if digest(path) != receipt["sha256"] or digest(gaia_file) != receipt["gaia_sha256"]:
        raise ValueError("Pixel or Gaia digest differs")
    cadences = observation.cadence[np.isin(observation.time, common)]
    with fits.open(path, memmap=True) as hdus:
        h, tab, aperture_hdu = hdus[0].header, hdus[1], hdus["APERTURE"]
        if any(h[k] != observation.headers[k] for k in ("TICID", "SECTOR", "CAMERA", "CCD")):
            raise ValueError("Photometry and pixel identities differ")
        th = tab.header
        if (th["TIMESYS"], th["BJDREFI"], th["BJDREFF"]) != ("TDB", 2457000, 0) or abs(th["TIMEDEL"] * 86400 - 120) > 1:
            raise ValueError("Unexpected pixel time system")
        rows = tab.data
        keep = np.isin(rows["CADENCENO"], cadences) & (rows["QUALITY"] == 0)
        times = np.array(rows["TIME"][keep])
        expected = observation.time[np.isin(observation.cadence, rows["CADENCENO"][keep])]
        if len(times) < 10 or len(times) != len(expected) or not np.allclose(times, expected, atol=1e-6, rtol=0):
            raise ValueError("Pixel cadence times do not align")
        flux = rows["FLUX"][keep].astype(float)
        aper = (aperture_hdu.data & 2) != 0
        wcs = WCS(aperture_hdu.header).celestial
        target_xy = [float(v) for v in wcs.world_to_pixel_values(h["RA_OBJ"], h["DEC_OBJ"])]
    sources = gaia_sources(wcs, Time(2457000 + np.median(times), format="jd", scale="tdb").jyear,
                           aper.shape, gaia_file)
    nearest = min(sources, key=lambda s: np.linalg.norm(np.subtract(s["xy"], target_xy)))
    if np.linalg.norm(np.subtract(nearest["xy"], target_xy)) > .25:
        raise ValueError("No Gaia counterpart within five arcseconds")
    return times, flux, aper, target_xy, sources, nearest["source_id"]


def pixel_rank(values):
    result = phase_rank(values)
    result["statistic_e_per_s"] = result.pop("statistic_ppm")
    return result


def difference(t, flux, clock, aperture, region, sources, minimum, *, offsets=OFFSETS):
    model = dict(coefficients=[clock["epoch_btjd"], clock["period_days"], 0., 0.], frequency=0.)
    width = clock["duration_hours"] / 24
    rows = []
    for index, shift in enumerate(offsets):
        events = event_images(t, flux, model, width, shift)
        if len(events):
            events = events[np.isfinite(events[:, aperture]).all(axis=1)]
        if len(events) >= minimum:
            image = np.nanmedian(events, axis=0)
            if not np.isfinite(image[aperture]).all() or not np.isfinite(image[region]).any():
                raise ValueError("Insufficient finite pixel coverage")
            aper = float(np.median(events[:, aperture].sum(axis=1)))
            maximum = float(np.nanmax(image[region]))
        else:
            image, aper, maximum = None, None, None
        rows.append(dict(phase=shift, events=len(events), aperture=aper, maximum=maximum))
        if index == 0:
            on, on_events = image, events
    result = dict(controls=rows, aperture_rank=pixel_rank([r["aperture"] for r in rows]),
                  peak_rank=pixel_rank([r["maximum"] for r in rows]))
    if on is None:
        return dict(result, image=None, peak_xy=None, source_proximity=[])
    best = peak(on, region)
    rng = np.random.default_rng(904)
    samples = np.zeros(on.shape, dtype=int)
    for indices in rng.integers(len(on_events), size=(500, len(on_events))):
        loc = peak(np.nanmedian(on_events[indices], axis=0), region)
        if loc is not None:
            samples[loc[1], loc[0]] += 1
    yy, xx = np.indices(on.shape)
    proximity = []
    for s in sources:
        x, y = s["xy"]
        distance = None if best is None else float(np.hypot(best[0] - x, best[1] - y))
        proximity.append(dict(source_id=s["source_id"], distance_pixels=distance,
                              bootstrap_within_one=float(samples[np.hypot(xx - x, yy - y) <= 1].sum() / 500)))
    return dict(result, image=np.where(np.isfinite(on), on, None).tolist(), peak_xy=best,
                bootstrap_counts=samples.tolist(), source_proximity=proximity)


def pixels(target, spec, observation, common):
    t, flux, aperture, target_xy, sources, target_id = cube(spec, observation, common)
    region = maximum_filter(aperture, size=3, mode="constant")
    keep, _, _ = companion_windows(t, target)
    stats = difference(t[keep], flux[keep], target["peak"], aperture, region, sources, 3)
    # Compare the two aperture estimators before trend removal. Summing pixels
    # before taking a cadence median need not equal summing their medians.
    summed = flux[:, aperture].sum(axis=1)
    positions = np.searchsorted(common, t - 1e-6)
    if np.any(positions >= len(common)) or not np.allclose(common[positions], t, atol=1e-6, rtol=0):
        raise ValueError("Cannot match the raw pixel sum to SAP timestamps")
    sap = observation.photometry["SAP_FLUX"][np.isin(observation.time, common)][positions]
    relative = (summed - sap) / np.median(sap) * 1e6
    raw = SimpleNamespace(time=t[keep], flux=summed[keep] / np.median(summed[keep]))
    raw_controls = [score(raw, target["peak"], shift) for shift in OFFSETS]
    raw_aperture = dict(pixels_minus_sap_rms_ppm=float(np.sqrt(np.mean(relative**2))),
                        median_flux_e_per_s=float(np.median(summed[keep])), on=raw_controls[0],
                        rank=phase_rank([valid_depth(row) for row in raw_controls]))
    b, c = target["companions"]
    c_only, _, _ = companion_windows(t, dict(target, companions=[c]))
    known = difference(t[c_only], flux[c_only], dict(epoch_btjd=b["epoch"], period_days=b["period"],
                                                   duration_hours=b["hours"]), aperture, region, sources, 2)
    near = [r for r in stats["source_proximity"] if r["distance_pixels"] is not None and r["distance_pixels"] <= 1]
    high = all(r["valid_offsets"] >= 40 and r["tail_fraction"] is not None and r["tail_fraction"] <= .05
               and r["statistic_e_per_s"] > 0 for r in (stats["aperture_rank"], stats["peak_rank"]))
    assigned = near[0]["source_id"] if high and len(near) == 1 and near[0]["bootstrap_within_one"] >= .8 else None
    write_json(OUT / "pixels.json", dict(receipt_sha256=digest(RECEIPT), photometry_sha256=digest(OUT / "photometry.json"),
               matched_cadences=len(t), removed_by_mask=int((~keep).sum()), target_xy=target_xy,
               target_gaia=target_id, sources=sources, aperture=aperture.tolist(), region=region.tolist(),
               frozen_clock=stats, known_b=known, raw_aperture_diagnostic=raw_aperture,
               spatially_consistent_source=assigned))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("photometry", "download", "pixels"))
    stage = parser.parse_args().stage
    target, spec = inputs()
    if stage == "download":
        acquisition(spec)
    else:
        observation, common = photometry(target, spec)
        if stage == "pixels":
            pixels(target, spec, observation, common)
