"""Compare two fixed sky positions with calibrated TESS pixel response functions."""
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates

from science.multiplanet import toi2096_pixels as pixels
from science.multiplanet.toi2096_prf_sources import BASE, CACHE
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-prf")
SOURCES = {"target":"1126422935076082176", "neighbor":"1126422935075485184"}


def templates(receipt, calibrations, shape, sources, perturbations=None):
    with fits.open(pixels.CACHE/receipt["product"]) as hdus:
        h = hdus[1].header
        x = h["1CRV5P"] + (shape[1]-1)/2
        y = h["2CRV5P"] + (shape[0]-1)/2
        camera, ccd = hdus[0].header["CAMERA"], hdus[0].header["CCD"]
    rows = sorted({c["row"] for c in calibrations})
    cols = sorted({c["col"] for c in calibrations})
    assert len(calibrations) == 4 and cols[0]<x<cols[1] and rows[0]<y<rows[1]
    combined = np.zeros((117,117))
    for c in calibrations:
        path = CACHE/c["file"]
        if digest(path) != c["sha256"] or (camera,ccd)!=(c["camera"],c["ccd"]):
            raise ValueError("PRF calibration mismatch")
        wx = 1-abs(x-c["col"])/(cols[1]-cols[0])
        wy = 1-abs(y-c["row"])/(rows[1]-rows[0])
        combined += wx*wy*fits.getdata(path,0)
    yy, xx = np.indices(shape)
    positions = {name:np.array(next(s["xy"] for s in sources if s["source_id"]==source_id))
                 for name,source_id in SOURCES.items()}

    def sample(position, scale):
        sx,sy = position
        prf = map_coordinates(combined,[58+9*(yy-sy)/scale,58+9*(xx-sx)/scale],order=1,
                              mode="constant",cval=0)
        return prf/prf.sum()

    result = {name:sample(position,1.) for name,position in positions.items()}
    if perturbations:
        direction = positions["neighbor"] - positions["target"]
        direction /= np.linalg.norm(direction)
        perpendicular = direction[::-1] * [-1,1]
        for label, along, across, scale in perturbations:
            offset = along*direction + across*perpendicular
            result[label] = {name:sample(position+offset,scale) for name,position in positions.items()}
    return result


def fit_group(t,flux,model,width,region,template,frozen=None):
    samples = [pixels.event_images(t,flux,model,width,i/32) for i in range(32)]
    stack = np.array([np.nanmedian(a,axis=0) for a in samples])
    if frozen is not None and not np.array_equal(stack[0], np.array(frozen,dtype=float), equal_nan=True):
        raise ValueError("On-clock image does not match the frozen localization")
    keep = region & np.isfinite(stack).all(axis=0)
    sigma = stack[1:,keep].std(axis=0,ddof=1)
    weights = np.maximum(sigma,np.median(sigma)/2)**-2
    axes = np.array([template[k][keep] for k in SOURCES])
    centered = axes - np.average(axes,weights=weights,axis=1)[:,None]
    norm = np.sum(centered**2 * weights,axis=1)

    def fit(images):
        projection = (images * weights) @ centered.T
        amp = np.maximum(projection,0)/norm
        return amp, amp**2 * norm

    amps, scores = fit(stack[:,keep])
    rng = np.random.default_rng(2096)
    events = samples[0][:,keep]
    boot = np.median(events[rng.integers(len(events),size=(500,len(events)))],axis=1)
    _, boot_scores = fit(boot)
    delta = scores[:,0]-scores[:,1]
    boot_delta = boot_scores[:,0]-boot_scores[:,1]
    return dict(events=len(events), pixels=int(keep.sum()), delta=float(delta[0]),
                delta95=np.percentile(boot_delta,[2.5,97.5]).tolist(),
                bootstrap_target_fraction=float(np.mean(boot_delta>0)),
                target=dict(amplitude=amps[0,0], improvement=scores[0,0],
                            rank=int(sum(scores[:,0]>=scores[0,0]))),
                neighbor=dict(amplitude=amps[0,1], improvement=scores[0,1],
                              rank=int(sum(scores[:,1]>=scores[0,1]))),
                phases=scores.tolist())


def fit_sector(spec, receipt, calibrations, fit, refs, originals=None, *, fit_images=fit_group, perturbations=None):
    t, flux, aperture, region, _, sources = pixels.pixel_data(spec,receipt)
    template = templates(receipt,calibrations,aperture.shape,sources,perturbations)
    b,c = refs
    known = ~pixels.transit_window(t,b)
    clean = known & ~pixels.transit_window(t,c)
    planet = dict(coefficients=[float(c["epoch_bjd"])-2457000,float(c["period_days"]),0.,0.],frequency=0.)
    groups = [(k,m,fit["width"],clean) for k,m in fit["winners"].items()]
    groups.append(("known_c",planet,float(c["duration_hours"])/24,known))
    return {k:fit_images(t[mask],flux[mask],model,width,region,template,
                        None if originals is None else originals[k]["image"])
            for k,model,width,mask in groups}


def main():
    source = pixels.audit.source
    original = source.read(pixels.OUT/"diagnostics.json")
    receipt = source.read(pixels.BASE/"sources.json")
    if digest(pixels.BASE/"gaia.csv")!=receipt["gaia_sha256"]:
        raise ValueError("Gaia table differs")
    fit = source.read(source.FIT)["tracked"]
    calibrations = source.read(BASE/"calibrations.json")
    with pixels.audit.REFS.open() as stream:
        b,c = [r for r in csv.DictReader(stream) if r["planet"].startswith("TOI-2096 ")]
    results = {}
    for spec in pixels.inputs(source,"TOI-2096",5):
        sector = str(spec["sector"])
        if sector not in original:
            continue
        rec = next(r for r in receipt["products"] if r["sector"]==spec["sector"])
        sector_calibrations = [r for r in calibrations if r["sector"]==spec["sector"]]
        results[sector] = fit_sector(spec,rec,sector_calibrations,fit,(b,c),
                                     original[sector]["diagnostics"])
    write_json(OUT/"fits.json",dict(sectors=results, source_ids=SOURCES,
                                  frozen_images_sha256=digest(pixels.OUT/"diagnostics.json"),
                                  calibration_sha256=digest(BASE/"calibrations.json")))


if __name__=="__main__":
    main()
