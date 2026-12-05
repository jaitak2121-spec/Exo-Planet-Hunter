"""Frozen-clock TESS difference images and Gaia comparisons for TOI-2096."""
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter

from science.data_access.tess import fetch
from science.multiplanet import toi2096_flux as audit
from science.multiplanet.capped_attribution import transit_window
from science.multiplanet.cross_system import design
from science.multiplanet.toi1749_stack import inputs
from science.multiplanet.toi2096_pixel_sources import BASE, CACHE, OUT
from science.storage import digest, write_json


def event_windows(t, model, width, offset):
    co = model["coefficients"]
    period = co[1]
    amplitude = np.hypot(*co[2:])
    cycles = np.arange(np.floor((t[0]-co[0]-amplitude)/period)-2,
                       np.ceil((t[-1]-co[0]+amplitude)/period)+3)
    centers = design(cycles,model["frequency"]) @ co + offset*period
    limit = min(period/2,2*width)
    for center in centers:
        i,j = np.searchsorted(t,[center-limit,center+limit])
        dt = t[i:j]-center
        selections = (abs(dt)<width/2,(dt < -.65*width) & (dt > -limit),
                      (dt > .65*width) & (dt < limit))
        yield tuple(np.flatnonzero(m)+i for m in selections)


def event_images(t, flux, model, width, offset):
    images = []
    for selections in event_windows(t,model,width,offset):
        if min(map(len,selections)) < 5:
            continue
        inside,left,right = [np.nanmedian(flux[m],axis=0) for m in selections]
        images.append((left+right)/2-inside)
    return np.asarray(images)


def peak(image,region):
    y,x = np.unravel_index(np.argmax(np.where(region & np.isfinite(image),image,-np.inf)),image.shape)
    if not np.isfinite(image[y,x]) or image[y,x]<=0:
        return None
    return [int(x),int(y)]


def diagnose(t, flux, model, width, aperture, region, sources, target):
    controls = []
    for index in range(32):
        images = event_images(t,flux,model,width,index/32)
        if len(images)<1:
            raise ValueError("No covered events for difference image")
        image = np.nanmedian(images,axis=0)
        if not np.isfinite(image[aperture]).all():
            raise ValueError("Missing optimal-aperture pixels")
        controls.append(dict(phase=index/32,events=len(images),aperture=float(image[aperture].sum()),
                             maximum=float(np.nanmax(image[region]))))
        if index==0:
            on_images, on = images, image
    xy = peak(on,region)
    rng = np.random.default_rng(2096)
    counts = np.zeros(on.shape,dtype=int)
    for _ in range(500):
        p = peak(np.nanmedian(on_images[rng.integers(len(on_images),size=len(on_images))],axis=0),region)
        if p:
            counts[p[1],p[0]] += 1
    finite = np.isfinite(on)
    stats = dict(controls=controls,aperture_rank=sum(r["aperture"]>=controls[0]["aperture"] for r in controls),
                 peak_rank=sum(r["maximum"]>=controls[0]["maximum"] for r in controls),
                 peak_xy=xy, bootstrap_peak_counts=counts.tolist(),bootstrap_no_positive=int(500-counts.sum()),
                 bootstrap_unique_pixels=int(np.count_nonzero(counts)),
                 image=np.where(finite,on,None).tolist())
    if xy:
        nearest = min(sources,key=lambda s:np.linalg.norm(np.subtract(xy,s["xy"])))
        stats.update(target_offset_pixels=float(np.linalg.norm(np.subtract(xy,target))),
                     nearest_gaia=nearest["source_id"],nearest_distance_pixels=float(np.linalg.norm(np.subtract(xy,nearest["xy"]))))
    return stats


def catalogue(wcs, year, shape):
    result=[]
    with (BASE/"gaia.csv").open() as f:
        for s in csv.DictReader(f):
            ra,dec=float(s["ra"]),float(s["dec"])
            has_pm=bool(s["pmra"].strip() and s["pmdec"].strip())
            if has_pm:
                ra += (year-2016)*float(s["pmra"])/(3.6e6*np.cos(np.deg2rad(dec)))
                dec += (year-2016)*float(s["pmdec"])/3.6e6
            x,y=map(float,wcs.world_to_pixel_values(ra,dec))
            if -.5<=x<shape[1]-.5 and -.5<=y<shape[0]-.5:
                result.append(dict(source_id=s["source_id"],xy=[x,y],g=float(s["phot_g_mean_mag"])
                                   if s["phot_g_mean_mag"].strip() else None,pm_applied=has_pm))
    return result


def pixel_data(spec,receipt):
    path=CACHE/receipt["product"]
    if digest(path)!=receipt["sha256"]:
        raise ValueError("Pixel digest changed")
    obs, meta=fetch(spec,Path(spec["cache"]),offline=True)
    if meta["sha256"]!=spec["sha256"]:
        raise ValueError("Light curve digest changed")
    products=audit.prepare_products(obs)
    common=np.intersect1d(products["SAP"].time,products["PDCSAP"].time)
    cadences=obs.cadence[np.isin(obs.time,common)]
    with fits.open(path,memmap=True) as hdus:
        h=hdus[0].header
        if (h["TICID"],h["SECTOR"])!=(spec["tic"],spec["sector"]):
            raise ValueError("TPF identity differs from LC")
        header=hdus[1].header
        if (header["TIMESYS"],header["BJDREFI"]) != ("TDB",2457000) or abs(header["TIMEDEL"]*86400-120)>1:
            raise ValueError("Unexpected TPF time reference or cadence")
        tab=hdus[1].data
        keep=np.isin(tab["CADENCENO"],cadences) & (tab["QUALITY"]==0)
        t=tab["TIME"][keep]
        if len(t)!=len(common) or not np.allclose(t,common,rtol=0,atol=1e-6):
            raise ValueError("TPF cadence/time mismatch")
        flux=tab["FLUX"][keep].astype(float)
        aperture=(hdus["APERTURE"].data & 2)!=0
        region=maximum_filter(aperture,size=3,mode="constant")
        wcs=WCS(hdus["APERTURE"].header).celestial
        target=list(map(float,wcs.world_to_pixel_values(h["RA_OBJ"],h["DEC_OBJ"])))
    sources=catalogue(wcs,Time(2457000+np.median(t),format="jd",scale="tdb").jyear,aperture.shape)
    return t,flux,aperture,region,target,sources


def sector(spec,receipt,fit,refs):
    t,flux,aperture,region,target,sources = pixel_data(spec,receipt)
    b,c=refs
    masked=transit_window(t,b)|transit_window(t,c)
    stats={k:diagnose(t[~masked],flux[~masked],m,fit["width"],aperture,region,sources,target)
           for k,m in fit["winners"].items()}
    remove=transit_window(t,b)
    planet=dict(coefficients=[float(c["epoch_bjd"])-2457000,float(c["period_days"]),0.,0.],frequency=0.)
    stats["known_c"]=diagnose(t[~remove],flux[~remove],planet,float(c["duration_hours"])/24,aperture,region,sources,target)
    return dict(target_xy=target,sources=sources,aperture=aperture.tolist(),search_region=region.tolist(),
                matched_cadences=len(t),masked_cadences=int(masked.sum()),diagnostics=stats)


def figure(result):
    import matplotlib.pyplot as plt
    fig, axes=plt.subplots(2,3,figsize=(10,6),layout="constrained")
    for row,(s,r) in enumerate(result.items()):
        for ax,(kind,d) in zip(axes[row],r["diagnostics"].items()):
            a=np.array(d["image"],dtype=float)
            lim=np.nanmax(abs(a[np.array(r["search_region"])]))
            im=ax.imshow(a,origin="lower",cmap="RdBu_r",vmin=-lim,vmax=lim)
            ax.contour(r["aperture"],levels=[.5],colors="black",linewidths=.6)
            for src in r["sources"]:
                ax.plot(*src["xy"],"o",mfc="none",mec="gray",ms=4)
            ax.plot(*r["target_xy"],"+",color="limegreen",ms=11)
            if d["peak_xy"]:
                ax.plot(*d["peak_xy"],"x",color="gold",ms=8)
            ax.set_title(f"S{s} · {kind.replace('_',' ')}")
            fig.colorbar(im,ax=ax,shrink=.7,label="e⁻/s")
    fig.savefig(OUT/"difference-images.png",dpi=160)
    plt.close(fig)


def main():
    src=audit.source
    receipt=src.read(BASE/"sources.json")
    if digest(BASE/"gaia.csv")!=receipt["gaia_sha256"]:
        raise ValueError("Gaia digest mismatch")
    with audit.REFS.open() as stream:
        refs=sorted((r for r in csv.DictReader(stream) if r["planet"].startswith("TOI-2096 ")),key=lambda r:r["planet"])
    fit=src.read(src.FIT)["tracked"]
    result={}
    for spec in inputs(src,"TOI-2096",5):
        if spec["sector"] in (53,60):
            rec=next(r for r in receipt["products"] if r["sector"]==spec["sector"])
            result[str(spec["sector"])]=sector(spec,rec,fit,refs)
    write_json(OUT/"diagnostics.json",result)
    figure(result)


if __name__=="__main__":
    main()
