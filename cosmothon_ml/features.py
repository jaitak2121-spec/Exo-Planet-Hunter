"""Extract inference-time evidence conditional on a supplied transit ephemeris."""
import argparse
import csv
import json

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

from cosmothon_ml.acquire import BASE, CACHE, DATA, digest, write

FEATURES = (
    "depth_ppm","snr","scatter_ppm","variability_ppm","events","coverage",
    "near_gap_fraction","shape","odd_even","secondary_snr","consistency",
)

def robust(values):
    return 1.4826*np.median(np.abs(values-np.median(values)))


def read_flux(path, spec):
    with fits.open(path,memmap=False) as hdus:
        h, data = hdus[0].header, hdus[1].data
        th=hdus[1].header
        if (h["TICID"],h["SECTOR"],th["BJDREFI"],th["TIMESYS"]) != (spec["tic"],spec["sector"],2457000,"TDB"):
            raise ValueError("FITS identity or time system differs")
        if abs(th["TIMEDEL"]*86400-120)>1:
            raise ValueError("FITS cadence differs")
        t, y, e = (np.array(data[k],dtype=float) for k in ("TIME","PDCSAP_FLUX","PDCSAP_FLUX_ERR"))
        valid=np.isfinite(t)&np.isfinite(y)&np.isfinite(e)&(e>0)&(data["QUALITY"]==0)
    t,y=t[valid],y[valid]
    if len(t)<50 or np.any(np.diff(t)<=0) or np.median(y)<=0:
        raise ValueError("Insufficient or invalid photometry")
    y/=np.median(y)
    trend=np.ones_like(y)
    for indices in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>5*120/86400)+1):
        if len(indices)>=721:
            trend[indices]=median_filter(y[indices],721,mode="reflect")
    if np.any(trend<=0):
        raise ValueError("Nonpositive trend")
    return t,y/trend,trend


def windows(t,y,p,epoch,w):
    rows=[]
    for n in range(int(np.floor((t[0]-epoch)/p)),int(np.ceil((t[-1]-epoch)/p))+1):
        c=epoch+n*p
        L,R=np.searchsorted(t,[c-2*w,c+2*w])
        x,fl=t[L:R]-c,y[L:R]
        core=abs(x)<=w/2
        left=(x<-.65*w)
        right=(x>.65*w)
        if min(core.sum(),left.sum(),right.sum())<5:
            continue
        baseline=(np.median(fl[left])+np.median(fl[right]))/2
        wings=core & (abs(x)>.25*w)
        middle=abs(x)<.2*w
        shape=(baseline-np.median(fl[wings]),baseline-np.median(fl[middle])) if min(wings.sum(),middle.sum())>=3 else None
        rows.append((n,c,float(baseline-np.median(fl[core])),shape))
    return rows


def features(path,spec):
    t,y,trend=read_flux(path,spec)
    p,e,w=spec["period"],spec["epoch"],spec["hours"]/24
    events=windows(t,y,p,e,w)
    if len(events)<2:
        raise ValueError("Fewer than two measurable transit windows")
    depth=np.array([r[2] for r in events])
    med=float(np.median(depth))
    adjacent=np.diff(t)<1.5*120/86400
    noise=max(1e-8,float(robust(np.diff(y)[adjacent])/np.sqrt(2)))
    phase=(t-e+p/2)%p-p/2
    cadence_count=np.count_nonzero(abs(phase)<=w/2)
    noise_mean=noise/np.sqrt(cadence_count)
    odd=np.array([r[2] for r in events if r[0]%2])
    even=np.array([r[2] for r in events if not r[0]%2])
    second=windows(t,y,p,e+p/2,w)
    shapes=[r[3] for r in events if r[3] is not None]
    gap=np.diff(t)>.1
    edges=np.r_[t[:-1][gap],t[1:][gap]]
    near=np.array([np.any(abs(edges-r[1])<=2/24) for r in events])
    shape=np.median(shapes,axis=0) if shapes else None
    feature=dict(depth_ppm=med*1e6,snr=med/noise_mean,scatter_ppm=noise*1e6,
        variability_ppm=float(np.ptp(np.percentile(trend,[5,95]))*1e6),events=len(events),
        coverage=len(events)/max(1,np.floor((t[-1]-e)/p)-np.ceil((t[0]-e)/p)+1),
        near_gap_fraction=float(near.mean()),shape=float(shape[0]/max(abs(shape[1]),noise_mean)) if shapes else None,
        odd_even=float(abs(np.median(odd)-np.median(even))/max(noise_mean,robust(depth)/np.sqrt(len(depth)))) if len(odd) and len(even) else None,
        secondary_snr=float(np.median([r[2] for r in second])/noise_mean) if second else None,
        consistency=float(robust(depth)/max(noise_mean,abs(med))))
    return feature, t, y


def run():
    manifest=json.loads((DATA/"manifest.json").read_text())["rows"]
    receipts={r["product"]:r for r in json.loads((DATA/"receipts.json").read_text())}
    rows, skipped, hashes = [], [], set()
    for r in manifest:
        receipt=receipts[r["product"]]
        try:
            path=CACHE/r["product"]
            sha=receipt.get("sha256")
            if not sha or digest(path)!=sha or sha in hashes:
                raise ValueError("Missing, changed, or duplicated observation")
            x,_,_=features(path,r)
            hashes.add(sha)
            rows.append({**r,"sha256":sha,**x})
        except (ValueError,OSError) as exc:
            skipped.append(dict(tic=r["tic"],label=r["label"],split=r["split"],reason=str(exc)))
    with (DATA/"features.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    write(DATA/"excluded.json",skipped)
    print("Usable",len(rows),"excluded",len(skipped),flush=True)


if __name__=="__main__":
    run()
