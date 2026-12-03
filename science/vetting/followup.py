"""Evaluate the frozen follow-up manifest using checksum-verified local files."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.storage import digest, write_json
from science.vetting.acquire_followup import CACHE, OUT
from science.vetting.phase4 import CONF, contrast, events, median


def repeat(r, path):
    spec = dict(product=path.name, tic=r["tic"], sector=int(path.name.split("-")[1][1:]), cadence_seconds=120)
    obs, _ = fetch(spec, CACHE, offline=True)
    lc, _ = preprocess(obs, CONF, "reflect")
    depths = events(lc.time, lc.flux, r["period_days"], r["epoch_btjd"], r["duration_hours"]/24)
    values = [value for _, value in depths]
    z = contrast(values)
    return dict(sector=spec["sector"], events=depths, median_fraction=median(values), contrast=z,
                status="insufficient events or variance" if z is None else
                "repeat support" if z >= 3 else "below screen")


def neighbours(r, path):
    product = r["source"].split("/")[-1]
    hdr = json.loads((Path("data/phase3")/(product+".json")).read_text())["fits_headers"]
    centre = SkyCoord(hdr["RA_OBJ"], hdr["DEC_OBJ"], unit="deg")
    rows = []
    with path.open() as stream:
        for obj in csv.DictReader(stream):
            coord = SkyCoord(float(obj["ra"]), float(obj["dec"]), unit="deg")
            rows.append(dict(source_id=obj["source_id"], ra_deg=coord.ra.deg, dec_deg=coord.dec.deg, sep_arcsec=centre.separation(coord).arcsec,
                             g_mag=float(obj["phot_g_mean_mag"]) if obj["phot_g_mean_mag"] else None))
    return dict(status="cone search completed", sources=sorted(rows,key=lambda s:s["sep_arcsec"]))


def pixels(r, path):
    with fits.open(path, memmap=True) as hdus:
        if hdus[0].header["TICID"] != r["tic"] or hdus[0].header["SECTOR"] != r["sector"]:
            raise ValueError("Unexpected pixel product identity")
        tab = hdus[1].data
        good = np.isfinite(tab["TIME"]) & (tab["QUALITY"] == 0)
        t, flux = tab["TIME"][good], tab["FLUX"][good]
        p, w = r["period_days"], r["duration_hours"]/24
        cycles = np.rint((t-r["epoch_btjd"])/p)
        dt = t-r["epoch_btjd"]-cycles*p
        images = []
        for c in np.unique(cycles):
            side = min(2*w,p/2)
            masks = [(cycles==c)&m for m in (abs(dt)<w/2, (dt < -.65*w)&(dt > -side),
                                              (dt > .65*w)&(dt < side))]
            if min(m.sum() for m in masks) < 5:
                continue
            inside, before, after = [np.nanmedian(flux[m],axis=0) for m in masks]
            images.append((before+after)/2-inside)
        if not images:
            return dict(status="insufficient covered events")
        stack = np.nanmedian(images,axis=0)
        if not np.any(np.isfinite(stack)) or np.nanmax(stack)<=0:
            return dict(status="no positive finite decrement", events=len(images))
        y,x = np.unravel_index(np.nanargmax(stack),stack.shape)
        primary = hdus[0].header
        tx,ty = WCS(hdus["APERTURE"].header).world_to_pixel_values(primary["RA_OBJ"],primary["DEC_OBJ"])
        jack = []
        if len(images)>1:
            for i in range(len(images)):
                subset = np.nanmedian(images[:i]+images[i+1:],axis=0)
                if np.any(np.isfinite(subset)) and np.nanmax(subset)>0:
                    jy,jx = np.unravel_index(np.nanargmax(subset),subset.shape)
                    jack.append([int(jx),int(jy)])
        fig,ax = plt.subplots(figsize=(5,4),layout="constrained")
        im = ax.imshow(stack,origin="lower",cmap="cividis")
        ax.plot(tx,ty,"r+",label="Target WCS")
        ax.plot(x,y,"wo",fillstyle="none",label="Peak decrement")
        ax.legend(fontsize=8)
        ax.set(title=r["target"],xlabel="Stamp column (pixel)",ylabel="Stamp row (pixel)")
        fig.colorbar(im,label="Out − in (electrons/s)")
        fig.savefig(OUT/f'{r["tic"]}-difference.png',dpi=180)
        plt.close(fig)
        return dict(status="measured",events=len(images),peak_xy=[int(x),int(y)],target_xy=[float(tx),float(ty)],
                    offset_pixels=float(np.hypot(x-tx,y-ty)),leave_one_out_xy=jack)


def main():
    sources = {kind:{s["tic"]:s for s in json.loads((OUT/f"{kind}-sources.json").read_text())}
               for kind in ("repeat","gaia","pixel")}
    rows = []
    for r in json.loads(Path("reports/phase4/candidates.json").read_text()):
        row = dict(target=r["target"],tic=r["tic"],catalogue=r["catalogue_disposition"],original=r["classification"])
        for kind, fn in (("repeat",repeat),("gaia",neighbours),("pixel",pixels)):
            s = sources[kind].get(r["tic"])
            if not s or "error" in s:
                row[kind] = dict(status="download unavailable" if s else "outside pixel sample" if kind=="pixel" else "no later product in inventories")
                continue
            path = CACHE/s["product"]
            if digest(path) != s["sha256"]:
                raise ValueError(f"Checksum mismatch: {path}")
            row[kind] = fn(r,path)
        if row["pixel"]["status"] == "measured" and "sources" in row["gaia"]:
            with fits.open(CACHE/sources["pixel"][r["tic"]]["product"]) as hdus:
                aperture = hdus["APERTURE"]
                wcs = WCS(aperture.header)
                for star in row["gaia"]["sources"]:
                    x,y = wcs.world_to_pixel_values(star["ra_deg"], star["dec_deg"])
                    ix,iy = int(np.floor(x+.5)),int(np.floor(y+.5))
                    inside = 0 <= iy < aperture.data.shape[0] and 0 <= ix < aperture.data.shape[1]
                    star["in_optimal_aperture"] = bool(inside and aperture.data[iy,ix] & 2)
                    star["stamp_xy"] = [float(x),float(y)]
        rows.append(row)
    write_json(OUT/"diagnostics.json",rows)


if __name__ == "__main__":
    main()
