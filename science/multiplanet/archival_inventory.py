"""Select a fresh, Gaia-screened TESS cohort before any BLS searches."""
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astroquery.mast import Observations
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.ndimage import maximum_filter

from science.catalogues.nasa import tap, read_csv
from science.data_access.tess import fetch
from science.multiplanet.fresh_inventory import BASE as PAST
from science.multiplanet.two_sector import read
from science.storage import get_public, write_bytes, write_json
from science.vetting.acquire_followup import GAIA

BASE = Path("experiments/phase6/archival-pilot")
CACHE = Path("data/phase6-archival-pilot")
POOL = ("TOI-700","TOI-1266","TOI-712","TOI-1246","TOI-1468","TOI-904",
        "TOI-4010","TOI-2084","TOI-1224","TOI-2525","TOI-2202","TOI-2136")
TIME_SYSTEM = "BJDTDB"


def products(tic):
    rows = Observations.query_criteria(obs_collection="TESS", provenance_name="SPOC",
        target_name=str(tic),t_exptime=[119,121],dataproduct_type="timeseries",dataRights="PUBLIC")
    selected = {}
    for oid in map(str,rows["obs_id"]):
        match = re.fullmatch(rf"tess\d{{13}}-s(\d{{4}})-{tic:016d}-(\d{{4}})-s",oid)
        if match:
            sector, version = map(int,match.groups())
            selected[sector] = max(selected.get(sector,(0,"")),(version,oid+"_lc.fits"))
    return [dict(tic=tic,sector=s,cadence_seconds=120,product=selected[s][1]) for s in sorted(selected)]


def select_clocks(rows):
    clocks = []
    for planet in sorted({r["pl_name"] for r in rows}):
        options = [r for r in rows if r["pl_name"]==planet
                   and re.sub("[^A-Z]","",r["pl_tsystemref"].upper())==TIME_SYSTEM
                   and all(r[k] for k in ("pl_orbper","pl_tranmid","pl_trandur"))]
        if not options:
            return []
        r = min(options,key=lambda x:(x["default_flag"]!="1",
                 abs(float(x["pl_orbpererr1"])) if x["pl_orbpererr1"] else float("inf"),x["pl_refname"]))
        uncertainty = lambda key: max((abs(float(r[key+side])) for side in ("err1","err2") if r[key+side]),default=None)
        clocks.append(dict(name=planet,period=float(r["pl_orbper"]),epoch=float(r["pl_tranmid"])-2457000,
                           hours=float(r["pl_trandur"]),period_error=uncertainty("pl_orbper"),
                           epoch_error=uncertainty("pl_tranmid"),reference=r["pl_refname"]))
    return clocks


def field(tic, ra, dec):
    query = ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia_dr3_source "
             f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.066666666667)) "
             "AND phot_g_mean_mag IS NOT NULL ORDER BY phot_g_mean_mag")
    body,url = get_public(GAIA,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),limit=1024**2)
    path=BASE/f"gaia-{tic}.csv"
    write_bytes(path,body)
    return read_csv(body),url


def screen(specs):
    results = []
    for spec in specs:
        obs,meta=fetch(spec,CACHE)
        ra,dec=obs.headers["RA_OBJ"],obs.headers["DEC_OBJ"]
        if not results:
            stars,url=field(spec["tic"],ra,dec)
        epoch=Time(2457000+np.nanmedian(obs.time),format="jd",scale="tdb").jyear
        rr=np.array([float(s["ra"]) for s in stars])
        dd=np.array([float(s["dec"]) for s in stars])
        rr+=(epoch-2016)*np.array([float(s["pmra"] or 0) for s in stars])/(3.6e6*np.cos(np.deg2rad(dd)))
        dd+=(epoch-2016)*np.array([float(s["pmdec"] or 0) for s in stars])/3.6e6
        dist=3600*np.hypot((rr-ra)*np.cos(np.deg2rad(dec)),dd-dec)
        target=int(np.argmin(dist))
        mag=float(stars[target]["phot_g_mean_mag"])
        with fits.open(CACHE/spec["product"]) as hdus:
            hdu=hdus["APERTURE"]
            halo=maximum_filter((hdu.data&2)!=0,size=3,mode="constant")
            x,y=WCS(hdu.header).celestial.world_to_pixel_values(rr,dd)
        nearby=[]
        for i,s in enumerate(stars):
            if i==target or not(-.5<=x[i]<halo.shape[1]-.5 and -.5<=y[i]<halo.shape[0]-.5):
                continue
            if halo[round(y[i]),round(x[i])] and float(s["phot_g_mean_mag"])-mag<=4:
                nearby.append(s["source_id"])
        crowd=obs.headers["CROWDSAP"]
        results.append(dict(sector=spec["sector"],gaia_url=url,crowdsap=crowd,
                            target=stars[target]["source_id"],offset_arcsec=dist[target],
                            bright_neighbors=nearby,sha256=meta["sha256"],
                            passes=bool(crowd>=.95 and dist[target]<=5 and not nearby)))
    return results


def main():
    fields="hostname,pl_name,tic_id,default_flag,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_trandur,pl_tsystemref,pl_refname"
    names=",".join(f"'{h}'" for h in POOL)
    query=f"SELECT {fields} FROM ps WHERE tran_flag=1 AND hostname IN ({names})"
    body,url=tap(query)
    write_bytes(BASE/"catalogue.csv",body)
    rows=read_csv(body)
    old={int(s["tic"]) for s in read(PAST/"manifest.json")["hosts"]+read(Path("experiments/phase6/search.json"))}
    old.update(int(m[1]) for p in Path("data").rglob("*.fits")
               if CACHE not in p.parents and (m:=re.search(r"-s\d{4}-(\d{16})-",p.name)))
    roster=[]
    for host in POOL:
        matches=[r for r in rows if r["hostname"]==host]
        tics={int(r["tic_id"].split()[-1]) for r in matches if r["tic_id"]}
        c=select_clocks(matches)
        roster.append(dict(host=host,tic=next(iter(tics)) if len(tics)==1 else None,companions=c,
                           status="metadata eligible" if len(tics)==1 and not tics&old and len(c)>=2 else
                                  "prior use, ambiguous identity, or incomplete multi-planet clocks"))
    def inventory(h):
        if h["status"]=="metadata eligible":
            h["products"]=products(h["tic"])
        return h
    with ThreadPoolExecutor(4) as pool:
        roster=list(pool.map(inventory,roster))
    chosen=[]
    for h in roster:
        if "products" not in h:
            continue
        if len(h["products"])<4:
            h["status"]="fewer than four sectors"
        elif len(chosen)>=4:
            h["status"]="cohort cap reached"
        else:
            h["isolation"]=screen(h["products"][:2])
            h["status"]="selected" if all(r["passes"] for r in h["isolation"]) else "isolation screen failed"
            if h["status"]=="selected":
                chosen.append(h["host"])
        print(h["host"],h["status"],flush=True)
    write_json(BASE/"cohort.json",dict(catalogue_url=url,query=query,selected=chosen,hosts=roster))


if __name__=="__main__":
    main()
