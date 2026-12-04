"""Retrieve two fixed TESS target-pixel files and the Gaia comparison field."""
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from science.data_access.tess import product_url
from science.multiplanet import toi2096_repeat as source
from science.storage import digest, get_public, write_bytes, write_json
from science.vetting.acquire_followup import GAIA

BASE = Path("experiments/phase6/toi2096-pixels")
CACHE = Path("data/phase6-toi2096-pixels")
OUT = Path("reports/phase6/toi2096-pixels")
QUERY = ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia_dr3_source "
         "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',151.619127342946,74.827534125688,0.066666666667)) "
         "ORDER BY phot_g_mean_mag")


def acquire(spec):
    url = product_url(spec["tic"],spec["sector"],spec["product"]).replace("_lc.fits","_tp.fits")
    url = url.replace("https://archive.stsci.edu/missions/tess/", "https://stpubdata.s3.amazonaws.com/tess/public/")
    path = CACHE / url.split("/")[-1]
    if not path.exists():
        body, _ = get_public(url, limit=256*1024**2)
        if not body.startswith(b"SIMPLE"):
            raise ValueError("Unexpected target pixel response")
        write_bytes(path, body)
    return dict(sector=spec["sector"], url=url, product=path.name, sha256=digest(path))


def main():
    specs = [s for s in source.read(source.INVENTORY)["products"] if s["sector"] in (53,60)]
    with ThreadPoolExecutor(2) as pool:
        products = list(pool.map(acquire,specs))
    body, url = get_public(GAIA,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=QUERY),limit=1024**2)
    if b"source_id" not in body.splitlines()[0]:
        raise ValueError("Unexpected catalogue response")
    receipt = dict(products=products,gaia_url=url,gaia_query=QUERY,gaia_sha256=sha256(body).hexdigest())
    path = BASE/"sources.json"
    if path.exists() and source.read(path)!=receipt:
        raise ValueError("Input versions differ from frozen receipt")
    write_bytes(BASE/"gaia.csv",body)
    write_json(path,receipt)


if __name__=="__main__":
    main()
