"""Cache public repeat photometry, target pixels and Gaia DR3 cone searches."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from science.data_access.tess import fetch
from science.storage import digest, get_public, utc_now, write_bytes, write_json

CACHE = Path("data/phase4")
OUT = Path("reports/phase4/followup")
GAIA = "https://irsa.ipac.caltech.edu/TAP/sync"


def tasks():
    peaks = {r["tic"]: r for r in json.loads(Path("reports/phase4/candidates.json").read_text())}
    for row in json.loads(Path("experiments/phase4/followup.json").read_text()):
        r = peaks[row["tic"]]
        product = r["source"].split("/")[-1]
        headers = json.loads((Path("data/phase3") / (product + ".json")).read_text())["fits_headers"]
        ra, dec = headers["RA_OBJ"], headers["DEC_OBJ"]
        query = (f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaia_dr3_source "
                 f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.016666666666667)) "
                 "ORDER BY source_id")
        yield r["tic"], "gaia", f'{r["tic"]}.csv', GAIA, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
        if row["repeat_product"]:
            yield r["tic"], "repeat", row["repeat_product"], None, None
        if row["pixel"]:
            yield r["tic"], "pixel", product.replace("_lc.", "_tp."), r["source"].replace("_lc.", "_tp."), None


def acquire(job):
    tic, kind, name, url, params = job
    path = CACHE / name
    record = dict(tic=tic, kind=kind, product=name)
    try:
        if kind == "repeat":
            sector = int(name.split("-")[1][1:])
            _, meta = fetch(dict(product=name, tic=tic, sector=sector, cadence_seconds=120), CACHE)
        else:
            sidecar = CACHE / (name + ".json")
            if not sidecar.exists():
                content, resolved = get_public(url, params=params, limit=256*1024**2)
                if kind == "pixel" and not content.startswith(b"SIMPLE"):
                    raise ValueError("Expected FITS")
                if kind == "gaia" and b"source_id" not in content.splitlines()[0]:
                    raise ValueError("Expected Gaia CSV")
                write_bytes(path, content)
                write_json(sidecar, dict(source_url=resolved, sha256=digest(path), retrieved_at_utc=utc_now()))
            meta = json.loads(sidecar.read_text())
            if meta["sha256"] != digest(path):
                raise ValueError("Cache digest mismatch")
        record.update(meta)
    except Exception as exc:
        record.update(error=str(exc))
    print(tic, kind, "failed" if "error" in record else "cached", flush=True)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--kind", choices=["gaia","repeat","pixel"], required=True)
    kind = parser.parse_args().kind
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(acquire, (job for job in tasks() if job[1] == kind)))
    write_json(OUT / (kind + "-sources.json"), rows)
