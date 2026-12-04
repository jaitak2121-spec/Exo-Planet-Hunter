"""Retrieve the bracketing MAST instrument calibration products."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

from science.storage import digest, get_public, write_bytes, write_json

BASE = Path("experiments/phase6/toi2096-prf")
CACHE = Path("data/phase6-toi2096-prf")
ROOT = "https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004"


def acquire(job):
    sector, camera, ccd, row, col = job
    name = f"tess2019107181902-prf-{camera}-{ccd}-row{row:04d}-col{col:04d}.fits"
    url = f"{ROOT}/cam{camera}_ccd{ccd}/{name}"
    path = CACHE/name
    if not path.exists():
        content, _ = get_public(url, limit=1024**2)
        if not content.startswith(b"SIMPLE"):
            raise ValueError(f"Expected FITS from {url}")
        write_bytes(path, content)
    return dict(sector=sector, camera=camera, ccd=ccd, row=row, col=col,
                url=url, file=name, sha256=digest(path))


if __name__ == "__main__":
    jobs = [(sector,cam,ccd,y,x) for sector,cam,ccd,ys,xs in (
        (53,4,4,(1536,2048),(1580,2092)), (60,3,2,(1,513),(1069,1580)))
        for y,x in product(ys,xs)]
    with ThreadPoolExecutor(4) as pool:
        write_json(BASE/"calibrations.json",list(pool.map(acquire,jobs)))
