"""Acquire public TESS pixel products and their bracketing PRF calibrations."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

from science.multiplanet import toi2096_pixel_sources as pixel_sources
from science.multiplanet import toi2096_prf_sources as prf_sources
from science.multiplanet.toi2096_repeat import INVENTORY, read
from science.storage import write_json

BASE = Path("experiments/phase6/toi2096-prf-five")
SECTORS = (40, 41, 47)
BRACKETS = (
    (40, 4, 4, (1536, 2048), (557, 1069)),
    (41, 4, 3, (1536, 2048), (45, 557)),
    (47, 3, 2, (1, 513), (45, 557)),
)


def calibrations():
    jobs = [(sector, camera, ccd, row, col)
            for sector, camera, ccd, rows, cols in BRACKETS
            for row, col in product(rows, cols)]
    with ThreadPoolExecutor(4) as pool:
        write_json(BASE/"calibrations.json", list(pool.map(prf_sources.acquire, jobs)))


if __name__ == "__main__":
    calibrations()
    specs = [s for s in read(INVENTORY)["products"] if s["sector"] in SECTORS]
    with ThreadPoolExecutor(3) as pool:
        write_json(BASE/"pixels.json", list(pool.map(pixel_sources.acquire, specs)))
