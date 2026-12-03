"""Test the frozen TOI-1749 clocks on all additional compatible public sectors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from science.data_access.tess import fetch
from science.multiplanet.toi2096_repeat import discover, measure, read

INVENTORY = Path("experiments/phase6/toi1749-repeat/inventory.json")
CACHE = Path("data/phase6-toi1749-repeat")
FIT = Path("reports/phase6/capped-mask/TOI-1749/fit.json")
OUT = Path("reports/phase6/toi1749-repeat")
FIT_HASH = "8216fdb0660d22ccc81496c7ea94deacb70ba3ba65c9a874ef39241cfd468a45"


def download(product):
    fetch(product, CACHE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["discover", "download", "replay"])
    stage = parser.parse_args().stage
    if stage == "discover":
        discover(233602827, (14, 15, 16, 86), INVENTORY)
    elif stage == "download":
        products = [p for p in read(INVENTORY)["products"] if p["sector"]>16 and p["sector"]!=86]
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(download, products))
    else:
        measure(True, host="TOI-1749", fit_path=FIT, fit_hash=FIT_HASH,
                inventory=INVENTORY, cache=CACHE, output=OUT)
