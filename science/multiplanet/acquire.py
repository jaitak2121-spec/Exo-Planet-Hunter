import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from science.data_access.tess import fetch
from science.storage import write_json

BASE=Path("experiments/phase6")
OUT=Path("reports/phase6")


def observation(spec,offline=True):
    for root in map(Path,("data/phase3","data/phase4","data/phase6")):
        if (root/spec["product"]).exists():
            return fetch(spec,root,offline=True)
    return fetch(spec,Path("data/phase6"),offline=offline)


def acquire(spec):
    try:
        _,meta=observation(spec,False)
        return dict(product=spec["product"],sha256=meta["sha256"],url=meta["source_url"])
    except Exception as exc:
        return dict(product=spec["product"],error=str(exc))


if __name__=="__main__":
    specs=json.loads((BASE/"search.json").read_text())
    with ThreadPoolExecutor(4) as pool:
        write_json(OUT/"receipts.json",list(pool.map(acquire,[p for s in specs for p in s["products"]])))
