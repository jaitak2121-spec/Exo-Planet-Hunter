"""Audit receipts and compare scientific replay output, excluding machine runtimes."""
import argparse
import json
from pathlib import Path

import numpy as np

from science.multiplanet.acquire import BASE, OUT, observation
from science.storage import digest


def read(path):
    return json.loads(path.read_text())


def scientific(record):
    return {k:({a:{field:value for field,value in result.items() if field!="seconds"}
               for a,result in v.items()} if k=="runs" else v)
            for k,v in record.items() if k!="preprocessing_seconds"}


def main(reference):
    assert digest(BASE/"ps.csv")==read(BASE/"snapshot.json")["sha256"]
    receipts={r["product"]:r for r in read(OUT/"receipts.json")}
    scores=read(OUT/"evaluation.json")
    for spec in read(BASE/"search.json"):
        for product in spec["products"]:
            _,meta=observation(product)
            assert meta["sha256"]==receipts[product["product"]]["sha256"]
        folder=OUT/str(spec["tic"])
        path=folder/"blind.json"
        for row in scores:
            if row["host"]==spec["host"] and "blind_digest" in row:
                assert row["blind_digest"]==digest(path)
        if reference:
            archived=reference/folder.name
            assert scientific(read(path))==scientific(read(archived/"blind.json"))
            if spec["products"]:
                with np.load(folder/"series.npz") as a,np.load(archived/"series.npz") as b:
                    assert set(a.files)==set(b.files)
                    for key in a.files:
                        np.testing.assert_array_equal(a[key],b[key])
                assert read(folder/"injections.json")==read(archived/"injections.json")
    if reference:
        for name in ("evaluation.json","controls.json","summary.json"):
            current,old=read(OUT/name),read(reference/name)
            if name=="evaluation.json":
                for row in current+old:
                    row.pop("blind_digest",None)
            assert current==old,name
    print("Input digests and score lineage verified." if not reference else "Scientific replay matched archived peaks, arrays, injections, control and evaluation outcomes.")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--reference",type=Path)
    main(parser.parse_args().reference)
