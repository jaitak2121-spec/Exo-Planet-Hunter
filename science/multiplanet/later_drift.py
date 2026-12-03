"""Replay the frozen repeat, then change only its clock on identical samples."""
import numpy as np

from science.benchmark.run import preprocess, write_table
from science.data_access.tess import fetch
from science.detection.bls import phase_days
from science.multiplanet.acquire import BASE, OUT
from science.multiplanet.later_sectors import CACHE, MANIFEST, RESULT, read
from science.multiplanet.search import companion_windows, subset
from science.storage import digest, write_json
from science.vetting.drift import compare_clock, measure
from science.vetting.phase4 import CONF

DEST = OUT / "later-drift"


def main():
    specs = {s["tic"]: s for s in read(BASE/"search.json")}
    refs = read(BASE/"withheld.json")
    saved = {r["product"]: r for r in read(RESULT/"measurements.json")}
    details, summary = [], []
    for host in read(MANIFEST)["hosts"]:
        tic = host["tic"]
        folder = OUT/str(tic)
        if digest(folder/"blind.json") != host["discovery_digest"]:
            raise ValueError("Discovery record changed")
        k = read(folder/"blind.json")["runs"]["masked"]["peak"]
        p, t, width = k["period_days"], k["epoch_btjd"], k["duration_hours"]/24
        ref = refs[host["host"]]
        rp, rt = ref["period"], ref["epoch"]
        with np.load(folder/"series.npz") as arr:
            mid = np.median(arr["time"])
        for product in host["products"]:
            frozen = saved[product["product"]]
            obs, meta = fetch(product, CACHE, offline=True)
            if meta["sha256"] != frozen["sha256"]:
                raise ValueError("Repeat FITS changed")
            lc, _ = preprocess(obs, CONF, "reflect")
            keep, _, _ = companion_windows(lc.time, specs[tic])
            lc = subset(lc, keep)
            if len(lc.time) != frozen["retained"]:
                raise ValueError("Companion mask changed")
            later = np.median(lc.time)
            anchor, n, shift = compare_clock(p, t, rp, mid, later)
            wrapped = float(phase_days(shift, rp, 0))
            clocks = {label: measure(lc, period, epoch, width) for label, period, epoch in
                      [("frozen", p, t), ("period_only", rp, anchor), ("published", rp, rt)]}
            check = clocks["frozen"]
            if list(zip(check["cycles"], check["depths_ppm"])) != [(c,v*1e6) for c,v in frozen["cycle_depths"]]:
                raise ValueError("Frozen event measurements changed")
            row = dict(host=host["host"], sector=product["sector"], primary=frozen["primary"],
                       cycles=n, width_minutes=width*1440, shift_minutes=shift*1440,
                       wrapped_minutes=wrapped*1440,
                       reference_timing_scale_minutes=1440*(ref["epoch_error"]+abs(round((later-rt)/rp))*ref["period_error"]),
                       supports_drift=bool(not check["passes"] and abs(wrapped)>=width/2 and
                                           clocks["period_only"]["passes"] and clocks["published"]["passes"]))
            details.append(dict(**row, input_sha256=meta["sha256"], reference=ref, clocks=clocks))
            for label, values in clocks.items():
                for key in ("count","median_ppm","contrast","passes"):
                    row[f"{label}_{key}"] = values[key]
            summary.append(row)
    write_json(DEST/"measurements.json", details)
    write_table(DEST/"summary.csv", summary)


if __name__=="__main__":
    main()
