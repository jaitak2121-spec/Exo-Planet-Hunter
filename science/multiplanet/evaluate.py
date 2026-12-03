"""Join archived peaks to external ephemerides after the discovery runs."""
import json

import numpy as np

from science.benchmark.metrics import match_peak
from science.benchmark.run import preprocess
from science.detection.bls import phase_days
from science.multiplanet.acquire import BASE, OUT, observation
from science.multiplanet.search import companion_windows, subset
from science.storage import digest, write_json
from science.vetting.phase4 import CONF, contrast, events


def main():
    truth=json.loads((BASE/"withheld.json").read_text())
    rows=[]
    for spec in json.loads((BASE/"search.json").read_text()):
        folder=OUT/str(spec["tic"])
        path=folder/"blind.json"
        record=json.loads(path.read_text())
        ref=truth[spec["host"]]
        repeat=None
        if len(spec["products"])>1:
            obs,_=observation(spec["products"][1])
            repeat,_=preprocess(obs,CONF,"reflect")
        if not record["runs"]:
            rows.append(dict(host=spec["host"],split=spec["split"],arm="all",outcome=record["status"]))
            continue
        with np.load(folder/"series.npz") as arrays:
            for arm,res in record["runs"].items():
                row=dict(host=spec["host"],split=spec["split"],arm=arm,blind_digest=digest(path))
                rows.append(row)
                if "error" in res:
                    row.update(outcome="method failed",error=res["error"])
                    continue
                peak=res["peak"]
                p,t,d=peak["period_days"],peak["epoch_btjd"],peak["duration_hours"]/24
                full=arrays["time"]
                used=full[arrays[arm+"_index"]]
                if ref:
                    width=ref["hours"]/24
                    # TLS is assessed for geometric agreement only.
                    m=match_peak(used,{**peak,"score":peak.get("score",7)},ref["period"],ref["epoch"],width,CONF["search"],CONF["evaluation"])
                    row.update(m)
                    if arm=="tls" and m["outcome"]=="recovered":
                        row["outcome"]="TLS geometric match"
                    def inside(time):
                        return np.count_nonzero(abs(phase_days(time,ref["period"],ref["epoch"]))<=width/2)
                    row["target_cadences_lost"]=int(inside(full)-inside(used))
                    row["target_cadences_before"]=int(inside(full))
                else:
                    row.update(outcome="reference unavailable")
                if repeat is not None:
                    later=repeat
                    if arm in ("biweight","masked","tls"):
                        if arm=="biweight":
                            later,_=preprocess(obs,CONF,"biweight")
                        later=subset(later,companion_windows(later.time,spec)[0])
                    # All comparisons use native later photometry; subtraction and iterative
                    # peaks use an independent raw-flux repeat screen.
                    depths=[v for _,v in events(later.time,later.flux,p,t,d)]
                    z=contrast(depths)
                    n=round((np.median(later.time)-np.median(full))/p)
                    row.update(repeat_count=len(depths),repeat_contrast=z,repeat_support=z is not None and z>=3,
                               repeat_median_ppm=float(np.median(depths)*1e6) if depths else None,
                               grid_drift_minutes=abs(n)*peak["grid_step_days"]*1440 if "grid_step_days" in peak else None)
    write_json(OUT/"evaluation.json",rows)


if __name__=="__main__":
    main()
