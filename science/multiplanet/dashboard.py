"""Build a self-contained research interface with measured display samples."""
import json
from pathlib import Path

import numpy as np

from science.multiplanet.acquire import BASE,OUT


def read(path):
    return json.loads(path.read_text())


def build():
    evaluation=read(OUT/"evaluation.json")
    hosts=[]
    for spec in read(BASE/"search.json"):
        host=spec["host"]
        folder=OUT/str(spec["tic"])
        record=read(folder/"blind.json")
        item=dict(host=host,tic=spec["tic"],split=spec["split"],missing=spec["missing_clocks"],data=None,
                  companions=[c["name"] for c in spec["companions"]],products=[p["sector"] for p in spec["products"]])
        hosts.append(item)
        if not record["runs"]:
            continue
        with np.load(folder/"series.npz") as a:
            # Select the actual extrema in each 20-cadence block; preserve flagged mask samples.
            ids=[]
            for start in range(0,len(a["time"]),20):
                end=min(start+20,len(a["time"]))
                idx=np.arange(start,end)
                ids.extend([idx[np.argmin(a["flux"][idx])],idx[np.argmax(a["flux"][idx])]])
                lost=idx[~a["keep"][idx]]
                if len(lost):
                    ids.append(lost[np.argmin(a["flux"][lost])])
            idx=np.unique(ids)
            curves={k:a[k][idx].round(6).tolist() for k in ("time","flux","residual","normalized")}
            curves["mask"]=(~a["keep"][idx]).tolist()
            arms={}
            for method,r in record["runs"].items():
                if "peak" not in r:
                    continue
                p,y=a[method+"_period"],a[method+"_power"]
                cuts=np.array_split(np.arange(len(p)),min(400,len(p)))
                j=[v[np.argmax(y[v])] for v in cuts]
                row=next(x for x in evaluation if x["host"]==host and x["arm"]==method)
                ids_used=a[method+"_index"]
                # Display medians of all cadences used, folded at the saved peak.
                k=r["peak"]
                tt=a["time"][ids_used]
                if method=="biweight":
                    from science.multiplanet.acquire import observation
                    from science.benchmark.run import preprocess
                    from science.vetting.phase4 import CONF
                    obs,_=observation(spec["products"][0])
                    ff=preprocess(obs,CONF,"biweight")[0].flux[ids_used]
                else:
                    ff=a["residual" if method=="subtracted" else "flux"][ids_used]
                phase=((tt-k["epoch_btjd"])/k["period_days"]+.5)%1-.5
                bins=np.minimum(119,((phase+.5)*120).astype(int))
                folded=[[float(np.median(phase[bins==b])),float(np.median(ff[bins==b]))] for b in np.unique(bins)]
                arms[method]=dict(folded=folded,period=p[j].round(6).tolist(),power=y[j].round(4).tolist(),
                   peak=r["peak"]["period_days"],depth=r["peak"]["depth_fraction"],outcome=row["outcome"],
                   offset=row.get("epoch_error_minutes"),overlap=row.get("matching_events"),
                   repeat=row.get("repeat_count"),contrast=row.get("repeat_contrast"))
        trials=read(folder/"injections.json")
        item["data"]=dict(curves=curves,arms=arms,removed=record["total"]-record["kept"],count=record["total"],
             trials=[[sum(r["outcome"]=="recovered" for r in trials if r["arm"]==arm and r["depth_ppm"]==depth)
                     for depth in (300,900)] for arm in ("blind","masked")])
    html=Path("research/template.html").read_text().replace("/*DATA*/null",json.dumps(hosts,separators=(",",":"),allow_nan=False))
    Path("research/index.html").write_text(html)


if __name__=="__main__":
    build()
