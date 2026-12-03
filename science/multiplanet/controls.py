"""Replay the unmodified null-companion BLS arm on six labelled TOI controls."""
import json
from pathlib import Path

from science.benchmark.run import preprocess
from science.multiplanet.acquire import OUT, observation
from science.multiplanet.search import bls
from science.storage import write_json
from science.vetting.phase4 import CONF


def main():
    targets=json.loads(Path("experiments/phase3/targets.json").read_text())
    dossier={r["tic"]:r for r in json.loads(Path("reports/phase4/candidates.json").read_text())}
    rows=[]
    for s in targets:
        if s["role"]!="catalogue_control":
            continue
        obs,meta=observation(s)
        lc,_=preprocess(obs,CONF,"reflect")
        k,_,_=bls(lc)
        ref=dossier[s["tic"]]
        assert k["period_days"]==ref["period_days"]
        passed=k["score"]>=7 and k["passes_event_coverage"]
        rows.append(dict(name=s["name"],tic=s["tic"],sha256=meta["sha256"],period=k["period_days"],
                    score=k["score"],crossing=passed,matched_labelled_period=passed and abs(k["period_days"]/ref["reference_period_days"]-1)<=.005))
    write_json(OUT/"controls.json",rows)


if __name__=="__main__":
    main()
