"""Write compact numerical summaries and a measured, host-paired figure."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from science.benchmark.run import write_table
from science.multiplanet.acquire import BASE,OUT
from science.storage import write_json


def read(path):
    return json.loads(path.read_text())


def summarize():
    rows=read(OUT/"evaluation.json")
    specs=read(BASE/"search.json")
    trials=[r for p in sorted(OUT.glob("*/injections.json")) for r in read(p)]
    write_table(OUT/"trials.csv",trials)
    write_table(OUT/"evaluation.csv",rows)
    per=[]
    for s in specs:
        host=s["host"]
        h=[r for r in trials if r["host"]==host]
        for arm in ("blind","masked"):
            armrows=[r for r in h if r["arm"]==arm]
            per.append(dict(host=host,split=s["split"],arm=arm,n=len(armrows),
                recovered=sum(r["outcome"]=="recovered" and r["control_outcome"]!="recovered" for r in armrows),
                control_matches=sum(r["control_outcome"]=="recovered" for r in armrows),
                lost_samples=sum(r["removed_injected_samples"] for r in armrows)))
    write_table(OUT/"per-host.csv",per)
    new=[s["host"] for s in specs if s["split"]=="evaluation"]
    measured=[s for s in new if any(r["host"]==s for r in trials)]
    def rate(host,arm):
        r=next(v for v in per if v["host"]==host and v["arm"]==arm)
        return r["recovered"]/r["n"]
    diffs=np.array([rate(s,"masked")-rate(s,"blind") for s in measured])
    rng=np.random.default_rng(602)
    draws=rng.choice(diffs,(10000,len(diffs))).mean(axis=1)
    summary=dict(evaluation_hosts=new,observed_hosts=measured,
                 injection_gain=float(diffs.mean()),gain_interval=np.quantile(draws,[.025,.975]).tolist(),
                 gate_hosts=[r["host"] for r in rows if r["split"]=="evaluation" and r["arm"]=="masked"
                             and r["outcome"]=="recovered" and r.get("repeat_support")])
    methods={}
    for arm in ("blind","masked","subtracted","biweight","tls"):
        sample=[r for r in rows if r["split"]=="evaluation" and r["arm"]==arm]
        methods[arm]=sum(r["outcome"] in ("recovered","TLS geometric match") for r in sample)
    summary["methods"]=methods
    summary["iterative_any"]=sum(any(r["host"]==h and r["arm"] in ("blind","iteration2","iteration3") and r["outcome"]=="recovered" for r in rows) for h in new)
    summary["unmatched_crossings"]={}
    for arm in ("blind","masked","subtracted","biweight"):
        known=other=unassessed=0
        for s in specs:
            if s["host"] not in new:
                continue
            k=read(OUT/str(s["tic"])/"blind.json")["runs"].get(arm,{}).get("peak")
            if not k or not k["passes_event_coverage"] or k["score"]<7:
                continue
            ev=next(r for r in rows if r["host"]==s["host"] and r["arm"]==arm)
            if ev["outcome"]=="recovered" or any(abs(k["period_days"]/c["period"]-1)<=.005 for c in s["companions"]):
                known+=1
            elif s["missing_clocks"] or ev["outcome"]=="reference unavailable":
                unassessed+=1
            else:
                other+=1
        summary["unmatched_crossings"][arm]=dict(reference_recovery_or_companion_period=known,unmatched=other,incomplete_catalogue=unassessed)
    write_json(OUT/"summary.json",summary)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.6),layout="constrained")
    labels=["Blind","Masked","Subtract","Biweight","TLS*"]
    bars=ax.bar(labels,methods.values(),color=["#477487","#1e8064","#477487","#477487","#87699c"])
    ax.bar_label(bars,fmt="%d/8");ax.set_ylim(0,8);ax.set_ylabel("Evaluation systems");ax.tick_params(axis="x",rotation=22)
    ax.set_title("Designated target recovered")
    for i,h in enumerate(measured):
        bx.plot([rate(h,"blind"),rate(h,"masked")],[i,i],color="#777777")
        bx.scatter(rate(h,"blind"),i,color="#477487",marker="o",label="Blind" if i==0 else None)
        bx.scatter(rate(h,"masked"),i,color="#cc771c",marker="x",label="Masked" if i==0 else None)
    bx.set(yticks=range(len(measured)),yticklabels=measured,xlim=(-.08,1.08),xlabel="Fraction recovered (4 injections per host)",title="Paired synthetic-signal recovery")
    bx.legend(loc="best",fontsize=8)
    fig.suptitle("Phase 6 · held-out systems",fontsize=14)
    fig.supxlabel("*TLS counts geometric matches. Of eight hosts, one lacked a product and one a verified reference clock.",fontsize=9)
    fig.savefig(OUT/"benchmark.png",dpi=190);plt.close(fig)


if __name__=="__main__":
    summarize()
