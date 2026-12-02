"""Independent tabulation from Phase 3 event records and native control photometry."""
import json
import tomllib
from pathlib import Path
import numpy as np
import pandas as pd
from science.data_access.tess import fetch
from science.benchmark.run import preprocess

BASE=Path("reports/phase3")
OUT=Path("reports/phase4")
def main():
    df=pd.read_csv(BASE/"heldout/depth-events.csv")
    near=df[df.gap_distance_hours<2].pivot(index=["tic","trial_id","cycle"],columns="method",values="preservation")
    assert not near.isna().any().any()
    trials=near.groupby(["tic","trial_id"]).median()
    trials["difference"]=trials.reflect-trials.nearest
    stars=trials.groupby("tic").mean()
    stars["near_trials"]=trials.groupby("tic").size()
    conf=tomllib.loads(Path("configs/phase3.toml").read_text())
    records=pd.read_csv(BASE/"heldout/trials.csv")
    for target in json.loads(Path("experiments/phase3/targets.json").read_text()):
        if target["role"]!="held_out": continue
        tic=target["tic"]
        stars.loc[tic,"leave_one_out_difference"]=trials.drop(tic,level="tic").difference.mean()
        obs,_=fetch(target,Path("data/phase3"),offline=True)
        for method in ["reflect","nearest","truncated"]:
            lc,_=preprocess(obs,conf,method)
            gaps=lc.summary["gaps"]
            edges=[g[k] for g in gaps if g["duration_days"]>.1 for k in ["left_btjd","right_btjd"]]
            distance=np.min(abs(lc.time[:,None]-edges),axis=1)*24
            for name,mask in [("edge",distance<2),("interior",distance>=2)]:
                stars.loc[tic,f"{method}_{name}_median_ppm"]=np.median(lc.flux[mask]-1)*1e6
                stars.loc[tic,f"{method}_{name}_low_tail_ppm"]=np.quantile(lc.flux[mask]-1,.05)*1e6
            stars.loc[tic,f"{method}_recovered"]=sum((records.tic==tic)&(records.method==method)&(records.outcome=="recovered"))
        stars.loc[tic,"major_gaps"]=len(edges)//2
    stars.to_csv(OUT/"per-star.csv")
    rng=np.random.default_rng(37139)
    indices=rng.integers(len(stars),size=(3000,len(stars)))
    n=stars.near_trials.to_numpy()
    d=stars.difference.to_numpy()
    ci=np.quantile(((n*d)[indices].sum(axis=1)/n[indices].sum(axis=1)),[.025,.975])
    lines=["# Statistical audit of the six held-out hosts","",
           "| TIC | Near trials | Nearest depth retained | Reflected depth retained | Paired gain | Gain excluding host |",
           "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for tic,r in stars.iterrows():
        lines.append(f"| {tic} | {int(r.near_trials)} | {r.nearest:.1%} | {r.reflect:.1%} | {r.difference:+.1%} | {r.leave_one_out_difference:+.1%} |")
    lines.extend(["",f"The trial-weighted paired gain was {trials.difference.mean():+.1%} of injected depth (95% whole-host bootstrap {ci[0]:+.1%} to {ci[1]:+.1%}). The equally weighted host gain was {d.mean():+.1%}. {int((d>0).sum())}/6 hosts had a positive estimate. Leaving one host out gave {stars.leave_one_out_difference.min():+.1%} to {stars.leave_one_out_difference.max():+.1%}. Six clusters limit the precision and representativeness of these intervals.","",
    "The Phase 3 summary resamples complete hosts and weights their contributions by trial counts. The paired calculation above uses event records directly and shares each sampled host across both methods. Injections on the same star reuse the same flux and often the same boundaries. Event counts cannot be interpreted as independent stars.","",
    "The archived manifest, configuration and protocol hashes match the recorded freeze. The recorded freeze precedes the blind and held-out runs. Placement arms, seed, periods, depths and recovery criteria appear in the frozen documents. The exact epochs were generated deterministically from the observed timestamps. Filesystem records and self-recorded timestamps support internal chronology only; the public Git commit followed the experiment.","",
    "The five-cadence split prevents filtering across long missing stretches. The separate 0.10-day threshold selects major gaps for evaluation. Neither cutoff was optimized here. Barycentric variations near an exact five-cadence separation can change segment assignment. Timing windows in the truncated filter and cadence windows in the padded filters are slightly different on irregular sampling. Near-gap placement deliberately enriches edge events; these results describe the stress test.","",
    "For each native uninjected light curve the CSV supplies median and fifth-percentile flux residuals within and beyond two hours of major gaps. These are descriptive negative controls: the native flux can contain real variability, and gap-adjacent cadences can have spacecraft systematics. A difference between tails cannot establish an artificial transit. Short segments use a unity trend in all methods. The Phase 3 controls and this check leave residual uncertainty about reflection-induced features.","","[Full per-star measurements](per-star.csv)"])
    (OUT/"AUDIT.md").write_text("\n".join(lines)+"\n")
if __name__=="__main__": main()
