"""Reproduce archived peaks and measure event-local diagnostics."""
import json
import tomllib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.signal import find_peaks

from science.data_access.tess import fetch
from science.detection.bls import phase_days, search
from science.benchmark.run import preprocess
from science.storage import write_json

OUT = Path("reports/phase4")
BASE = Path("reports/phase3")
CONF = tomllib.loads(Path("configs/phase3.toml").read_text())


def events(t, y, period, epoch, width):
    phase = phase_days(t, period, epoch)
    cycles = np.rint((t-epoch)/period)
    rows = []
    for cycle in np.unique(cycles[np.isfinite(cycles)]):
        delta = np.abs(phase)
        valid = (cycles == cycle) & np.isfinite(y)
        inside = valid & (delta < width/2)
        before = valid & (phase < -width*.65) & (phase > -min(2*width,period/2))
        after = valid & (phase > width*.65) & (phase < min(2*width,period/2))
        if min(inside.sum(), before.sum(), after.sum()) < 5:
            continue
        continuum = (np.median(y[before])+np.median(y[after]))/2
        rows.append((int(cycle),float(continuum-np.median(y[inside]))))
    return rows


def contrast(a,b=None):
    groups = [np.asarray(a)] if b is None else [np.asarray(a),np.asarray(b)]
    if min(map(len,groups)) < 3:
        return None
    # Asymptotic standard error of the median for independent normal event depths.
    error = np.sqrt(sum((1.2533*np.std(g,ddof=1))**2/len(g) for g in groups))
    difference = np.median(groups[0]) - (np.median(groups[1]) if b is not None else 0)
    return float(difference/error) if error>0 else None


def median(values):
    return float(np.median(values)) if len(values) else None


def vet(target,ref):
    obs,meta = fetch(target,Path("data/phase3"),offline=True)
    lc,_ = preprocess(obs,CONF,"reflect")
    peak,scan = search(lc,CONF["search"])
    period,epoch,width = peak["period_days"],peak["epoch_btjd"],peak["duration_hours"]/24
    assert np.isclose(period,ref["period_days"],atol=1e-10,rtol=0)
    primary = events(lc.time,lc.flux,period,epoch,width)
    secondary = events(lc.time,lc.flux,period,epoch+period/2,width)
    depths = [v for _,v in primary]
    odd = [v for c,v in primary if c%2]
    even = [v for c,v in primary if not c%2]
    sap,_ = preprocess(obs,{**CONF,"preprocessing":{**CONF["preprocessing"],"flux":"SAP_FLUX"}},"reflect")
    sap_events=dict(events(sap.time,sap.flux,period,epoch,width))
    paired=[(v,sap_events[c]) for c,v in primary if c in sap_events]
    phase=phase_days(lc.time,period,epoch)
    def median_band(a,b):
        return median(lc.flux[(abs(phase)>=a*width)&(abs(phase)<b*width)])
    core, wing, baseline = median_band(0,.2),median_band(.30,.49),median_band(.7,1.5)
    shape=(baseline-wing)/(baseline-core) if None not in (core,wing,baseline) and baseline>core else None
    idx,_=find_peaks(scan["power"])
    aliases=[{"period":float(scan["period_days"][i]),"relative_power":float(scan["power"][i]/max(scan["power"]))}
             for i in sorted(idx,key=lambda i:scan["power"][i],reverse=True)[:5]]
    harmonics={}
    for factor in (.5,2):
        mask=abs(scan["period_days"]/(factor*period)-1)<=.005
        harmonics[str(factor)]=float(max(scan["power"][mask])/max(scan["power"])) if mask.any() else None
    with fits.open(Path("data/phase3")/target["product"]) as hdus:
        table=hdus[1].data
        good=(table["QUALITY"]==0)&np.isfinite(table["TIME"])
        shifts={col:median([v for _,v in events(table["TIME"][good],table[col][good],period,epoch,width)])
                for col in ("MOM_CENTR1","MOM_CENTR2")}
    oe=contrast(odd,even)
    sec=contrast([v for _,v in secondary])
    warnings=[]
    if oe is not None and abs(oe)>=3: warnings.append("odd-even asymmetry")
    if sec is not None and sec>=3: warnings.append("phase-half dimming")
    control=target["role"]=="catalogue_control"
    outcome=("catalogue-assisted FP rejection" if ref.get("published_disposition")=="FP" and ref.get("direct_period_match") and ref.get("threshold_crossing")
             else "inconclusive control peak" if control else ref["outcome"])
    record=dict(target=target["name"],tic=target["tic"],sector=target["sector"],sha256=meta["sha256"],source=meta["source_url"],
                period_days=period,epoch_btjd=epoch,duration_hours=width*24,classification=outcome,
                catalogue_disposition=ref.get("published_disposition","confirmed planet"),reference_period_days=ref.get("reference_period_days"),
                reference_epoch_error_minutes=ref.get("epoch_error_minutes"),threshold_crossing=ref["threshold_crossing"],
                primary_events=primary,odd_even_z=oe,odd_events=len(odd),even_events=len(even),secondary_z=sec,
                secondary_events=len(secondary),secondary_depth_fraction=median([v for _,v in secondary]),
                first_half_depth=median(depths[:len(depths)//2]),second_half_depth=median(depths[len(depths)//2:]),
                sap_depth=median([s for _,s in paired]),pdcsap_depth=median([v for v,_ in paired]),paired_events=len(paired),
                wing_to_core_depth=shape,centroid_out_minus_in_pixels=shifts,crowdsap=obs.headers.get("CROWDSAP"),
                trend_p95_minus_p05=float(np.ptp(np.percentile(lc.trend,[5,95]))),competing_peaks=aliases,
                half_double_relative_power=harmonics,flags=warnings)
    folder=OUT/"dossiers"/str(target["tic"])
    folder.mkdir(parents=True,exist_ok=True)
    write_json(folder/"measurements.json",record)
    fig,axes=plt.subplots(3,1,figsize=(8,7),layout="constrained")
    axes[0].scatter(obs.time,obs.photometry["SAP_FLUX"],s=.4)
    axes[0].set(xlabel="Time (BTJD)",ylabel="SAP flux (electrons/s)",title=target["name"])
    axes[1].plot(scan["period_days"],scan["power"],linewidth=.6)
    axes[1].set(xlabel="Trial period (days)",ylabel="BLS log likelihood gain")
    axes[2].scatter(phase*24,lc.flux,s=.6,alpha=.45)
    axes[2].set(xlim=(-width*48,width*48),xlabel="Hours from fitted transit center",ylabel="Detrended relative flux")
    fig.savefig(folder/"observations.png",dpi=130)
    plt.close(fig)
    def fmt(x): return "Insufficient data" if x is None else f"{x:.5g}"
    (folder/"README.md").write_text(f"""# {target['name']} · TIC {target['tic']}

Sector {target['sector']} · {outcome}. The reference object has disposition {record['catalogue_disposition']}. The strongest blind peak has period {period:.7f} days. Reference period in days is {fmt(record['reference_period_days'])}.

![Observed photometry, periodogram and fold](observations.png)

| Diagnostic | Evidence |
| --- | --- |
| Odd–even depth contrast | {fmt(oe)} approximate standard errors across {len(odd)} odd and {len(even)} even events |
| Secondary depth at phase 0.5 | {fmt(record['secondary_depth_fraction'])} relative flux, score {fmt(sec)} |
| Shape | Wing-to-core depth ratio {fmt(shape)} |
| Temporal consistency | First and second half of usable events have median depths {fmt(record['first_half_depth'])} and {fmt(record['second_half_depth'])} |
| SAP and PDCSAP | {fmt(record['sap_depth'])} and {fmt(record['pdcsap_depth'])} relative depth across {len(paired)} matched events |
| Stellar/instrumental trend | 5th–95th percentile span {fmt(record['trend_p95_minus_p05'])} relative flux |
| Aperture crowding | SPOC target flux fraction {fmt(record['crowdsap'])} |
| Centroid | Out-of-transit minus in-transit shifts {fmt(shifts['MOM_CENTR1'])}, {fmt(shifts['MOM_CENTR2'])} pixels |
| Harmonics | Relative BLS powers at half and double period {fmt(harmonics['0.5'])}, {fmt(harmonics['2'])} |

Photometric flags: {', '.join(warnings) or 'none triggered'}. One cached sector supports the temporal split. Additional sectors, resolved neighbour identification, and difference images have insufficient data in this run. Centroid offsets and crowding alone cannot identify an eclipsing source. Secondary testing assumes phase 0.5. Review [diagnostic definitions](../../VETTING.md) and [measurements with source and checksum](measurements.json).
""")
    return record


def main():
    refs=json.loads((BASE/"catalogue/observations.json").read_text())+json.loads((BASE/"supplemental/observations.json").read_text())
    refs={r["tic"]:r for r in refs if r["method"]=="reflect"}
    targets=json.loads(Path("experiments/phase3/targets.json").read_text())
    rows=[vet(t,refs[t["tic"]]) for t in targets if t["role"] in ("confirmed","catalogue_control")]
    write_json(OUT/"candidates.json",rows)
    print(pd.Series([r["classification"] for r in rows]).value_counts())

if __name__=="__main__": main()
