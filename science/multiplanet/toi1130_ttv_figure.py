"""Plot timing offsets and event depths from identical jointly covered cycles."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi1130_ttv import DEST, read


def main():
    data=read(DEST/"results.json")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
    for i,row in enumerate(data["sectors"]):
        s=row["sector"]
        events=[r for r in data["events"] if r["sector"]==s]
        x=i+np.linspace(-.16,.16,len(events))
        y=[r["event_minus_clock_minutes"]["mean"] for r in events]
        ax.scatter(x,y,color="#176d78",marker="o" if s<=67 else "D")
    ax.axhline(0,color=".55",lw=.8)
    ax.set(xticks=range(4),xticklabels=["27","67","94","104"],xlabel="TESS sector",ylabel="Event minus mean linear center (min)",
           title="Measured centers (●) and forecasts (◆)")
    for j,(key,label,color) in enumerate([("mean","Mean linear clock","#b78653"),("joint","Frozen joint BLS","#8196a2"),("event","Event-specific time","#176d78")]):
        vals=[r["common"][key]["median_ppm"] for r in data["sectors"]]
        bx.bar(np.arange(4)+(j-1)*.25,vals,width=.23,color=color,label=label)
    bx.axhline(0,color=".55",lw=.8)
    bx.set(xticks=range(4),xticklabels=[f'{r["sector"]} (n={len(r["common_cycles"])})' for r in data["sectors"]],
           xlabel="Sector (common cycles)",ylabel="Median dimming (ppm)",title="Same cycles, different timing windows")
    bx.legend(fontsize=8)
    fig.savefig(DEST/"comparison.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
