"""Pair the primary and long-baseline repeat outcomes by host."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from science.multiplanet.fresh import OUT, read


def main():
    rows=read(OUT/"evaluation.json")["rows"]
    hosts=list(dict.fromkeys(r["host"] for r in rows))
    matrix=np.zeros((len(hosts),4),dtype=int)
    labels={}
    for row in rows:
        y=hosts.index(row["host"])
        for n,arm in enumerate(("seed","refined")):
            x=(0 if row["role"]=="primary" else 2)+n
            m=row.get("measurements",{}).get(arm)
            if m:
                matrix[y,x]=1 if m["contrast"] is None else 3 if m["passes"] else 2
                labels[y,x]=str(m["count"])
    colors=["#e6e7e8","#ebc987","#b9cbdb","#238373"]
    fig,ax=plt.subplots(figsize=(8,5.6),layout="constrained")
    ax.imshow(matrix,aspect="auto",cmap=ListedColormap(colors),vmin=-.5,vmax=3.5,interpolation="nearest")
    for (y,x),label in labels.items():
        ax.text(x,y,label,ha="center",va="center",color="white" if matrix[y,x]==3 else "#18252e")
    ax.axvline(1.5,color="white",lw=4)
    ax.set(yticks=range(len(hosts)),yticklabels=hosts,xticks=range(4),
           xticklabels=["Third sector\nSeed","Third sector\nTwo-sector fit","Latest sector\nSeed","Latest sector\nTwo-sector fit"],
           title="Repeat tests on newly selected multi-planet hosts")
    ax.legend(handles=[Patch(color=c,label=s) for c,s in zip(colors,("No test","Insufficient","Below threshold","Supported"))],
              loc="upper center",bbox_to_anchor=(.5,-.13),ncol=4,frameon=False)
    fig.supxlabel("Numbers are measurable events at the predicted times.",fontsize=10)
    fig.savefig(OUT/"holdouts.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
