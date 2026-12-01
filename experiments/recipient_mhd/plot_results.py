"""Generate the figure from the published case measurements and geometry summaries."""
import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent
mpl.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"ra-recipient-2026",
                     "font.family":"DejaVu Sans","font.size":10,
                     "axes.spines.top":False,"axes.spines.right":False})


def main():
    with (ROOT/"results/cases.csv").open() as f:
        cases=list(csv.DictReader(f))
    result=json.loads((ROOT/"results/summary.json").read_text())
    designs=result["designs"]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.4,5.3),gridspec_kw={"width_ratios":[1,1.55]})
    fig.subplots_adjust(left=.10,right=.975,bottom=.23,top=.77,wspace=.65)
    fig.suptitle("Reconnection and the later readout",x=.04,y=.97,ha="left",size=20,weight="bold")
    fig.text(.04,.875,"Three-dimensional resistive MHD  ·  Each geometry includes both twist orders, all four sign pairs and three switch conditions.",
             size=10,color="#3b4b5a")
    a.set_title("Which field lines reached C?",fontsize=12,loc="left",pad=12,fontweight="bold")
    for number,arm in enumerate(("sham","off","switch")):
        for grid,offset,color in [("base",-.1,"#276579"),("fine",.1,"#ba642f")]:
            rows=[float(r["post_flux_fraction"])*100 for r in cases if r["design"]==grid and r["arm"]==arm]
            m=np.mean(rows)
            a.errorbar(number+offset,m,yerr=[[m-min(rows)],[max(rows)-m]],fmt="o",
                       capsize=4,color=color,label={"base":"Coarse grid","fine":"Finer grid"}[grid] if number==0 else None)
    a.set_xticks([0,1,2],["Sham","Off-path","On-path"])
    a.set(xlim=(-.45,2.45),ylim=(-2,45),ylabel="Sampled writer flux reaching C (%)")
    a.legend(loc="upper left",frameon=False,fontsize=9)
    b.set_title("Did twist order shift the pulse in C?",fontsize=12,loc="left",pad=12,fontweight="bold")
    names=list(result["designs"])
    positions=np.arange(len(names)+1)
    labels={"base":"Baseline","fine":"Finer grid","narrow":"Narrow sheet","broad":"Broad sheet"}
    for i,name in enumerate(names):
        b.plot(100*designs[name]["on_sham"],i,"o",color="#276579",ms=4.5)
    ci=result["held_out_95pct"]["on_sham"]
    b.errorbar(100*ci["mean"],positions[-1],xerr=[[100*(ci["mean"]-ci["low"])],[100*(ci["high"]-ci["mean"])]],
               color="#142c3a",marker="D",capsize=4,linewidth=1.8)
    b.axvline(0,color="#9aa8ac",lw=1,zorder=0)
    b.axvline(1,color="#ba642f",ls="--",lw=1.6,label="Predicted minimum (+1%)")
    b.set_yticks(positions,[labels.get(k,k.replace("holdout","Held-out ")) for k in names]+["Held-out mean"])
    b.set_ylim(positions[-1]+.7,-.7);b.set_xlim(-1.1,1.25)
    b.set_xlabel("Switch minus sham (% of injected probe energy)")
    b.legend(loc="lower left",bbox_to_anchor=(0,-.30),frameon=False,fontsize=9)
    b.spines["left"].set_visible(False);b.tick_params(axis="y",length=0)
    out=ROOT/"results/recipient-test.svg"
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__=="__main__":main()
