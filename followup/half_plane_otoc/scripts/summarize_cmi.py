"""Reduce half-line-bracket profiles, keeping errors and censor masks separate."""
from pathlib import Path
import csv
import sys
import numpy as np

HERE=Path(__file__).resolve().parents[1]
DATA=HERE/"data"/"cmi"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def summarize():
    groups={}
    for f in DATA.glob("cmi_*.csv"):
        for r in read(f):
            groups.setdefault((float(r["m"]),int(r["ell"])),[]).append(r)
    table=[]
    for (m,ell),allrows in sorted(groups.items()):
        finest=[r for r in allrows if r["mesh"]=="refined" and r["W"]=="64"]
        if not finest:
            continue
        r=finest[0]
        loo=float(r["lower"]); upp=float(r["upper"]); center=.5*(loo+upp)
        peaks=[x for x in allrows if (x["mesh"],x["W"]) in (("base","48"),("fine","64"),("refined","64"))]
        spread=max(abs(.5*(float(x["lower"])+float(x["upper"]))-center) for x in peaks)
        quadrature=max(max(abs(float(x["lower"])-float(x["lower_order10"])),abs(float(x["upper"])-float(x["upper_order10"]))) for x in peaks)
        # The ball eigensolve has a radius-dependent cancellation error. The
        # negative large-radius regular controls reach ~1e-13. Round upward
        # from this empirical floor regardless of the width-bracket tightness.
        floor=2e-13
        err=floor+3*(spread+quadrature)
        lo=max(0.,min(loo,upp)-err); hi=max(0.,max(loo,upp)+err)
        table.append(dict(m=m,ell=ell,W=64,Nx=r["Nx"],Ny=r["Ny"],twist=r["twist"],
                          lower_raw=loo,upper_raw=upp,width_spread=upp-loo,largest_parent_change=spread,
                          max_order_change=quadrature,empirical_floor=floor,empirical_allowance=err,
                          effective_lower=lo,effective_upper=hi,resolved=center>3*err and lo>0))
    if len(table)!=27:raise ValueError(f"Expected 27 finished model / radius cases; found {len(table)}")
    with (HERE/"data/cmi_summary.csv").open("w",newline="") as stream:
        w=csv.DictWriter(stream,list(table[0]));w.writeheader();w.writerows(table)
    return table


def plot(table):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors=["#0c6b7e","#a7481a","#795ca2"]
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9,3.6),layout="constrained")
    radii=[2,4,8,12,16,20,24,32,40]
    for m,color in zip([-1.5,-1.,-.5],colors):
        rows=[r for r in table if r["m"]==m]
        ok=[r for r in rows if r["resolved"]]
        bad=[r for r in rows if not r["resolved"]]
        ax.semilogy([r["ell"] for r in ok],[.5*(r["lower_raw"]+r["upper_raw"]) for r in ok],
                    "o-",color=color,ms=4,label=f"m = {m:g}")
        if bad:ax.scatter([r["ell"] for r in bad],[r["effective_upper"] for r in bad],
                          marker="v",facecolors="none",edgecolors=color,zorder=3)
        data=sorted([(int(r["W"]),float(r["width_spread"])) for f in DATA.glob(f"cmi_fine_m{m:g}_W*.csv")
                     for r in read(f) if int(r["ell"])==8])
        keep=[(w,e) for w,e in data if e>1e-14]
        if keep:bx.semilogy(*zip(*keep),"o-",ms=4,color=color)
        missed=[w for w,e in data if e<=1e-14]
        bx.scatter(missed,[1.e-14]*len(missed),marker="v",facecolors="none",edgecolors=color)
    positive=read(DATA/"completion_fine_order8.csv")
    e=np.array([int(r["ell"]) for r in positive])
    lo=np.array([float(r["lower"]) for r in positive])
    hi=np.array([float(r["upper"]) for r in positive])
    mid=np.sqrt(lo*hi)
    ax.errorbar(e,mid,yerr=np.array([mid-lo,hi-mid]),fmt="s",mfc="white",ms=4,
                color=colors[0],capsize=2,label="regular positive bracket")
    ax.set(xlabel="Graph radius ℓ",ylabel="Entire-exterior CMI (nats)",title="Boundary cell in the half-plane")
    bx.set(xlabel="Section width W",ylabel="Upper minus lower (nats)",title="Two-sided width check")
    bx.axhline(1e-14,lw=.8,color="gray",ls="--")
    bx.text(39,1.7e-14,"numerical width resolution",fontsize=7,color=".3",ha="center")
    ax.legend(frameon=False,fontsize=8)
    for a in (ax,bx):a.grid(alpha=.2)
    fig.savefig(HERE/"figures"/"cmi_halfline.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":plot(summarize())
