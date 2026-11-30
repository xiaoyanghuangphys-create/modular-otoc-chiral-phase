"""Selected width dependence and finite-time ray attenuation."""
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR",str(Path(tempfile.gettempdir())/"hp-otoc-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
COLORS={-1.5:"#205e78",-1.:"#ac521f",-.5:"#7356a4"}


def main():
    data=ROOT/"data"
    raw=pd.read_csv(data/"width_rays.csv.gz")
    scan=pd.read_csv(data/"width_convergence.csv")
    late=pd.read_csv(data/"width_regular_late_convergence.csv")
    fig,(widths,rays,directed)=plt.subplots(1,3,figsize=(12.6,3.8),layout="constrained")
    for m,color in COLORS.items():
        pts=raw.query("grid=='check' and s==32 and v==-4 and m==@m").sort_values("W")
        widths.semilogy(pts.W,pts.tube_RMS,"o-",color=color,ms=4,label=f"m = {m:g}")
        pts=scan.query("s==32 and m==@m and abs(v)>=2").sort_values("v")
        for sign in (-1,1):
            side=pts[pts.v*sign>0]
            good=side[side.resolved_tube]
            rays.semilogy(good.v,good.tube_RMS,"o-",color=color,ms=4)
            bad=side[(~side.resolved_tube)&np.isfinite(side.tube_allow)]
            if len(bad):
                # Plot an empirical three-allowance scale instead of a noisy signal.
                rays.semilogy(bad.v,3*bad.tube_allow,ls="none",marker="v",mfc="none",mec=color,ms=5)
    widths.set(xlabel="Strip width W",ylabel="RMS |G|",title="A fixed directed ray, v = −4, s = 32")
    widths.set_xticks([4,12,24,32,48])
    widths.legend(frameon=False,fontsize=8)
    rays.set(xlabel="Signed ray speed v",ylabel="RMS |G|",title="Far rays at s = 32")
    rays.set_xscale("symlog",linthresh=4)
    rays.set_xticks([-32,-8,-2,2,8,32]);rays.set_xticklabels(["−32","−8","−2","2","8","32"])
    for v,color,lbl in [(-4,"#205e78","v = −4"),(-5,"#39866e","v = −5"),(-6,"#a25327","v = −6")]:
        pts=late[late.v==v]
        good=pts[pts.resolved_RMS]
        directed.loglog(good.s,good.RMS,"o-",color=color,ms=3,label=lbl)
        bad=pts[(~pts.resolved_RMS)&np.isfinite(pts.RMS_allow)]
        if len(bad):
            directed.loglog(bad.s,3*bad.RMS_allow,ls="none",marker="v",mfc="none",mec=color,ms=4)
    directed.set(xlabel="Modular time s",ylabel="RMS |G|",title="Directed rays, regular m = −1.5")
    directed.legend(frameon=False,fontsize=8)
    for ax in (widths,rays,directed):ax.grid(alpha=.18)
    fig.savefig(ROOT/"figures"/"width_rays.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":main()
