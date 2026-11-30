"""Plot resolved half-plane ray envelopes, directional cross checks and contact powers."""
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
DATA=ROOT/"data"
COLOR={-1.5:"#17667e",-1.:"#b35724",-.5:"#6e4a98"}


def plot():
    fig,axes=plt.subplots(2,2,figsize=(10.3,7.6),layout="constrained")
    regular,far,static,branches=axes.ravel()
    r=pd.read_csv(DATA/"direct_regular_late.csv")
    for v,color in [(-3,"#17667e"),(-4,"#b35724"),(-5,"#673b87")]:
        sub=r[(r.v==v)&r.RMS_resolved]
        regular.loglog(sub.s,sub.G_sqrtRMS,"o-",color=color,label=f"v = {v}",markersize=4)
    regular.set(title="Regular half-plane · directed rays",xlabel="Modular time s",ylabel="Tube RMS of |G|")
    regular.legend(fontsize=8,frameon=False)
    rays=pd.read_csv(DATA/"ray_checks.csv")
    for m in (-1.,-.5):
        for v,ls in [(-16,"--"),(16,"-")]:
            sub=rays[(rays.m==m)&(rays.v==v)&rays.tube_grid_resolved&(rays.s>=16)&(rays.s<=1024)]
            far.loglog(sub.s,sub.G_tube_rms,ls,color=COLOR[m],marker="o",ms=3,label=f"m = {m:g}, v = {v:+d}")
    far.set(title="Exceptional masses · both directions",xlabel="Modular time s",ylabel="Tube RMS of |G|")
    far.legend(fontsize=7,frameon=False)
    for m,color in COLOR.items():
        sub=rays[(rays.m==m)&(rays.s==0)&(rays.y>=2)&rays.resolved].sort_values("y")
        static.loglog(sub.y,abs(sub.G),"o-",ms=3,color=color,label=f"m = {m:g}")
    static.set(title="Equal-time background · resolved sites",xlabel="Distance |y|",ylabel="|G(0,y)|")
    static.legend(fontsize=8,frameon=False)
    p=pd.read_csv(DATA/"contact_modes.csv")
    for m in (-1.,-.5):
        sub=p[(p.L==12)&(p.m==m)&(p.contact>=0)&(p.family=="particle")&(p["rank"]==1)]
        branches.loglog(sub.q,sub.small_probability,"o-",color=COLOR[m],label=f"m = {m:g}")
    branches.set(title="First near-empty boundary mode",xlabel="Distance q to contact",ylabel="Occupation probability")
    branches.legend(fontsize=8,frameon=False)
    for ax in axes.ravel():ax.grid(alpha=.17,which="major")
    fig.savefig(ROOT/"figures/half_plane_rays.png",dpi=190)
    plt.close(fig)


if __name__=="__main__":plot()
