"""Compare regular directed rays at matched widths and circumferences; fit tube RMS."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from regular_late_rays import ROOT, MESHES
from strip_rays import connected, kernel_allowance
from summarize_width import save


def stable(df):
    lookup={(r.s,r.v,r.W,r.Ny):r for r in df.itertuples()}
    out=[]
    for s,v in sorted({k[:2] for k in lookup}):
        meshes=[n for n,_,_ in MESHES if (s,v,32,n) in lookup]
        n=meshes[-1];r=lookup[s,v,32,n]
        row=dict(s=s,v=v,y=r.y,Ny=n,coarse_Ny="",G=r.G,RMS=r.rms,
                 G_allow=np.nan,RMS_allow=np.nan,resolved=False,resolved_RMS=False)
        if len(meshes)>1:
            coarse=meshes[-2]
            ref=lookup[s,v,32,coarse]
            a=lookup[s,v,16,n];b=lookup[s,v,24,n]
            x=complex(r.xr,r.xi);z=complex(r.zr,r.zi)
            def diff(a,b):
                coeff=abs(connected(x,z,a.a,a.c)[0]-connected(x,z,b.a,b.c)[0])
                return np.array([abs(complex(a.xr-b.xr,a.xi-b.xi)),abs(complex(a.zr-b.zr,a.zi-b.zi)),
                                 abs(a.rms-b.rms),coeff])
            ex,ez,er,ec=2*(diff(r,ref)+np.maximum(diff(a,b),diff(b,r)))
            fp=16*np.finfo(float).eps*(1+np.log2(n))
            allowance=ec+kernel_allowance(x,z,ex+r.x_phase+fp,ez+r.z_phase+fp,r.a,r.c)
            tube_allow=er+r.rms_phase+fp*(abs(x)+abs(z)+fp)*12
            row.update(coarse_Ny=coarse,G_allow=allowance,RMS_allow=tube_allow,
                       resolved=abs(r.G)>3*allowance,resolved_RMS=r.rms>3*tube_allow)
        out.append(row)
    return pd.DataFrame(out)


def compare_fits(frame):
    rows=[]
    for v,group in frame[frame.resolved_RMS].groupby("v"):
        for lower in (16,32,48,64,96,128):
            window=group[group.s>=lower].sort_values("s")
            if len(window)<8:continue
            # Split by time, not by randomly permuting oscillatory observations.
            count=min(max(3,len(window)//4),len(window)-4)
            s=window.s.to_numpy();logg=np.log(window.RMS.to_numpy())
            for model,columns in [("power",[-np.log(s)]),("exponential",[-s]),
                                  ("exponential_power",[-np.log(s),-s])]:
                design=np.column_stack([np.ones_like(s),*columns])
                pars=np.linalg.lstsq(design[:-count],logg[:-count],rcond=None)[0]
                resid=design@pars-logg
                rows.append(dict(v=v,lower=lower,first=s[0],last=s[-1],last_train=s[-count-1],
                                  n=len(s),n_held=count,model=model,
                                  power=pars[1] if model!="exponential" else np.nan,
                                  gamma=pars[-1] if model!="power" else np.nan,
                                  train_log_RMSE=np.sqrt(np.mean(resid[:-count]**2)),
                                  held_log_RMSE=np.sqrt(np.mean(resid[-count:]**2))))
    return pd.DataFrame(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parts",type=Path,required=True)
    ap.add_argument("--out",type=Path,default=ROOT/"data")
    args=ap.parse_args()
    expected=[args.parts/f"regular_late_w{w}_n{n}.csv" for n,_,_ in MESHES for w in (16,24,32)]
    data=pd.concat([pd.read_csv(p) for p in expected],ignore_index=True)
    if not np.isfinite(data.to_numpy()).all():
        raise ValueError("Nonfinite SVD output; rerun the checkpointed generator")
    conv=stable(data)
    args.out.mkdir(parents=True,exist_ok=True)
    save(data,args.out/"width_regular_late.csv.gz")
    save(conv,args.out/"width_regular_late_convergence.csv")
    save(compare_fits(conv),args.out/"width_regular_late_fits.csv")


if __name__=="__main__":main()
