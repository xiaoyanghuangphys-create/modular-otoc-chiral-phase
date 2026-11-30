"""Aggregate checkpointed strips and compare meshes, endpoint sensitivity and widths."""
import argparse
import gzip
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from run_width_rays import LAYOUT, ROOT, WIDTHS
sys.path.insert(0,str(ROOT/"src"))
from strip_rays import connected, kernel_allowance


def save(frame,path):
    if path.name.endswith(".gz"):
        # The gzip header is independent of the run date.
        with path.open("wb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as stream:
            stream.write(frame.to_csv(index=False).encode())
    else:
        frame.to_csv(path,index=False)


def xy(row):
    return complex(row.x_real,row.x_imag),complex(row.z_real,row.z_imag)


def summarize(merged):
    """Locate the finest matching mesh pair at W=24,32 for each signed point."""
    lookup={(r.m,r.s,r.v,r.W,r.grid):r for r in merged.itertuples()}
    rows=[]
    for m,s,v in sorted({key[:3] for key in lookup}):
        get=lambda w,g:lookup.get((m,s,v,w,g))
        # At an endpoint of the archive some high-distance points have no two-grid comparison.
        grids=[g for g in LAYOUT if get(24,g) is not None and get(32,g) is not None]
        if not grids:continue
        best=grids[-1];r=get(32,best)
        x,z=xy(r)
        rec=dict(m=m,s=s,v=v,y=r.y,W_reference=32,reference_grid=best,coarse_grid="",
                 width_pairs="",G=r.G,G0=r.G0,delta=r.delta,tube_RMS=r.tube_RMS,
                 U_abs=abs(complex(r.U_real,r.U_imag)),U_phase_allow=r.U_phase_allow,
                 U_total_allow=np.nan,U_resolved=False,
                 commutator=r.commutator,phase_allow=r.G_phase_allow,
                 mesh_allow=np.nan,width_allow=np.nan,total_allow=np.nan,tube_allow=np.nan,
                 delta_allow=np.nan,resolved=False,resolved_tube=False,resolved_delta=False)
        if len(grids)<2:
            rows.append(rec);continue
        coarse=grids[-2]
        other=get(32,coarse)
        def err(first,second):
            xa,za=xy(first);xb,zb=xy(second)
            # Permit the two local coefficients to change as well.
            coeff=abs(connected(x,z,first.a,first.c)[0]-connected(x,z,second.a,second.c)[0])
            return (2*abs(xa-xb),2*abs(za-zb),2*coeff,2*abs(first.tube_RMS-second.tube_RMS),
                    2*abs(first.G0-second.G0),
                    2*abs(complex(first.U_real-second.U_real,first.U_imag-second.U_imag)))
        me=err(other,r)
        comparisons=[]
        labels=[]
        for lo,hi in [(16,24),(24,32),(32,48)]:
            common=[g for g in LAYOUT if get(lo,g) is not None and get(hi,g) is not None]
            if common:
                g=common[-1]
                comparisons.append(err(get(lo,g),get(hi,g)))
                labels.append(f"{lo}-{hi}:{g}")
        we=np.max(comparisons,axis=0)
        # Small deterministic floor for accumulated roundoff in the Fourier sums.
        fp=16*np.finfo(float).eps*(1+np.log2(r.Ny))
        mesh=kernel_allowance(x,z,me[0],me[1],r.a,r.c)+me[2]
        widths=kernel_allowance(x,z,we[0],we[1],r.a,r.c)+we[2]
        budget=(kernel_allowance(x,z,me[0]+we[0]+r.x_phase_allow+fp,
                                 me[1]+we[1]+r.z_phase_allow+fp,r.a,r.c)+me[2]+we[2])
        tube=me[3]+we[3]+r.tube_phase_allow+fp*(abs(x)+abs(z)+fp)*12
        delta_budget=budget+me[4]+we[4]+fp*np.sqrt(abs(r.G0))*12
        u_budget=me[5]+we[5]+r.U_phase_allow+fp
        rec.update(U_total_allow=u_budget,U_resolved=rec["U_abs"]>3*u_budget,coarse_grid=coarse,width_pairs=";".join(labels),mesh_allow=mesh,
                   width_allow=widths,total_allow=budget,tube_allow=tube,delta_allow=delta_budget,
                   resolved=abs(r.G)>3*budget,resolved_tube=r.tube_RMS>3*tube,
                   resolved_delta=abs(r.delta)>3*delta_budget)
        rows.append(rec)
    return pd.DataFrame(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parts",type=Path,required=True)
    ap.add_argument("--out",type=Path,default=ROOT/"data")
    ap.add_argument("--partial",action="store_true",help="For live inspection in a temporary output directory")
    args=ap.parse_args()
    if not args.partial:
        expected={f"m{m:g}_w{w}_{g}_rays.csv" for g,ws in WIDTHS.items() for w in ws
                  for m in (-1.,-1.5,-.5)}
        actual={p.name for p in args.parts.glob("*_rays.csv")}
        if expected-actual:
            raise FileNotFoundError(f"{len(expected-actual)} production checkpoints are missing")
    args.out.mkdir(parents=True,exist_ok=True)
    for kind in ("rays","ridges","diagnostics"):
        files=sorted(args.parts.glob(f"*_{kind}.csv"))
        df=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
        if not np.isfinite(df.select_dtypes(include="number")).all().all():
            raise ValueError("Nonfinite SVD data; rerun the checkpointed generator")
        cols=[c for c in ("m","W","Ny","s","v","sign") if c in df]
        df=df.sort_values(cols)
        save(df,args.out/f"width_{kind}.csv.gz" if kind=="rays" else args.out/f"width_{kind}.csv")
        if kind=="rays":save(summarize(df),args.out/"width_convergence.csv")


if __name__=="__main__":
    main()
