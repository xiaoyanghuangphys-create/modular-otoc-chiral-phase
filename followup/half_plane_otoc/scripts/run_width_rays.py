"""Boundary ray measurements of a symmetric strip approaching the half-plane."""
import argparse
import csv
import os
from pathlib import Path
import sys
from time import monotonic

for var in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from strip_rays import spectrum, moments, kernels, connected, kernel_allowance

TIMES=(2,4,8,16,32,64,128)
SPEEDS=(-32,-16,-8,-4,-3,-2,-1,-.5,.5,1,2,3,4,8,16,32)
LAYOUT={"survey":(1024,72,.213),"check":(2048,96,.461),"long":(4096,104,.279),
        "fine":(8192,128,.403),"deep":(16384,160,.319)}
WIDTHS={"survey":(4,8,12,16,24,32,48),"check":(4,8,12,16,24,32,48),
        "long":(16,24,32),"fine":(16,24,32),"deep":(24,32)}


def write(path, rows):
    temp=path.with_suffix(".part")
    with temp.open("w",newline="") as stream:
        out=csv.DictWriter(stream,list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    temp.replace(path)


def run(m,w,scheme,outdir):
    ny,nx,twist=LAYOUT[scheme]
    nx=max(nx,2*w+16)
    tag=f"m{m:g}_w{w}_{scheme}"
    done=outdir/f"{tag}_rays.csv"
    if done.exists() and ",nan" not in done.read_text():
        return
    start=monotonic()
    sigma,wp,wh=spectrum(m,w,nx,ny,twist)
    a,c=moments(sigma,wp,wh)
    weight_defect=np.max(abs((wp+wh).sum(1)-1))
    if not np.isfinite(a+c+weight_defect) or weight_defect>1e-8:
        raise ArithmeticError(f"{tag} inconsistent boundary measures: {weight_defect}")
    info=dict(m=m,W=w,grid=scheme,Nx=nx,Ny=ny,twist=twist)
    x0,z0,*_=kernels(sigma,wp,wh,0.,twist)
    g0=connected(x0,z0,a,c)[0]
    rows=[]; ridges=[]
    for s in TIMES:
        x,z,u,ex,ez,eu=kernels(sigma,wp,wh,s,twist)
        g,g2,g4=connected(x,z,a,c)
        err=kernel_allowance(x,z,ex,ez,a,c)
        for v in SPEEDS:
            y=int(np.floor(s*v))
            offsets=np.arange(-max(1,int(np.sqrt(s))),max(1,int(np.sqrt(s)))+1)
            window=y+offsets
            if max(abs(window))>ny//4:
                continue
            rms=lambda q: float(np.sqrt(np.mean(abs(q)**2)))
            rows.append(dict(**info,s=s,v=v,y=y,a=a,c=c,x_real=x[y].real,x_imag=x[y].imag,
                       z_real=z[y].real,z_imag=z[y].imag,U_real=u[y].real,U_imag=u[y].imag,
                       U_phase_allow=eu,x_phase_allow=ex,z_phase_allow=ez,G=g[y],
                       G2=g2[y],G4=g4[y],G0=g0[y],delta= g[y]-g0[y],G_phase_allow=err[y],
                       tube_RMS=rms(g[window]),tube_phase_allow=rms(err[window]),
                       commutator=4*abs(u[y])*np.sqrt(max(0,1-abs(u[y])**2))))
        for side in (-1,1):
            ys=side*np.arange(1,ny//4)
            idx=ys[abs(g[ys]).argmax()]
            ridges.append(dict(**info,s=s,sign=side,peak_y=int(idx),G=g[idx],G0=g0[idx],
                               delta=g[idx]-g0[idx]))
    dsd=16*np.finfo(float).eps*np.sqrt(2*w)
    sensitive=sigma<128*dsd
    budget=dict(**info,completeness_error=weight_defect,uncertain_probe_weight=np.mean(
        np.sum(np.where(sensitive,wp+wh,0),axis=1)),a=a,c=c,seconds=monotonic()-start)
    write(outdir/f"{tag}_ridges.csv",ridges)
    write(outdir/f"{tag}_diagnostics.csv",[budget])
    write(done,rows)
    print(tag,round(budget["seconds"],2),"s",flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--grids",nargs="+",choices=LAYOUT,default=list(LAYOUT))
    ap.add_argument("--widths",nargs="+",type=int)
    ap.add_argument("--masses",nargs="+",type=float,default=[-1.,-.5,-1.5])
    ap.add_argument("--parts",type=Path,required=True,
                    help="Checkpoint directory; use a fresh directory for a clean replay")
    args=ap.parse_args()
    args.parts.mkdir(parents=True,exist_ok=True)
    for grid in args.grids:
        for w in args.widths or WIDTHS[grid]:
            for m in args.masses:
                run(m,w,grid,args.parts)


if __name__=="__main__":
    main()
