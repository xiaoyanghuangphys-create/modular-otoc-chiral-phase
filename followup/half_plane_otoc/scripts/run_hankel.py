"""Compute one-cut half-plane contour data and independent normal/tangential refinements."""
import os
for var in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"
import argparse
import csv
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from hankel import at_positions,kernels,measures
from hp_contour import connected

LEVELS={
    "normal12":(12,128,4096,.313),
    "normal20":(20,192,4096,.313),
    "normal32":(32,256,4096,.313),
    "ky8192":(32,256,8192,.411),
    "ky16384":(32,256,16384,.233),
    "fine":(40,384,32768,.171),
}
TIMES=(0,.5,1,2,4,8,12,16,24,32,48,64,96,128,192,256)
VELOCITIES=(-64,-32,-16,-8,-6,-4,-3,-2,-1.5,-1,-.5,0,.5,1,1.5,2,3,4,6,8,16,32,64)


def write(path,rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def calculate(mass,level,out):
    length,nx,ny,twist=LEVELS[level]
    start=time.monotonic()
    ks=2*np.pi*(np.arange(ny)+twist)/ny
    spec=measures(ks,mass,length,nx)
    masks=spec.eta<=1e-14
    loss=np.mean(np.sum(spec.weight*masks,axis=1))
    tag=f"{mass:g}_{level}"
    rows=[]
    for cutoff in (1e-14,1e-12):
        x0,z0,a,c=kernels(spec,0,cutoff)
        for s in TIMES:
            x,z,_,_=kernels(spec,s,cutoff) if s else (x0,z0,a,c)
            radius=max(3,int(np.sqrt(s)))
            rays=[(v,int(np.floor(v*s))) for v in VELOCITIES] if s else [(None,y) for y in
                (0,1,2,4,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,2048,4096)]
            rays=[(v,y) for v,y in rays if abs(y)+radius<=ny//4]
            if not rays:continue
            ys=np.array([y for _,y in rays])
            tube=ys[:,None]+np.arange(-radius,radius+1)
            # One FFT per kernel per time; evaluate every ray tube by indexing it.
            X,Z,X0,Z0=[at_positions(f,twist,tube) for f in (x,z,x0,z0)]
            G,G2,G4=connected(X,Z,a,c)
            G0=connected(X0,Z0,a,c)[0]
            for j,(v,y) in enumerate(rays):
                i=(j,radius)
                rows.append(dict(m=mass,L=length,Nx=nx,Ny=ny,twist=twist,cutoff=cutoff,
                    s=s,v=v,y=y,a=a,c=c,fd=(a*a+c*c)**2,G=G[i],G2=G2[i],G4=G4[i],
                    G0=G0[i],delta=G[i]-G0[i],X_re=X[i].real,X_im=X[i].imag,
                    Z_re=Z[i].real,Z_im=Z[i].imag,G_tube_rms=np.sqrt(np.mean(G[j]**2)),
                    delta_tube_rms=np.sqrt(np.mean((G[j]-G0[j])**2)),tube_radius=radius))
    write(out/f"{tag}.csv",rows)
    stats=dict(m=mass,level=level,L=length,Nx=nx,Ny=ny,twist=twist,seconds=time.monotonic()-start,
        max_hankel_omitted_block_estimate=float(spec.hankel_leak.max()),mean_unresolved_weight=float(loss),
        weight_sum_error=float(np.max(abs(spec.weight.sum(axis=1)-1))))
    (out/f"{tag}.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(tag,round(stats["seconds"],2),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level",nargs="+",choices=LEVELS,default=list(LEVELS))
    parser.add_argument("--mass",nargs="+",type=float,default=[-1.5,-1.,-.5])
    parser.add_argument("--out",type=Path,default=ROOT/"data/hankel")
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for level in args.level:
        for mass in args.mass:
            calculate(mass,level,args.out)
