"""Resolve tiny CMI contributions with a positive exterior solve on a regular strip."""
import os
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import argparse
import csv
import sys
import time
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"src"))
from cmi_positive import ext_profile,symbol

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mesh",choices=["base","fine","refined"],default="base")
    p.add_argument("--order",type=int,default=4)
    p.add_argument("--steps",type=int,default=5)
    p.add_argument("--radii",type=int,nargs="+",default=[20,24,30,36])
    p.add_argument("--out",type=Path,default=HERE/"data/cmi")
    a=p.parse_args()
    cfg={"base":(96,144,.5,40),"fine":(128,192,.27,40),"refined":(192,240,.0,48)}
    nx,ny,twist,w=cfg[a.mesh]
    ts=time.monotonic();pk=symbol(nx,ny,-1.5,twist=twist)
    arr,omitted=ext_profile(pk,w,a.radii,a.order,a.steps)
    a.out.mkdir(parents=True,exist_ok=True)
    dest=a.out/f"positive_{a.mesh}_order{a.order}_steps{a.steps}.csv"
    with dest.open("w",newline="") as stream:
        wr=csv.writer(stream)
        wr.writerow(["mass","Nx","Ny","twist","W","ell","order","steps","lower","upper","absolute_low_t_omission","wall_seconds"])
        for r,(lo,hi) in zip(a.radii,arr):
            wr.writerow([-1.5,nx,ny,twist,w,r,a.order,a.steps,lo,hi,omitted,round(time.monotonic()-ts,2)])
            print(r,lo,hi,flush=True)
