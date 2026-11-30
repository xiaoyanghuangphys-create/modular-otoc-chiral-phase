"""New positive-completion CMI calculation beyond entropy-difference resolution."""
import os
for k in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import argparse
import csv
import time
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"src"))
from cmi_completion import symbol,completion_bounds

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mesh",choices=["base","fine"],default="base")
    p.add_argument("--order",type=int,default=4)
    p.add_argument("--radii",nargs="+",type=int,default=[20,24,30,36])
    p.add_argument("--trace",action="store_true",help="Use the scalar-trace bracket from the coarse run")
    p.add_argument("--out",type=Path,default=HERE/"data/cmi")
    args=p.parse_args()
    nx,ny,twist=(96,144,.5) if args.mesh=="base" else (144,192,.27)
    w=40
    started=time.monotonic()
    ranges,omission=completion_bounds(symbol(nx,ny,-1.5,twist=twist),w,args.radii,args.order,trace_only=args.trace)
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/f"completion_{args.mesh}_order{args.order}.csv").open("w",newline="") as stream:
        wr=csv.writer(stream)
        wr.writerow(["m","Nx","Ny","twist","W","ell","order","lower","upper","low_t_omission","wall_seconds"])
        for r,(a,b) in zip(args.radii,ranges):
            wr.writerow([-1.5,nx,ny,twist,w,r,args.order,a,b,omission,round(time.monotonic()-started,2)])
            print(r,a,b,flush=True)
