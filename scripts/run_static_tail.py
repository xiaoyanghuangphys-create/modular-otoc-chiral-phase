"""Resolve edge CMI through conditional-entropy increments and local resolvents."""
import os
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
from pathlib import Path
import csv
import sys
import argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from chiral_modular.models import projector_k, real_kernel, take_cov
from chiral_modular.static import neighborhood_distances


from chiral_modular.edge_resolvent import integrated_cmi, spectral_measure, strip_measure


def scan(out,smoke=False,wide=False,extra=False):
    grids=[("m-1",-1,{},32,48,10),("m-1",-1,{},48,72,10),
           ("m-1",-1,{},48,72,16),("m-1",-1,{},64,96,20),
           ("m+3",3,{},48,72,16),("aniso",-1,{"anisotropy":.7},48,72,16)]
    if wide: grids=[("m-1",-1,{},96,144,44),("aniso",-1,{"anisotropy":.7},80,120,36)]
    if extra: grids=[(f"m{m:+g}",m,{},36,56,12) for m in (-1.5,-.5,.5,1.5,2.5,4.)]
    if smoke: grids=grids[:1]
    with out.open("w") as f:
        writer=csv.writer(f)
        writer.writerow(["model","Lx","Ly","W","ell","sites_AB","cmi","quad8","quad16","quad_diff","floor"])
        for label,mass,params,lx,ly,width in grids:
            pk=projector_k(lx,ly,mass,**params)
            full=strip_measure(pk,width)
            kernel=real_kernel(pk)
            sites=np.array([(x,y) for x in range(width) for y in range(ly)])
            d=neighborhood_distances(sites,[(0,0)],lx,ly)
            radii=[2,5,8,10,12,14,16,18,20,22,24,27,30,33,36,40]
            if wide: radii=[10,14,18,20,22,24,27,30,33,36,40] if label=="m-1" else [10,14,18,22,27,30]
            for ell in ([0,3,6] if smoke else radii):
                if ell>=ly//2-1: continue
                sub=sites[d<=ell]
                # The first site of the filtered, lexicographic list is (0,0).
                local=spectral_measure(take_cov(kernel,sub),[0,1])
                estimates=[integrated_cmi(full,local,order=k) for k in (8,12,16)]
                diff=max(abs(z-estimates[1]) for z in estimates)
                # Operational floor, checked against order-refinement/dense overlaps.
                floor=max(1e-11,10*diff)
                writer.writerow([label,lx,ly,width,ell,len(sub),estimates[1],estimates[0],estimates[2],diff,floor])
                f.flush()
            print(label,lx,ly,width,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"data"/"static_tail.csv")
    p.add_argument("--smoke",action="store_true")
    p.add_argument("--wide",action="store_true",help="Long circumferences and untruncated outer edge neighborhoods")
    p.add_argument("--extra",action="store_true",help="Six additional masses on a single grid")
    args=p.parse_args()
    scan(args.out,args.smoke,args.wide,args.extra)
