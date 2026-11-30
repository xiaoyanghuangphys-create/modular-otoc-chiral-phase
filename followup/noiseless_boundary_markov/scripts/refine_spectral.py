"""Independently refine global minimum candidates on a denser positive half circle."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from strip_spectrum import strip_svd


def main():
    rows=[]
    for m,ax in [(-1.8,1),(-1.5,1),(-1.2,1),(-1.02,1),(2.2,1),(2.5,1),(3,1),(-1,1.1),(-1.5,1.1)]:
        for w in [2,4,8,12]:
            nx=288
            k=np.linspace(0,np.pi,193)
            prob=lambda x: strip_svd(m,ax,1,x,w,nx)[0][:,0]
            values=np.array([prob(x) for x in k]); ix,band=np.unravel_index(values.argmin(),values.shape)
            floor=(16*np.finfo(float).eps*np.sqrt(nx*2*w))**2
            best=float(values[ix,band]); ky=k[ix]; count=0
            if best>floor:
                # Grid covers both end points, which are also candidates. Reflection in x and
                # complex conjugation place particle and hole extrema at the same ky.
                for i in range(1,len(k)-1):
                    if values[i].min()>min(values[i-1].min(),values[i+1].min()):continue
                    count+=1
                    fit=minimize_scalar(lambda x: np.log(prob(x).min()),bounds=(k[i-1],k[i+1]),
                                        method='bounded',options={'xatol':2e-9})
                    candidate=np.exp(fit.fun)
                    if candidate<best:
                        best=candidate;ky=fit.x
            pp=prob(ky)
            rows.append(dict(m=m,ax=ax,W=w,Nx=nx,Nky_full=384,candidate_brackets=count,ky=ky,
                             mesh_min=values.min(),adaptive_particle=pp[0],adaptive_hole=pp[1],floor=floor,
                             status='resolved' if best>floor else 'unresolved'))
    with (ROOT/'data/spectral_refinement.csv').open('w',newline='') as output:
        writer=csv.DictWriter(output,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


if __name__=='__main__':main()
