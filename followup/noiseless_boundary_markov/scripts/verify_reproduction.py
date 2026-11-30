"""Recompute selected production results using only source as numerical input."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import sys
import time

for variable in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[variable]='1'
import numpy as np
import scipy

HERE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(HERE/'src'),str(HERE.parents[1]/'src')]
from cmi_resolvent import difference, local_measure, strip_measure, symbol, transform
from exterior_information import exterior_mi
from chiral_modular.commutator import disk_regions, evaluate, orbitals
from chiral_modular.dynamics import Cylinder, fixed_source_map
from chiral_modular.models import projector_k,real_kernel,take_cov


def main(reference,output):
    start=time.monotonic()
    records=[]
    def check(tag,measured,archived,tol):
        error=float(np.max(np.abs(np.asarray(measured)-np.asarray(archived))))
        if not np.isfinite(error) or error>tol:
            raise AssertionError(f'{tag} differs by {error} (allowance {tol})')
        records.append(dict(quantity=tag,max_abs_difference=error,tolerance=tol))
    def lookup(name,**keys):
        with (reference/name).open() as f:
            return next(row for row in csv.DictReader(f) if all(str(row[k])==str(v) for k,v in keys.items()))
    for m,r in [(-1.5,16),(-1.,40),(-.5,30),(2.5,20)]:
        p=symbol(192,240,m)
        sm=strip_measure(p,64)
        local,_=local_measure(np.fft.ifft2(p,axes=(0,1)),r+1,r,0.)
        value=difference(transform(sm,16),transform(local,16),16)[0].sum()
        row=lookup(f'cmi_runs/main_m{m:+g}_a1_r1_x192_y240_t0.csv',W=64,ell=r)
        check(f'CMI m={m:g}, W=64, ell={r}',value,float(row['cmi']),8e-13)
    p=projector_k(192,240,-1.5)
    mi=exterior_mi(p,real_kernel(p),64,[(0,0)],20)
    row=lookup('matched_mi.csv',m=-1.5,full_pure_parent='False',ell=20)
    check('MI 20-block comparison',mi['mi_k2'],float(row['mi_k2']),1e-19)
    sites,sectors=disk_regions(48,12)
    ab,bc=[orbitals(np.flatnonzero(sectors!=j)) for j in (2,0)]
    cov=take_cov(real_kernel(projector_k(48,48,-1.5)),sites)
    j,_,_=evaluate(cov,ab,bc,1e-11,steps=())
    row=lookup('dynamics_disk.csv',model='candidate',Lx=48,radius=12,cutoff='1e-11')
    check('disk J, radius 12',j,float(row['J']),3e-8)
    cyl=Cylinder(projector_k(64,256,-1.5),10)
    f,q=fixed_source_map(cyl,0,'orb1',np.array([0.,12.]),1e-11)
    with np.load(reference/'dynamics_arrays/map_candidate_X64_W10_Y256_d0_orb1_e1e-11.npz') as saved:
        check('F at all 256 targets, s=0,12',f.real,saved['F'][np.isin(saved['s'],[0.,12.])],2e-11)
        check('disconnected baseline Q',q.real,saved['Q'],2e-12)
    result=dict(checks=records,elapsed_seconds=time.monotonic()-start,python=platform.python_version(),
                architecture=platform.machine(),numpy=np.__version__,scipy=scipy.__version__,
                scope='Partial reproduction from source. Archived arrays used only for final comparison.')
    s=json.dumps(result,indent=2)
    if output:
        output.write_text(s+'\n')
    print(s)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,default=HERE/'data')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();main(args.reference,args.output)
