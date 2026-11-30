"""Finite-torus checks of the local filter bound and the two-cell endpoint order."""
import argparse
import csv
import os
from pathlib import Path
import sys

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import xlogy

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1]/'src'))
from chiral_modular.dynamics import Cylinder, entropy
from chiral_modular.edge_resolvent import integrated_cmi, spectral_measure
from chiral_modular.models import projector_k


def test_function(x):
    x = np.clip(x, 0., 1.)
    return x*np.log1p(x) - xlogy(x, x)


def filter_bound(e, v, core, exterior):
    kernel = (v[core]*test_function(e)) @ v[exterior].conj().T
    return np.linalg.norm(kernel, 'fro')**2


def rows_for_strip(m, lx, ly, width, radii):
    cyl = Cylinder(projector_k(lx, ly, m), width)
    sites = [(x,y) for x in range(width) for y in range(ly)]
    full = cyl.real_cov(sites)
    e,v = eigh(full, driver='evd')
    core = np.array([0, 1])
    full_s = entropy(e)
    removed_s = entropy(eigvalsh(full[2:,2:]))
    whole_measure = spectral_measure(full, core)
    whole_dist = np.repeat([x + min(y, ly-y) for x,y in sites], 2)
    for ell in radii:
        exterior = np.flatnonzero(whole_dist > ell)
        in_ball = np.flatnonzero(whole_dist <= ell)
        local = full[np.ix_(in_ball,in_ball)]
        eta = entropy(eigvalsh(local))-entropy(eigvalsh(local[2:,2:]))-full_s+removed_s
        eta_res = integrated_cmi(whole_measure, spectral_measure(local, core), order=16)
        particle = filter_bound(e, v, core, exterior)
        hole = filter_bound(1-e, v, core, exterior)
        yield dict(m=m,Lx=lx,Ly=ly,W=width,ell=ell,CMI_direct=eta,CMI_resolvent=eta_res,
                   particle_lower=particle,hole_lower=hole,sum_lower=particle+hole,
                   direct_minus_lower=eta-particle-hole)


def cluster(m, offset, width, lx):
    """Build the occupied-band overlap first and square singular values last."""
    z = np.exp(-2j*np.pi*np.arange(lx)/lx)
    k = np.arccos(-m) + offset
    a,b = m+np.cos(k), np.sin(k)
    energy = np.hypot(b, abs(a+z))
    minus = np.column_stack((-(a+z), energy+b))
    minus /= np.linalg.norm(minus, axis=1)[:,None]
    polynomials = z[:, None]**np.arange(width)
    overlap = (polynomials[:,:,None]*minus.conj()[:,None,:]).reshape(lx, 2*width)/np.sqrt(lx)
    _, s, vh = np.linalg.svd(overlap,full_matrices=False)
    lam = s[-(width-1):]**2
    weights = np.sum(abs(vh[-(width-1):,:2])**2,axis=1)
    total = weights.sum()
    first = weights @ lam
    value = weights @ test_function(lam)
    return dict(m=m,Lx=lx,W=width,offset=offset,a=a,lam_max_low=max(lam),lam_min=min(lam),
                weight=total,first_moment=first,trace_f=value,lower=first*np.log1p(1/max(lam)),
                upper=first*np.log1p(total/first),lambda_over_a4=max(lam)/a**4)


def write(path, rows):
    with path.open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=HERE/'data')
    args = ap.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    rows=[]
    for m in (-1.5,-1.,-.5,2.5):
        for width in (2,4):
            rows.extend(rows_for_strip(m,48,48,width,[2,4,6,8,10,12,14,16,18]))
    write(args.output/'obstruction_checks.csv',rows)
    write(args.output/'obstruction_slices.csv',[cluster(m,q,w,lx) for m in (-1.,-.5) for w in (2,4,8,16)
          for lx in (96,192) for q in (.32,.16,.08,.04,.02,.01,.005,.0025)])
