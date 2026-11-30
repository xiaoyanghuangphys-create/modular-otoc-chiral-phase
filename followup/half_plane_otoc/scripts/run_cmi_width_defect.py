"""Positive calculation of the conditional entropy spread of two axial sections."""
import os
for k in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import argparse
import csv
from pathlib import Path
import sys
import time
import numpy as np

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"src"))
from cmi_halfline import factors,symbol
from cmi_completion import scales


def defect(pk,w,order,low=-63.):
    nx,ny=pk.shape[:2]
    # On a torus, eliminate W-1 columns to the left of x=0; keep x=0..Nx-W.
    large=nx-w+1
    if large<=w:raise ValueError("Need Nx >= 2W")
    t,weights=scales(order,low)
    val=0.;mine=1.;maxcond=0.
    for band in (1,0):
        p,v=factors(pk,large,band)
        A=v[:,:2,:];E=v[:,2*w:,:]
        right_section=None
        for ts,wt in zip(t,weights):
            f=ts/(ts+p)
            root=np.sqrt(f)[:,None,:]
            core=(A*root)@(A*root).swapaxes(-1,-2).conj()
            m=core.mean(axis=0)
            whit=np.linalg.inv(np.linalg.cholesky(.5*(m+m.conj().T)).conj().T)
            coeff=f if ts<1 else -p/(ts+p)
            cross=(E*coeff[:,None,:])@A.swapaxes(-1,-2).conj()@whit
            # Use the singular values of a positive factor so extremely small
            # eigenvalues of H_EE are never formed by subtracting near peers.
            ue,se,_=np.linalg.svd(E*root,full_matrices=False)
            whitened=(ue.swapaxes(-1,-2).conj()@cross)/se[:,:,None]
            hh=(whitened.swapaxes(-1,-2).conj()@whitened).mean(axis=0)
            evals=np.linalg.eigvalsh(.5*(hh+hh.conj().T))
            mine=min(mine,1-evals.max())
            maxcond=max(maxcond,float(np.max(se[:,0]/se[:,-1])))
            if evals.max()>.85:
                # Here the axial discrepancy is large enough to subtract
                # the two distinct log determinants directly. This also
                # avoids subtracting an eigenvalue rounded to exactly one.
                if right_section is None:
                    pl,vl=factors(pk,w,band)
                    right_section=(pl,vl[:,:2,:])
                pl,al=right_section
                f0=(al*(ts/(ts+pl))[:,None,:])@al.swapaxes(-1,-2).conj()
                integrand=np.linalg.slogdet(m)[1]-np.linalg.slogdet(f0.mean(axis=0))[1]
            else:
                integrand=-np.log1p(-evals).sum()
            val+=wt*integrand
    return val,4*np.exp(low)*(1-low+np.exp(low)),mine,maxcond


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass",type=float,default=-1.5)
    parser.add_argument("--out",type=Path,default=HERE/"data/cmi")
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--matched",action="store_true",help="Match the base completion grid at W=40")
    args=parser.parse_args()
    cases=[(80,144,.5,40),(84,192,.27,40),(96,192,.5,48),(100,240,.13,48)]
    if args.quick:cases=cases[:1]
    if args.matched:cases=[(96,144,.5,40)]
    rows=[]
    for nx,ny,tw,w in cases:
        pk=symbol(nx,ny,args.mass,twist=tw)
        for order in (6,10):
            started=time.monotonic()
            d,tail,mine,cond=defect(pk,w,order)
            rows.append(dict(m=args.mass,Nx=nx,Ny=ny,twist=tw,W=w,order=order,width_defect=d,
                             low_t_cap=tail,min_remaining_logdet_eigenvalue=mine,
                             max_E_factor_cond=cond,wall_seconds=round(time.monotonic()-started,2)))
            print(rows[-1],flush=True)
        args.out.mkdir(parents=True,exist_ok=True)
        with (args.out/("width_defect_matched.csv" if args.matched else "width_defect_positive.csv")).open("w",newline="") as stream:
            wr=csv.DictWriter(stream,list(rows[0]));wr.writeheader();wr.writerows(rows)
