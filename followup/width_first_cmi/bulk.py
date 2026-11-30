"""Bulk CMI per row by integrating translation-invariant longitudinal fibers."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import xlogy

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE.parents[1] / "src"))
from chiral_modular.models import projector_k

MASSES = (-1.5, -1., -.5)
ASPECTS = (1,2,4)


def matrix_from_lags(lags,n):
    index = np.arange(n)
    return lags[index[:,None]-index].transpose(0,2,1,3).reshape(2*n,2*n)


def write(filename,rows):
    DATA.mkdir(exist_ok=True)
    with (DATA / filename).open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def direct(m,nx,ny,ells,ax=1.):
    sizes = sorted({j*l for l in ells for k in ASPECTS for j in (k,k+1,k+2)})
    kernel = np.fft.ifft(projector_k(nx,ny,m,anisotropy=ax),axis=1).real
    entropy = np.zeros(len(sizes))
    # +/- kx differ by a transverse reflection and spin particle-hole exchange.
    for ix in range(nx//2+1):
        weight=(1 if ix in (0,nx//2) else 2)/nx
        cov=matrix_from_lags(kernel[ix],max(sizes))
        for j,n in enumerate(sizes):
            v=np.clip(eigvalsh(cov[:2*n,:2*n],check_finite=False),0,1)
            entropy[j]+= weight*np.sum(-xlogy(v,v)-xlogy(1-v,1-v))
    s=dict(zip(sizes,entropy))
    return {(l,k):2*s[(k+1)*l]-s[k*l]-s[(k+2)*l] for l in ells for k in ASPECTS}


if __name__=="__main__":
    rows=[]
    for m,ax in [(m,1.) for m in MASSES]+[(-1.,.7)]:
        lengths=(1,2,3,4,5,6,7,8,10,12,14,16,18,20,24)
        coarse=direct(m,48,256,lengths,ax)
        fine=direct(m,96,512,lengths,ax)
        for (l,k),v in fine.items():
            r=dict(mass=m,ax=ax,ell=l,k=k,b=l*k,density=v,coarse=coarse[l,k])
            r["allowance"]=max(2e-12,4*abs(v-coarse[l,k]))
            r["resolved"]=int(v>3*r["allowance"])
            rows.append(r)
        write("bulk_direct.csv",rows)
