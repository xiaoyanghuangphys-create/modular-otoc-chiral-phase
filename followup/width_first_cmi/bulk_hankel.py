"""Direct strip-entropy density using the leakage singular values of a pure fiber."""
import numpy as np
from scipy.linalg import svdvals
from scipy.special import xlogy

from bulk import ASPECTS, MASSES, write
from chiral_modular.models import projector_k


def scan(m,ax,nx,ny,extent,lengths):
    sizes=sorted({j*l for l in lengths for k in ASPECTS for j in (k,k+1,k+2)})
    if max(sizes)+extent>=ny//2:
        raise ValueError("Longitudinal mesh wraps the requested leakage blocks.")
    kernel=np.fft.ifft(projector_k(nx,ny,m,anisotropy=ax),axis=1).real
    entropies=np.zeros((nx//2+1,len(sizes)))
    for ix in range(nx//2+1):
        lag=kernel[ix]
        for j,n in enumerate(sizes):
            interior=np.arange(n)
            exterior=np.r_[np.arange(-extent,0),np.arange(n,n+extent)]
            delta=interior[:,None]-exterior
            cross=lag[delta].transpose(0,2,1,3).reshape(2*n,4*extent)
            s=svdvals(cross,check_finite=False)
            # If s²=v(1-v), binary entropy can use the lower of v and 1-v.
            low=2*s*s/(1+np.sqrt(np.maximum(0.,1-4*s*s)))
            entropies[ix,j]=np.sum(-xlogy(low,low)-xlogy(1-low,1-low))
    index={n:j for j,n in enumerate(sizes)}
    w=np.ones(nx//2+1)*2/nx
    w[[0,-1]]/=2
    return {(l,k):w@(2*entropies[:,index[(k+1)*l]]-entropies[:,index[k*l]]
                     -entropies[:,index[(k+2)*l]]) for l in lengths for k in ASPECTS}


if __name__=="__main__":
    rows=[]
    lengths=(1,2,3,4,5,6,7,8,10,12,14,16,18,20,24)
    for m,ax in [(m,1.) for m in MASSES]+[(-1.,.7)]:
        coarse=scan(m,ax,96,768,36,lengths)
        nx=384 if m==-.5 else 192
        fine=scan(m,ax,nx,1024,48,lengths)
        rows.extend(dict(mass=m,ax=ax,ell=l,k=k,b=l*k,density=v,coarse=coarse[l,k],nx=nx)
                    for (l,k),v in fine.items())
        write("bulk_hankel.csv",rows)
