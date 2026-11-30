"""Independent real-axis interlacing check of the W=44 long-buffer result."""
import os
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import sys
import csv
import numpy as np
from scipy.special import xlogy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from chiral_modular.edge_resolvent import spectral_measure,strip_measure
from chiral_modular.models import projector_k,real_kernel,take_cov
from chiral_modular.static import entropy,neighborhood_distances


def binary_entropy(v):
    return -xlogy(v,v)-xlogy(1-v,1-v)


def rank_two_increment(measure,tol=1e-15):
    """Tr f(C)-Tr f(C without core), using the Hermitian inertia at real energies.

    PH symmetry for deletion of both orbitals permits the positive-energy and
    negative-energy parts of the integral to be evaluated on [0,1/2] together.
    Between consecutive distinct poles, both eigenvalues of [(C-x)^-1]_A
    increase. Their sign changes determine the deleted-principal-minor levels.
    """
    lam,weights=measure
    vals,inv=np.unique(lam,return_inverse=True)
    w=np.column_stack((weights[:,0].real,weights[:,3].real,
                       weights[:,1].real,weights[:,1].imag))
    sums=np.column_stack([np.bincount(inv,weights=w[:,j]) for j in range(4)])
    poles=np.unique(np.r_[tol,vals[(vals>tol)&(vals<.5)],.5])
    a,b=poles[:-1],poles[1:]
    answer=0.
    for eig_sign in (-1,1):
        roots=[]
        for start in range(0,len(a),32):
            end=min(start+32,len(a))
            lo=a[start:end].copy()
            hi=b[start:end].copy()
            for _ in range(55):
                mid=lo+(hi-lo)/2
                moving=(mid>lo)&(mid<hi)
                if not np.any(moving): break
                x=mid[moving]
                terms=(1/(vals[None,:]-x[:,None]))@sums
                aa,bb,re,im=terms.T
                # Determine the two eigenvalue signs from trace and determinant,
                # avoiding cancellation in trace minus the spectral radius.
                tr=aa+bb; det=aa*bb-re*re-im*im
                positive=((tr>0)&(det>0)) if eig_sign==-1 else ((tr>0)|(det<0))
                indices=np.flatnonzero(moving)
                hi[indices[positive]]=x[positive]
                lo[indices[~positive]]=x[~positive]
            roots.append(.5*(lo+hi))
        roots=np.concatenate(roots)
        answer+=np.sum((binary_entropy(b)-binary_entropy(roots))-
                       (binary_entropy(roots)-binary_entropy(a)))
    # Omitting 0..tol costs at most 2 f(tol), since |2 xi-2|<=2.
    return float(answer),2*float(binary_entropy(tol))


def run():
    with (ROOT/"data"/"static_interlacing.csv").open("w") as f:
        wr=csv.writer(f)
        wr.writerow(["Lx","Ly","W","ell","tol","deltaS_R","deltaS_AB","cmi","cmi_quadrature",
                     "abs_difference","endpoint_error_bound","direct_deltaS_AB"])
        for lx,ly,w,ells in [(12,16,5,(2,5)),(96,144,44,(20,40))]:
            p=projector_k(lx,ly,-1)
            kernel=real_kernel(p)
            full=strip_measure(p,w)
            sites=np.array([(x,y) for x in range(w) for y in range(ly)])
            d=neighborhood_distances(sites,[(0,0)],lx,ly)
            from chiral_modular.edge_resolvent import integrated_cmi
            df,ef=rank_two_increment(full)
            for ell in ells:
                cov=take_cov(kernel,sites[d<=ell])
                local=spectral_measure(cov,[0,1])
                dl,el=rank_two_increment(local)
                dense=entropy(cov)-entropy(cov[2:,2:])
                val=dl-df
                quad=integrated_cmi(full,local,16)
                wr.writerow([lx,ly,w,ell,1e-15,df,dl,val,quad,abs(val-quad),ef+el,dense])
                f.flush()
                print(lx,w,ell,val,quad,dense-dl,flush=True)


if __name__=="__main__":run()
