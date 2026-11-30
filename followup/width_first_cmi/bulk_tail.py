"""Pure-fiber exterior mutual information, with stable occupied-orbital whitening."""
import argparse

import numpy as np
from scipy.linalg import svd

from bulk import ASPECTS, write

LENGTHS = (1,2,3,4,5,6,7,8,10,12,14,16,18,20,24,28,32,36,40,48,64)


def nodes(cut,order):
    z,w = np.polynomial.legendre.leggauss(order)
    edges=np.arange(-cut,1,4.)
    t=np.exp((edges[:-1,None]+2*(z+1)).ravel())
    y=(1+z)/2
    return np.r_[t,1/y], np.r_[np.tile(2*w,len(edges)-1)*t,w/(2*y*y)]


def spinors_lags(kx,m,ny,h,max_gap,shift_fraction,ax):
    ky=2*np.pi*np.arange(ny)/ny
    x=ax*np.sin(kx)
    a=m+np.cos(kx)
    def proj(q):
        z=a+np.cos(q)
        y=np.sin(q)
        e=np.sqrt(x*x+y*y+z*z)
        p=np.zeros((ny,2,2),complex)
        p[:,0,0]=(1-z/e)/2
        p[:,1,1]=(1+z/e)/2
        p[:,0,1]=-(x-1j*y)/(2*e)
        p[:,1,0]=-(x+1j*y)/(2*e)
        return p
    u=np.linalg.eigh(proj(ky))[1][:,:,-1]
    phase=np.exp(1j*np.arange(h)[:,None]*ky)/np.sqrt(ny)
    restricted=(phase[:,None,:]*u.T[None,:,:]).reshape(2*h,ny)
    U,s,vh=svd(restricted,full_matrices=False,check_finite=False,lapack_driver="gesvd")
    # Distance to the nearest complex-ky branch point of the fiber.
    kappa=np.arccosh(max(1.,(1+x*x+a*a)/(2*abs(a)))) if abs(a)>1e-14 else 6.
    shift=min(2.,shift_fraction*kappa)
    index=np.arange(max_gap+2*h+1)
    lags=np.fft.ifft(proj(ky+1j*shift),axis=0)[:len(index)]*np.exp(-shift*index)[:,None,None]
    return U,s,vh,lags


def mutual_many(kx,m,ny,h,seps,t,wt,shift,threshold,ax):
    u,s,vh,lags=spinors_lags(kx,m,ny,h,max(seps),shift,ax)
    index=np.arange(h)
    delta=h + index[:,None] - index
    pairs = np.multiply.outer(s,s)
    ev = s*s
    a=ev[:,None]
    b=ev[None,:]
    # Integral of the quadratic logdet term. The divided difference also
    # covers repeated occupations within floating-point tolerance.
    with np.errstate(divide="ignore",invalid="ignore"):
        loewner=np.where(abs(a-b)>1e-8*np.maximum(a,b),
                         a*b*(np.log(a)-np.log(b))/(a-b), (a+b)/2)
    floor=2e-16
    loewner=np.where(np.isfinite(loewner),loewner,0)
    norm=s/np.sqrt(ev+t[:,None])
    # In the small-occupation subspaces use normalized Bloch wave functions.
    # FFT of their overlap gives the cross correlations without division by s_i s_j.
    overlaps=np.fft.ifft(vh[:,None,:]*vh.conj()[None,:,:],axis=2) * ny
    result=[]
    for gap in seps:
        raw=lags[delta+gap].transpose(0,2,1,3).reshape(2*h,2*h)
        scale=np.linalg.norm(raw)
        # Both matrices represent U^dagger P_right,left U. The real-space
        # kernel has exponentially small absolute error after contour shift.
        physical=u.conj().T@raw@u
        ov=overlaps[:,:,h+gap].copy()
        mask=pairs>max(scale,1e-300)
        ov[mask]=physical[mask]/pairs[mask]
        # A singular-vector accurate to machine precision can have absolute
        # leakage into a nominally empty subspace. Those directions have weight
        # below the squared machine-precision scale in the physical integral.
        ov[s<floor,:]=0
        ov[:,s<floor]=0
        base=np.sum(abs(ov)**2*loewner)
        K=norm[:,:,None]*ov[None,:,:]*norm[:,None,:]
        # For small trace use the bound on the uncomputed log-determinant
        # remainder, starting at fourth order. Only substantial nodes need SVD.
        tr=np.einsum('tij,tij->t',K.conj(),K).real
        small=tr<threshold
        qs=tr[small]
        bound=np.sum(wt[small]*qs**2/(2*(1-qs)))
        correction=0.
        if np.any(~small):
            sig=np.linalg.svd(K[~small],compute_uv=False)
            sq=sig*sig
            # Near-unit canonical correlations can saturate at the very lowest
            # quadrature nodes. The full omitted-node budget is tracked.
            cap=np.any(sq>=1-1e-12,axis=1)
            square=sq[~cap]
            correction=np.sum(wt[~small][~cap]*np.sum(-np.log1p(-square)-square,axis=1))
            tc=t[~small][cap]
            bound+=np.sum(wt[~small][cap]*(2*h)*np.log1p(1/tc))
        result.append((2*(base+correction),2*bound))
    return np.array(result)


def run(m,nx,ny,h,order,cut,shift,threshold,maxgap,ax=1.,only_ell=None):
    t,wt=nodes(cut,order)
    ellk=[(ell,k) for ell in LENGTHS for k in ASPECTS if k*ell<=maxgap and (only_ell is None or ell==only_ell)]
    # The larger-gap terms past maxgap can still influence tiny values, so
    # compute all three gaps; taper no physical contributions.
    seps=sorted({i*ell for ell,k in ellk for i in (k,k+1,k+2)})
    if max(seps)+2*h>=ny//2:
        raise ValueError("increase longitudinal circumference")
    mean=np.zeros((len(seps),2))
    for ix in range(nx//2+1):
        kx=2*np.pi*ix/nx
        weight=(1 if ix in (0,nx//2) else 2)/nx
        mean+=weight*mutual_many(kx,m,ny,h,seps,t,wt,shift,threshold,ax)
    result={}
    sm=dict(zip(seps,mean))
    for l,k in ellk:
        a,b,c=(sm[i*l] for i in (k,k+1,k+2))
        result[l,k]=(a[0]-2*b[0]+c[0], a[1]+2*b[1]+c[1],a[0])
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mass",type=float,required=True)
    p.add_argument("--ax",type=float,default=1.)
    p.add_argument("--nx",type=int,default=64)
    p.add_argument("--ny",type=int,default=512)
    p.add_argument("--h",type=int,default=16)
    p.add_argument("--order",type=int,default=6)
    p.add_argument("--cut",type=int,default=64)
    p.add_argument("--maxgap",type=int,default=32)
    p.add_argument("--shift",type=float,default=.6)
    p.add_argument("--threshold",type=float,default=.005)
    p.add_argument("--only-ell",type=int)
    p.add_argument("--tag",default="base")
    a=p.parse_args()
    vals=run(a.mass,a.nx,a.ny,a.h,a.order,a.cut,a.shift,a.threshold,a.maxgap,a.ax,a.only_ell)
    suffix="" if a.ax==1. else f"_ax{a.ax:g}"
    write(f"bulk_{a.tag}_m{a.mass:g}{suffix}.csv",[dict(mass=a.mass,ax=a.ax,ell=l,k=k,b=k*l,density=v,
        quadrature_remainder=err,mutual_b=mi) for (l,k),(v,err,mi) in vals.items()])

if __name__=="__main__":
    main()
