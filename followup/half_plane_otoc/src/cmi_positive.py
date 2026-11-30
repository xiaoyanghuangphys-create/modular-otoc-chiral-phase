"""Cancellation-free CMI bracket using the exterior of a finite strip as a linear system."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import solve_triangular

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cmi_halfline import factors, symbol


def conjugate_solve(matrix_k, rhs, mask, t, steps):
    """Trace lower, upper, and baseline from two scaled independent CG columns."""
    def apply(x):
        z=np.fft.ifft(matrix_k @ np.fft.fft(x,axis=0),axis=0)
        z[~mask]=0
        return z
    def norms(x):
        return np.einsum("kxi,kxi->i",x.conj(),x).real
    z=np.zeros_like(rhs)
    residual=rhs.copy()
    direction=residual.copy()
    sqnorm=norms(residual)
    for _ in range(steps):
        prod=apply(direction)
        curvature=np.einsum("kxi,kxi->i",direction.conj(),prod).real
        if np.any(curvature<=0) or np.any(sqnorm<=0):
            break
        step=sqnorm/curvature
        z+=step*direction
        residual-=step*prod
        newnorm=norms(residual)
        direction=residual+(newnorm/sqnorm)*direction
        sqnorm=newnorm
    # Evaluate true residual and the trial energy; exact arithmetic yields a
    # bracket for any trial z, even an unconverged CG iterate.
    res=rhs-apply(z)
    estimate=np.vdot(z,rhs+res).real
    b=t/(1+t)
    hi=estimate+norms(res).sum()/b
    lo=max(estimate, norms(rhs).sum())  # H_EE <= I as a separate trial estimate
    # If the Ritz residual grows at a difficult t, use the zero-trial bound.
    hi=min(hi,norms(rhs).sum()/b)
    upper=min(-np.log1p(-hi) if 0<=hi<1 else np.inf,2*np.log1p(1/t))
    return lo, upper


def ext_profile(pk, width, radii, order, steps, low=-57., step=3.):
    eigvec=[factors(pk,width,band) for band in (1,0)]
    ly=pk.shape[1];d=2*width
    distance=np.minimum(np.arange(ly),ly-np.arange(ly))[:,None]+np.arange(d)[None,:]//2
    if max(radii)>=width:
        raise ValueError("Right section must contain the full graph ball")
    masks=[distance>e for e in radii]
    nodes,weights=np.polynomial.legendre.leggauss(order)
    logt=(np.arange(low,0.,step)[:,None]+step/2*(nodes+1)).ravel()
    scale=np.exp(logt)
    scales=np.r_[scale,2/(nodes+1)]
    ws=np.r_[np.tile(step/2*weights,len(scale)//order)*scale,2*weights/(nodes+1)**2]
    # Quadrature errors are assessed by refinement. Omitted interval bound
    # integrates both particle/hole signs and the two-dimensional core.
    out=np.zeros((len(radii),2))
    for ev,u in eigvec:
        adj=u.swapaxes(-1,-2).conj()
        for t,wt in zip(scales,ws):
            hk=(u*(t/(t+ev))[:,None,:])@adj
            col=np.fft.ifft(hk[:,:,:2],axis=0)
            core=.5*(col[0,:2]+col[0,:2].conj().T)
            L=np.linalg.cholesky(core)
            rhs=col.reshape(-1,2)@np.linalg.inv(L.conj().T)
            rhs=rhs.reshape(ly,d,2)
            for i,mask in enumerate(masks):
                source=rhs.copy();source[~mask]=0
                out[i]+=wt*np.array(conjugate_solve(hk,source,mask,t,steps))
    omitted=4*np.exp(low)*(1-low+np.exp(low))
    out[:,1]+=omitted
    return out,omitted
