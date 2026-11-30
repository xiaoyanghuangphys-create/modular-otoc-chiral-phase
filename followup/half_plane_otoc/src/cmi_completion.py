"""Positive quadratic minimization for graph-exterior CMI in a finite strip."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cmi_halfline import factors,symbol


def scales(order,low):
    nodes,w=np.polynomial.legendre.leggauss(order)
    t=np.exp((np.arange(low,0.,3)[:,None]+1.5*(nodes+1)).ravel())
    return np.r_[t,2/(1+nodes)],np.r_[t*np.tile(1.5*w,len(t)//order),2*w/(1+nodes)**2]


def bulk_columns(v,e,t):
    w=v[:,:2].conj().swapaxes(-1,-2)
    col=np.fft.ifft(v@((t/(t+e))[:,:,None]*w),axis=0)
    core=col[0,:2]
    L=np.linalg.cholesky(.5*(core+core.conj().T))
    return col@np.linalg.inv(L.conj().T)


def completion_bounds(pk,w,radii,order,low=-57.,trace_only=False):
    ky,d=pk.shape[1],2*w
    t,weights=scales(order,low)
    dist=np.minimum(np.arange(ky),ky-np.arange(ky))[:,None]+np.arange(d)[None,:]//2
    out=np.zeros((len(radii),2))
    for band in (0,1):
        e,v=factors(pk,w,band)
        vt=v.conj().swapaxes(-1,-2)
        q=(v*e[:,None,:])@vt
        kernel=np.fft.ifft(q,axis=0)
        # Process one radius at a time to bound storage. The local covariance
        # is diagonalized once, and all t-dependent right hand sides can share it.
        for j,radius in enumerate(radii):
            inside=dist<=radius
            yy,xx=np.nonzero(inside); ix=np.flatnonzero(inside)
            a=kernel[yy[:,None]-yy,xx[:,None],xx]
            eig,u=eigh(a,driver="evd",check_finite=False,overwrite_a=True)
            eig=np.clip(eig,0,1)
            for k in range(0,len(t),12):
                ts=t[k:k+12]
                rhs=np.stack([bulk_columns(v,e,s) for s in ts])
                rhs[:,inside,:]=0
                # Physical working gauge is periodic in y. pk contains its twist.
                qb=np.fft.ifft(q@np.fft.fft(rhs,axis=1),axis=1)
                g=qb[:,inside,:].transpose(1,0,2).reshape(len(ix),-1)
                vq=u.conj().T@g
                # Smoothness/accuracy of a trial vector is not required for
                # the variational inequalities. This floor damps noisy null
                # modes only in the trial solve. The cost uses the full Q.
                damp=np.maximum(eig[:,None]+np.repeat(ts,2),5e-14)
                z=-(u@(vq/damp)).reshape(len(ix),len(ts),2).transpose(1,0,2)
                for h,s in enumerate(ts):
                    rr=rhs[h]
                    trial=rr.copy();trial[inside]=z[h]
                    vh=vt@np.fft.fft(trial,axis=0)
                    tr=trial.reshape(-1,2)
                    projected=(np.sqrt(e)[:,:,None]*vh).reshape(-1,2)
                    J=tr.conj().T@tr+projected.conj().T@projected/(ky*s)
                    btrial=np.fft.ifft(v@(e[:,:,None]*vh),axis=0)/s
                    residual=trial[inside]+btrial[inside]
                    delta=residual.conj().T@residual
                    def trace_log(eigvals,default):
                        eigvals=np.maximum(eigvals,0)
                        return -np.log1p(-eigvals).sum() if np.max(eigvals)<1 else default
                    # H_EE <= I supplies a second lower bound, and H_EE >=
                    # (t/(1+t)) I supplies an independent, stable upper bound.
                    rr0=rr.reshape(-1,2)
                    zero=np.linalg.eigvalsh(rr0.conj().T@rr0)
                    lo=max(trace_log(np.linalg.eigvalsh(J-delta),0),trace_log(zero,0))
                    hi=min(trace_log(np.linalg.eigvalsh(J),np.inf),
                           trace_log((1+1/s)*zero,np.inf),2*np.log1p(1/s))
                    if trace_only:
                        # Retain the first-run scalar trace bracket for
                        # comparison against the two-eigenvalue refinement.
                        trace_j=np.sum(abs(trial)**2)+np.sum(e[:,:,None]*np.abs(vh)**2)/(ky*s)
                        trace_lo=max(trace_j-np.sum(abs(residual)**2),np.sum(abs(rr)**2),0)
                        zero_cost=np.sum(abs(rr)**2)+np.vdot(rr,qb[h]).real/s
                        trace_hi=max(0,min(trace_j,zero_cost))
                        lo=trace_lo
                        hi=min(-np.log1p(-trace_hi) if trace_hi<1 else np.inf,2*np.log1p(1/s))
                    out[j]+=weights[k+h]*np.array([lo,hi])
    omission=4*np.exp(low)*(1-low+np.exp(low))
    out[:,1]+=omission
    return out,omission
