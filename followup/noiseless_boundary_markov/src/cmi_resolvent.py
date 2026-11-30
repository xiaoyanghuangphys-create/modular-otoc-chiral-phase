"""One-site edge conditional entropy from the matrix-valued core spectral measure."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1] / "src"))
from chiral_modular.models import projector_k
from chiral_modular.edge_resolvent import strip_measure


def symbol(lx,ly,m,ax=1.,tau=1,twist=0.,atomic=False):
    if not twist:
        return projector_k(lx,ly,m,anisotropy=ax,reflect=tau<0,atomic=atomic)
    kx=2*np.pi*np.arange(lx)[:,None]/lx
    ky=2*np.pi*(np.arange(ly)+twist)[None,:]/ly
    x=ax*np.sin(kx); y=tau*np.sin(ky); z=m+np.cos(kx)+np.cos(ky)
    n=np.sqrt(x*x+y*y+z*z)
    c=np.empty((lx,ly,2,2),complex)
    c[...,0,0]=.5*(1-z/n); c[...,1,1]=.5*(1+z/n)
    c[...,0,1]=-.5*(x-1j*y)/n;c[...,1,0]=c[...,0,1].conj()
    return c


def local_matrix(kernel,width,ell,twist=0.):
    """Build the real-symmetric matrix in the fixed space of sigma_z R_y K.

    Basis coordinates use y>0 for the even combination and y<0 for i times
    the odd combination. Orbital 1 has an additional i. A is the first site.
    Rows are built in blocks to avoid a second full dense matrix.
    """
    lx,ly=kernel.shape[:2]
    if width<1 or width>lx or ell<0 or 2*ell>=ly:
        raise ValueError('The local basis requires a nonempty strip and an unwrapped tangential ball.')
    sites=[(x,0) for x in range(min(width,ell+1))]
    sites+=[(x,y) for x in range(min(width,ell+1)) for d in range(1,ell-x+1) for y in (d,-d)]
    coords=np.repeat(sites,2,axis=0); x,y=coords.T; orb=np.tile([0,1],len(sites))
    phases=np.where(orb==0,1.,1j)
    amp1=np.where(y==0,1.,np.where(y>0,1.,1j)/np.sqrt(2))*phases
    amp2=np.where(y==0,0.,np.where(y>0,1.,-1j)/np.sqrt(2))*phases
    if twist:
        phase=np.exp(2j*np.pi*twist*np.abs(y)/kernel.shape[1])
        # Absorb exp(i*kshift*(y_i-y_j)) into basis amplitudes.
        amp1*=phase.conj()
        amp2*=phase
    a=np.empty((len(y),len(y)),dtype=float,order='F')
    imax=0.
    for lo in range(0,len(y),48):
        sl=slice(lo,min(lo+48,len(y)))
        dx=x[sl,None]-x
        block=0
        for s,amp in ((1,amp1),(-1,amp2)):
            for v,bmp in ((1,amp1),(-1,amp2)):
                dy=s*abs(y[sl,None])-v*abs(y)
                block+=amp[sl,None].conj()*bmp*kernel[dx,dy,orb[sl,None],orb]
        a[sl]=block.real
        imax=max(imax,float(np.max(abs(block.imag))))
    if imax>1e-12: raise ArithmeticError(f"Antiunitary reality mismatch {imax}")
    return a,imax


def local_measure(kernel,width,ell,twist=0.):
    a,imax=local_matrix(kernel,width,ell,twist)
    n,q=eigh(a,driver='evd',check_finite=False,overwrite_a=True)
    # Return to the physical two-orbital basis on the core.
    v=q[:2].T*np.array([1,1j])
    w=(v[:,:,None]*v[:,None,:].conj()).reshape(len(v),4)
    return (np.clip(n,0,1),w),dict(reality_error=imax,min_raw=float(n[0]),max_raw=float(n[-1]))


def quadrature(order):
    x,w=np.polynomial.legendre.leggauss(order)
    edges=np.arange(-48.,.1,3.)
    logt=(edges[:-1,None]+1.5*(x+1)).ravel()
    t=np.exp(logt)
    return t,np.tile(1.5*w,len(edges)-1)*t,(x+1)/2,w/2,edges


def transform(measure,order):
    """Compute bounded local tM and the large-t regular remainder."""
    ev,w=measure;t,_,y,_,_=quadrature(order)
    out=[]
    for v in (ev,1-ev):
        small=np.concatenate([((b[:,None]/(b[:,None]+v))@w).reshape(-1,2,2)
                              for b in np.array_split(t,8)])
        second=((v*v/(1+y[:,None]*v))@w).reshape(-1,2,2)
        out.append((small,second,(v@w).reshape(2,2)))
    return out


def difference(first,second,order):
    """Return signed bin integrals and full node-level tD for each sign."""
    t,ws,y,wl,edges=quadrature(order)
    bins=[];log_signal=[]
    for (a,b,_),(v,z,lin) in zip(first,second):
        ls=np.linalg.slogdet(a)[1]-np.linalg.slogdet(v)[1]
        base=np.eye(2)[None,:,:]-y[:,None,None]*lin+y[:,None,None]**2*z
        d=np.linalg.solve(base,b-z)
        tr=np.trace(d,axis1=1,axis2=2).real
        dlarge=np.log1p(y*y*(tr+y*y*np.linalg.det(d).real))/(y*y)
        bins.append(np.r_[(ws*ls).reshape(len(edges)-1,order).sum(axis=1),wl@dlarge])
        log_signal.append(t*ls)
    return np.array(bins),np.array(log_signal)


def singleton(measure):
    v,w=measure
    a=(v@w).reshape(2,2)
    n,U=np.linalg.eigh(a)
    ww=(U.T[:,:,None]*U.T[:,None,:].conj()).reshape(2,4)
    s=-np.sum(n*np.log(np.maximum(n,1.e-300))+(1-n)*np.log(np.maximum(1-n,1.e-300)))
    return (np.clip(n,0,1),ww),float(s)
