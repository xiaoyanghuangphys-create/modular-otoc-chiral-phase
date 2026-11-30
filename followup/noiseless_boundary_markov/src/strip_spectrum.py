"""Separate particle and hole band-factor SVDs on an open strip."""
import numpy as np
from scipy.linalg import svd


def special_momenta(m, ax=1., atomic=False):
    """Nonnegative rational-slice momenta; add their negatives modulo 2pi."""
    if atomic:
        return []
    if ax == 1.:
        candidates = [-m]
    elif 0 < ax < 1.:
        beta = 1 - ax**2
        disc = beta * (1 + ax**2 - ax**2 * m**2)
        if disc < 0:
            return []
        candidates = [-ax**2 * m + sign * np.sqrt(disc) for sign in (-1, 1)]
    elif ax > 1:
        return []
    else:
        raise ValueError("positive x hopping required")
    return sorted(set(float(np.arccos(np.clip(x, -1., 1.))) for x in candidates if abs(x) <= 1.))


def band_factors(m, ax, tau, ky, width, nx, atomic=False):
    if nx < 2*width:
        raise ValueError("transverse quadrature needs at least 2W samples")
    k = 2*np.pi * np.arange(nx)/nx
    z = np.ones(nx) if atomic else m + np.cos(ky) + np.cos(k)
    off = np.zeros(nx) if atomic else ax*np.sin(k) - 1j*tau*np.sin(ky)
    h = np.empty((nx,2,2),complex)
    h[:,0,0], h[:,1,1] = z, -z
    h[:,0,1], h[:,1,0] = off, off.conj()
    spin = np.linalg.eigh(h)[1]
    phase=np.exp(1j*np.arange(width)[:,None]*k)/np.sqrt(nx)
    return tuple((phase[:,:,None]*spin[None,:,:,i]).transpose(0,2,1).reshape(2*width,nx)
                 for i in range(2))


def strip_svd(m,ax,tau,ky,width,nx,atomic=False):
    """Squared singular values from each factor, in ascending order independently."""
    probs=[]; vectors=[]
    for f in band_factors(m,ax,tau,ky,width,nx,atomic):
        u,s,_=svd(f,full_matrices=False,lapack_driver='gesvd',check_finite=False)
        probs.append(s[::-1]**2)
        vectors.append(u[:,::-1])
    return np.array(probs),np.array(vectors)


def compact_vector(m,ax,tau,ky,sign):
    """Normalized two-cell vector in the original orbital basis, at a rational slice."""
    b=-tau*np.sin(ky); a=m+np.cos(ky)
    # In the (sigma_y negative, positive) basis, z=exp(-ikx).
    if ax==1:
        primitive=np.array([[sign*np.sqrt(1+b*b)+b,0.],[0.,1.]],complex)
    else:
        beta=1-ax**2
        if beta<=0 or not np.isclose(ax**2*a**2,beta*(b**2+ax**2),atol=1e-12):
            raise ValueError('not a rational slice')
        kappa=np.sign(a)*np.sqrt(beta)
        h0=a/kappa
        polyp=np.array([sign*kappa/2,sign*h0+b,sign*kappa/2])
        polyq=np.array([(1+ax)/2,a,(1-ax)/2])
        rp=np.roots(polyp);rq=np.roots(polyq)
        i,j=np.unravel_index(abs(rp[:,None]-rq).argmin(),(2,2))
        divisor=[1,( -rp[i]-rq[j])/2]
        primitive=np.column_stack((np.polydiv(polyp,divisor)[0][::-1],
                                   np.polydiv(polyq,divisor)[0][::-1]))
    basis=np.array([[1,1],[-1j,1j]])/np.sqrt(2)
    out=primitive @ basis.T
    return out/np.linalg.norm(out)
