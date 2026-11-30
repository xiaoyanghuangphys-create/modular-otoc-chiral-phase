from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from strip_rays import real_occupied_factor, spectrum, kernels, moments


def direct_covariance(k, width, nx, mass):
    x=2*np.pi*np.arange(nx)/nx
    h=np.zeros((nx,2,2),complex)
    h[:,0,0]=mass+np.cos(x)+np.cos(k)
    h[:,1,1]=-h[:,0,0]
    h[:,0,1]=np.sin(x)-1j*np.sin(k)
    h[:,1,0]=h[:,0,1].conj()
    gauge=np.diag([1.,1j])
    _,evec=np.linalg.eigh(h)
    lower=evec[:,:,0] @ gauge.conj()
    whole=np.einsum("kx,ky->kxy",lower,lower.conj())
    blocks=np.fft.ifft(whole,axis=0)
    idx=np.arange(width)
    return blocks[idx[:,None]-idx[None,:]].transpose(0,2,1,3).reshape(2*width,2*width)


def test_real_spinor_factor_matches_compression():
    for k in (-1.2,.1,2.3):
        f=real_occupied_factor([k],5,64,-.5)[0]
        np.testing.assert_allclose(f@f.T,direct_covariance(k,5,64,-.5),atol=4e-15)


def test_symmetry_reduction_matches_direct_both_phases_and_twist():
    ny,nx,twist,m,s=64,72,.367,-1.5,2
    sigma,wp,wh=spectrum(m,2,nx,ny,twist)
    a,c=moments(sigma,wp,wh)
    x,z,u,*_=kernels(sigma,wp,wh,s,twist)
    ks=2*np.pi*(np.arange(ny)+twist)/ny
    cov=np.stack([direct_covariance(k,2,nx,m) for k in ks])
    p,V=np.linalg.eigh(cov)
    weights=abs(V[:,0,:])**2
    phase=np.exp(1j*s*(np.log1p(-p)-np.log(p)))
    assert abs(a-(1-2*(weights*p).sum()/ny))<2e-14
    assert abs(c-2*(weights*np.sqrt(p*(1-p))).sum()/ny)<2e-14
    for weight,actual in [(2*p**.25*(1-p)**.75,x),(2*p**.75*(1-p)**.25,z),(1,u)]:
        for y in (-3,0,4):
            expected=np.sum(weights*phase*weight*np.exp(1j*ks*y)[:,None])/ny
            np.testing.assert_allclose(actual[y],expected,atol=8e-14)


def test_kernel_static_ordinary_identity_and_phase_budget():
    sigma,wp,wh=spectrum(-1.,8,64,96,.31)
    _,_,u,ex,ez,eu=kernels(sigma,wp,wh,0.,.31)
    expected=np.zeros(len(u));expected[0]=1
    np.testing.assert_allclose(u,expected,atol=2e-14)
    assert (ex,ez,eu)==(0,0,0)


def test_success_status_with_nonfinite_singular_vectors_uses_fallback(monkeypatch):
    import strip_rays
    original=strip_rays.dgesdd
    calls=[]
    def contaminated(matrix,full_matrices=False):
        left,values,right,info=original(matrix,full_matrices=full_matrices)
        if not calls:
            left[0,0]=np.nan
        calls.append(1)
        return left,values,right,info
    monkeypatch.setattr(strip_rays,"dgesdd",contaminated)
    sig,wp,wh=strip_rays.spectrum(-1.5,4,48,8,.31)
    assert np.isfinite(sig).all()
    np.testing.assert_allclose((wp+wh).sum(axis=1),1,atol=2e-14)
