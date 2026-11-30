from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"src"),str(ROOT/"scripts")]
from hankel import kernels,measures,projector_coefficients
from hp_contour import connected
from normal_bounds import bound
from warped_quadrature import warped_mesh


def test_folded_identity_and_transverse_orientation():
    k=np.array([-.739,.435,2.13])
    L=32
    p=projector_coefficients(k,-1.5,256)
    idx=np.arange(L)
    c=p[:,(idx[:,None]-idx)%256].transpose(0,1,3,2,4).reshape(3,2*L,2*L)
    R=np.array([[0,-1.],[1.,0.]])
    h=(p[:,idx[:,None]+idx+1]@R).transpose(0,1,3,2,4).reshape(3,2*L,2*L)
    assert np.max(abs(h-h.transpose(0,2,1)))<4e-15
    # The second boundary of the Toeplitz section changes its lower-right rows.
    # In the left boundary block the difference decays with distance to that edge.
    assert np.max(abs((c-c@c-h@h)[:,:4,:4]))<1e-13
    assert np.max(abs((c@h-h@c)[:,:4,:4]))<2e-14


def test_local_quarter_symbols_against_finite_covariance():
    for mass,k in [(-1.5,.27),(-1.,1.93),(-.5,-2.02)]:
        L=40
        spec=measures([k],mass,26,256)
        # Compare against the directly diagonalized density on a wide strip at a
        # nonexceptional ky. The finite Hermitian eigensolver loses small modes.
        ix=np.arange(L)
        pk=projector_coefficients(np.array([k]),mass,256)
        c=pk[0,(ix[:,None]-ix)%256].transpose(0,2,1,3).reshape(2*L,2*L)
        p,V=np.linalg.eigh(c)
        use=(p>1e-11)&(p<1-1e-11)
        p=p[use]
        w=V[0,use]**2
        for s in (0.,1.3):
            x,z,_,_=kernels(spec,s)
            phase=np.exp(1j*s*(np.log1p(-p)-np.log(p)))
            expected=[np.sum(2*w*p**a*(1-p)**(1-a)*phase) for a in (.25,.75)]
            np.testing.assert_allclose([x[0],z[0]],expected,atol=2e-5,rtol=0)


def test_singular_contact_and_pure_support():
    spec=measures([0.],-1.,12,96)
    x,z,a,c=kernels(spec,7.)
    # One maximally mixed orbital across the physical bond, physical probe weight 1/2.
    np.testing.assert_allclose([x[0],z[0],a,c],[.5,.5,0.,.5],atol=1e-7)
    assert np.isfinite(connected(x,z,a,c)[0]).all()


def test_warped_measure_and_uniform_normal_bound():
    for mass in (-1.,-.5):
        k,w=warped_mesh(mass,1536,.371)
        assert abs(w.sum()-1)<2e-15
        assert abs(w@np.exp(5j*k))<2e-15
        spec=measures(np.linspace(-np.pi,np.pi,35),mass,16,128)
        assert spec.hankel_leak.max()<bound(mass,16,128)[0]
