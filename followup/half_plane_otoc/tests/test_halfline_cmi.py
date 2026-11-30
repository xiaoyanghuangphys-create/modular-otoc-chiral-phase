from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/"src"))
from cmi_halfline import symbol, halfline_bounds, profile, local_measure
from cmi_resolvent import quadrature, transform
from chiral_modular.edge_resolvent import strip_measure


def test_halfline_brackets_an_independent_intermediate_strip():
    # Right width 3 and the upper bound from two exterior layers bracket
    # the exact width-8 target on this 24-cell transverse torus.
    pk = symbol(24, 18, -1.5, twist=.23)
    order = 8
    lo, hi, _ = halfline_bounds(pk, 3, (order,))[order]
    target = transform(strip_measure(pk, 8), order)
    _, _, u, _, _ = quadrature(order)
    for L, U, exact in zip(lo, hi, target):
        # Extremely small t is sensitive to endpoints in the independent dense eigensolve.
        t=quadrature(order)[0]; keep=t>1e-8
        for a,b in [(L,exact),(exact,U)]:
            assert np.linalg.eigvalsh((b[0]-a[0])[keep]).min()>-1e-9
            assert np.linalg.eigvalsh(b[1]-a[1]).min()>-2e-13
            assert np.max(np.abs(a[2]-b[2]))<1e-13
    local=local_measure(np.fft.ifft2(pk,axes=(0,1)), 3, 2, .23)[0]
    from cmi_resolvent import difference
    exact=float(difference(target,transform(local,order),order)[0].sum())
    a,b=profile({order:(lo,hi,0)},local,order)
    assert a<exact<b


def test_neumann_remainder_for_opposite_side_map():
    from cmi_halfline import invert_opposite
    order=8
    t,_,u,_,_=quadrature(order)
    probs=np.array([.17,.83]); weights=np.array([.3,.7])
    def diag(v):return np.asarray(v)[...,None,None,None]*np.eye(2)
    small=diag((t[:,None]/(t[:,None]+probs))@weights)
    rem=diag((probs**2/(1+u[:,None]*probs))@weights)
    first=diag(probs@weights)
    _,second,target_first=invert_opposite(small,rem,first,order)
    expected=1/(1+u)/((1/(1+u[:,None]*probs))@weights)
    approx=1-u*target_first[0,0,0]+u**2*second[:,0,0,0]
    np.testing.assert_allclose(approx,expected,atol=3e-15,rtol=0)


def test_exterior_variational_bracket_against_exact_logdet():
    from cmi_positive import conjugate_solve
    rng=np.random.default_rng(127)
    r=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    u=np.linalg.qr(r)[0]
    t=.2
    mat=(u*np.array([.18,.61,.95]))@u.conj().T
    rhs=(rng.normal(size=(3,2))+1j*rng.normal(size=(3,2)))*.02
    exact=-np.linalg.slogdet(np.eye(2)-rhs.conj().T@np.linalg.solve(mat,rhs))[1]
    lo,hi=conjugate_solve(mat[None],rhs[None],np.ones((1,3),dtype=bool),t,2)
    assert 0<lo<exact<hi


def test_positive_completion_at_matched_finite_geometry():
    from cmi_completion import completion_bounds
    from cmi_resolvent import difference
    pk=symbol(22,18,-1.5,twist=.23)
    local=local_measure(np.fft.ifft2(pk,axes=(0,1)),5,3,.23)[0]
    target=transform(strip_measure(pk,5),12)
    expected=difference(target,transform(local,12),12)[0].sum()
    values,_=completion_bounds(pk,5,[3],8,-42.)
    lo,hi=values[0]
    assert lo-3e-11<=expected<=hi+3e-11
    assert hi-lo<expected*.002


def test_positive_axial_width_spread():
    sys.path.insert(0,str(HERE/"scripts"))
    from run_cmi_width_defect import defect
    pk=symbol(12,24,-1.5,twist=.31)
    brackets=halfline_bounds(pk,5,(8,))
    local=local_measure(np.fft.ifft2(pk,axes=(0,1)),3,2,.31)[0]
    lo,hi=profile(brackets,local,8)
    direct,_,_,_=defect(pk,5,8,low=-48)
    assert direct>0
    np.testing.assert_allclose(hi-lo,direct,rtol=2e-9,atol=2e-14)
