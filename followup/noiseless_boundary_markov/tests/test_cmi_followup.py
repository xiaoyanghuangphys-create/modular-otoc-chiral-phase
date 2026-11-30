from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE/'src'))
from cmi_resolvent import symbol,local_measure,transform,difference,strip_measure
from chiral_modular.models import take_cov
from chiral_modular.static import entropy


def dense_check(twist):
    lx,ly,w,r=12,18,4,3
    pk=symbol(lx,ly,-.5,twist=twist)
    kernel=np.fft.ifft2(pk,axes=(0,1))
    sites=[(x,y) for x in range(w) for y in range(-ly//2,ly//2)]
    c=take_cov(kernel,sites)
    phase=np.repeat(np.exp(2j*np.pi*twist*np.array(sites)[:,1]/ly),2)
    c=phase[:,None]*c*phase.conj()[None,:]
    d=np.repeat([x+abs(y) for x,y in sites],2)
    def sub(mask):return entropy(c[np.ix_(mask,mask)])
    eta=sub(d<=r)+sub(d!=0)-sub((d<=r)&(d!=0))-entropy(c)
    full=transform(strip_measure(pk,w),16)
    loc=transform(local_measure(kernel,w,r,twist)[0],16)
    bins,td=difference(full,loc,16)
    assert abs(bins.sum()-eta)<4e-11
    assert td.min()>-1e-13


def test_direct_twisted_and_periodic():
    for tw in (0,.5,.173):dense_check(tw)


def test_same_parent_nesting():
    pk=symbol(24,36,-1.)
    k=np.fft.ifft2(pk,axes=(0,1))
    local=transform(local_measure(k,8,3)[0],16)
    e=[difference(transform(strip_measure(pk,w),16),local,16)[0].sum() for w in (4,8,12)]
    assert np.diff(e).min()>-1e-12


def test_full_resolvent_bracket():
    sys.path.insert(0,str(HERE/'scripts'))
    from cmi_brackets import bounds
    pk=symbol(16,24,-1.)
    k=np.fft.ifft2(pk,axes=(0,1))
    c=transform(strip_measure(pk,4),16)
    for ell in (1,5):
        e=difference(c,transform(local_measure(k,4,ell)[0],16),16)[0].sum()
        lb,ub=bounds(pk,4,[ell],12)
        assert 0<lb[0]<e<ub[0]

def test_wide_strip_svd_completes_null_modes():
    sys.path.insert(0,str(HERE/'scripts'))
    from cmi_brackets import factors
    pk=symbol(10,14,-1.5)
    levels,v=factors(pk,6,1)
    assert levels.shape==(14,12) and v.shape==(14,12,12)
    assert np.all(levels[:,-2:]==0)
    for k in [0,3]:
        x=np.arange(6)
        block=np.fft.ifft(pk[:,k],axis=0)[x[:,None]-x].transpose(0,2,1,3).reshape(12,12)
        reconstructed=(v[k]*levels[k])@v[k].conj().T
        assert np.max(abs(block-reconstructed))<3e-14
