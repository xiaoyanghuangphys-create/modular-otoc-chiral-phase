import itertools
import numpy as np
from chiral_modular.models import band_invariants, projector_k, real_kernel, take_cov
from chiral_modular.static import RegionEntropies, neighborhood_distances, entropy


def test_direct_tight_binding_projector_and_chern():
    Lx,Ly=4,6
    sites=list(itertools.product(range(Lx),range(Ly)))
    sx=np.array([[0,1],[1,0]])
    sy=np.array([[0,-1j],[1j,0]])
    sz=np.diag([1,-1])
    h=np.kron(np.eye(len(sites)),-sz).astype(complex)
    for a,(x,y) in enumerate(sites):
        for target,op in [(((x+1)%Lx,y),sx),((x,(y+1)%Ly),sy)]:
            b=sites.index(target)
            t=(sz-1j*op)/2
            h[2*a:2*a+2,2*b:2*b+2]+=t
            h[2*b:2*b+2,2*a:2*a+2]+=t.conj().T
    w,u=np.linalg.eigh(h)
    p=u[:,w<0]@u[:,w<0].conj().T
    c=take_cov(real_kernel(projector_k(Lx,Ly,-1)),sites)
    assert np.max(abs(p-c))<5e-14
    assert np.max(abs(c-c.conj().T))<2e-15
    assert np.max(abs(c@c-c))<5e-15
    assert abs(c.trace()-len(sites))<1e-12
    for m,params,expected in [(-1,{},1),(1,{},-1),(3,{},0),(-1,dict(reflect=True),-1),
                              (-1,dict(anisotropy=.7),1),(3,dict(atomic=True),0)]:
        chern,gap=band_invariants(40,40,m,**params)
        assert chern==expected and gap>1.39


def test_entropy_information_and_complement():
    for params in ({},{"atomic":True}):
        k=real_kernel(projector_k(4,6,-1,**params))
        s=RegionEntropies(k,4,pure_parent=False)
        d=neighborhood_distances(s.coords,[(0,0)],4,6,periodic_x=True)
        q=s.profile(d,0,1)
        assert abs(q["mi"]-q["cmi"])<2e-12
        assert q["cmi"]>=-1e-12
        if params:
            assert abs(q["mi"])<1e-12
        p=RegionEntropies(k,4,pure_parent=True).profile(d,0,1)
        assert abs(p["mi"]-q["mi"])<2e-12
    assert abs(entropy(.5*np.eye(5))-5*np.log(2))<1e-14
    # Three one-particle natural occupations; explicit eight Fock probabilities.
    v=np.array([.07,.51,.86])
    prob=np.array([np.prod(np.where(bits,v,1-v)) for bits in itertools.product((0,1),repeat=3)])
    assert abs(entropy(np.diag(v))+np.sum(prob*np.log(prob)))<5e-15


def test_increment_resolvent_against_dense_entropies():
    from chiral_modular.edge_resolvent import integrated_cmi, spectral_measure, strip_measure
    pk=projector_k(12,16,-1)
    reg=RegionEntropies(real_kernel(pk),5,pure_parent=False)
    d=neighborhood_distances(reg.coords,[(0,0)],12,16)
    full=strip_measure(pk,5)
    for ell in (0,2,5,8):
        local=spectral_measure(take_cov(reg.kernel,reg.coords[d<=ell]),[0,1])
        dense=reg.profile(d,0,ell)["cmi"]
        assert abs(integrated_cmi(full,local,16)-dense)<3e-11
        assert abs(integrated_cmi(full,local,12)-integrated_cmi(full,local,16))<3e-11
