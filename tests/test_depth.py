import numpy as np
from scipy import linalg
from chiral_modular.dynamics import Cylinder, entanglement_energy
from chiral_modular.models import real_kernel, take_cov, projector_k


def test_noise_depth_matches_dense_commutator():
    lx, ly, w, p, s, y = 8, 12, 3, .05, 2.5, -3
    pk = projector_k(lx, ly, -1)
    cyl = Cylinder(pk,w,noise=p)
    v = cyl.source(0,'orb1')[:,:,0]
    phase = np.exp(1j*s*entanglement_energy(cyl.e,1e-14))
    z = abs(np.fft.ifft(np.sum(abs(v)**2*phase,axis=1))[y])
    sites = [(i,j) for i in range(w) for j in range(ly)]
    c = (1-p)*take_cov(real_kernel(pk),sites)+p/2*np.eye(2*len(sites))
    n,v = linalg.eigh(c)
    full = (v * np.exp(1j*s*(np.log1p(-n)-np.log(n)))) @ v.conj().T
    u = full[:,0]
    static = np.eye(len(n),dtype=complex)
    target = 2*(y%ly)
    static[target,target] = -1
    reflection = np.eye(len(n))-2*np.outer(u,u.conj())
    comm = reflection@static-static@reflection
    assert abs(z-abs(u[target])) < 1e-13
    assert abs(linalg.svdvals(comm)[0]-4*z*np.sqrt(1-z*z)) < 1e-13
