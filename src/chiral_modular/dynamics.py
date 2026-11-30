"""Bounded, low-rank exterior-algebra determinants for modular dynamics.

Columns of every probe matrix span an orthonormal one-particle subspace.
Covariances use C_ij=<c_j^dagger c_i>. A positive Fourier exponent maps
momentum wavefunctions to the real-space one-particle basis.
"""
import numpy as np
from scipy.special import xlogy


def entanglement_energy(occ, cutoff):
    # Cap only the generator. The contour weights always use the original state.
    return np.log(np.maximum(1 - occ, cutoff)) - np.log(np.maximum(occ, cutoff))


def entropy(occ):
    e = np.clip(occ, 0, 1)
    return float(-np.sum(xlogy(e, e) + xlogy(1-e, 1-e)))


def eigcov(cov):
    e, v = np.linalg.eigh(cov)
    return np.clip(e, 0, 1), v


def kernels(occ, q):
    """Kernels for row i, column j of the reduced determinant."""
    w = {}
    for i in range(q):
        p = (i+1) % q
        for j in range(q):
            k = (j-p) % q
            sign = (-1 if j == q-1 else 1) * (-1 if p+k >= q else 1)
            w[i,j] = 2*sign*(1-occ)**((q-1-k)/q) * occ**((k+1)/q)
    return w


def contour(occ, vectors):
    """Compute the exact two- or four-factor contour in the covariance eigenbasis."""
    q = len(vectors)
    weights = kernels(occ, q)
    blocks = [[u.conj().T @ (weights[i,j][:,None] * v)
               for j,v in enumerate(vectors)] for i,u in enumerate(vectors)]
    mat = np.block(blocks)
    sign, logabs = np.linalg.slogdet(np.eye(len(mat)) + mat)
    return sign * np.exp(logabs)


def full_contour(occ, vectors):
    """Direct bounded block determinant for independent implementation checks."""
    n, q = len(occ), len(vectors)
    l, m = (1-occ)**(1/q), occ**(1/q)
    h = np.kron(np.eye(q), np.diag(l)).astype(complex)
    for j,u in enumerate(vectors):
        v = np.eye(n) - 2*u@u.conj().T
        k = (j+1) % q
        h[j*n:(j+1)*n,k*n:(k+1)*n] = (1 if k==0 else -1)*m[:,None]*v
    return np.linalg.det(h)


def orbitals(name):
    columns = {'orb1': [[1],[0]], 'orb2': [[0],[1]], 'onsite': np.eye(2),
               'plus_x': np.array([[1],[1]])/np.sqrt(2),
               'plus_y': np.array([[1],[1j]])/np.sqrt(2),
               'minus_y': np.array([[1],[-1j]])/np.sqrt(2)}
    return np.asarray(columns[name], complex)


class Cylinder:
    def __init__(self, pk, width, noise=0):
        self.width, self.ny = width, pk.shape[1]
        # Transform x only. y remains an independent momentum label.
        dx = np.fft.ifft(pk, axis=0)
        ix = np.arange(width)
        c = dx[ix[:,None]-ix[None,:]].transpose(2,0,3,1,4)
        n = 2*width
        self.c = (1-noise)*c.reshape(self.ny,n,n) + noise*.5*np.eye(n)
        self.e, self.v = eigcov(self.c)
        self.k = 2*np.pi*np.arange(self.ny)/self.ny

    def source(self, depth, probe):
        # Momentum-state coefficients, omitting the common 1/sqrt(ny).
        return self.v[:,2*depth:2*depth+2,:].conj().swapaxes(1,2) @ orbitals(probe)

    def real_cov(self, sites):
        sites = np.asarray(sites)
        x,y = sites.T
        dx = np.fft.ifft(self.c, axis=0).reshape(self.ny,self.width,2,self.width,2)
        blocks = dx[(y[:,None]-y)%self.ny,x[:,None],:,x[None,:],:]
        return blocks.transpose(0,2,1,3).reshape(2*len(sites),2*len(sites))

    def to_modes(self, sites, amps):
        """Embed a small real-space probe and return normalized mode coefficients."""
        a = np.zeros((self.ny,self.width,2,amps.shape[-1]), complex)
        x,y = np.asarray(sites).T
        a[y,x] = amps.reshape(len(sites),2,-1)
        a = np.fft.fft(a, axis=0, norm='ortho').reshape(self.ny,2*self.width,-1)
        return (self.v.conj().swapaxes(1,2) @ a).reshape(-1,amps.shape[-1])


def fixed_source_map(cyl, depth, probe, times, cutoff):
    """Translation-invariant contour for every signed tangential separation.

    Rows run over times, columns are y=0,1,...,Ny-1 (mod Ny). The source at
    y=0 evolves. Translation gives the moved-operator convention at -y.
    """
    u = cyl.source(depth, probe)
    n, r = cyl.ny, u.shape[2]
    e, h = cyl.e, entanglement_energy(cyl.e, cutoff)
    gram = u.conj()[:,:,:,None] * u[:,:,None,:]
    qval = contour(e.ravel(), [u.reshape(-1,r)/np.sqrt(n)]*2)
    weights = kernels(e, 4)
    intra = {}
    cross = {}
    for i in range(4):
        for j in range(4):
            # The positive kernel depends only on the cyclic diagonal.
            d = (j-i) % 4
            if d not in intra:
                wk = np.abs(weights[i,j])
                g = gram * wk[:,:,None,None]
                if d % 2:
                    cross[d] = g
                else:
                    intra[d] = g.sum(axis=(0,1))/n
    out = []
    matrix = np.tile(np.eye(4*r,dtype=complex),(n,1,1))
    for i in range(4):
        for j in range(4):
            d = (j-i) % 4
            k = (j-(i+1)%4) % 4
            sign = (-1 if j==3 else 1)*(-1 if (i+1)%4+k>=4 else 1)
            if d%2==0:
                matrix[:,i*r:(i+1)*r,j*r:(j+1)*r] += sign*intra[d]
    for s in times:
        phase = np.exp(-1j*s*h)[:,:,None,None]
        coeff = {d: np.fft.fft(np.sum(g*phase,axis=1),axis=0)/n for d,g in cross.items()}
        for i in range(4):
            for j in range((i+1)%2,4,2):
                d = (j-i) % 4
                p = (i+1)%4
                sign = (-1 if j==3 else 1)*(-1 if p+((j-p)%4)>=4 else 1)
                v = coeff[d]
                if i%2:
                    v = v.conj().swapaxes(-1,-2)
                matrix[:,i*r:(i+1)*r,j*r:(j+1)*r] = sign*v
        sign, logabs = np.linalg.slogdet(matrix)
        out.append(sign*np.exp(logabs))
    return np.asarray(out), qval


def theorem3(eta, s):
    if eta <= 0 or s == 0:
        return 0.
    delta = np.sqrt(eta)*(2+np.sqrt(2*np.log(16/eta)))
    return min(2, 2*np.sqrt(2*np.sinh(np.pi*abs(s))/np.pi*delta))


def truncations(cyl, times, cutoffs, buffers, probes=('orb1',), depth=0, distances=(1,3,6)):
    """Full and marginal flow; actual reduced-state CMI with entire exterior."""
    ny, width, e = cyl.ny, cyl.width, cyl.e.ravel()
    sites = [(x,y) for x in range(width) for y in range(ny)]
    core = (depth,0)
    exterior_core = [t for t in sites if t!=core]
    srminus = entropy(np.linalg.eigvalsh(cyl.real_cov(exterior_core)))
    sr = entropy(e)
    results = []
    for ell in buffers:
        ab = [core] + [t for t in exterior_core if abs(t[0]-depth)+min(t[1],ny-t[1])<=ell]
        cov = cyl.real_cov(ab)
        local_e, local_v = eigcov(cov)
        eta = entropy(local_e)-entropy(np.linalg.eigvalsh(cov[2:,2:]))+srminus-sr
        for probe in probes:
            r = orbitals(probe).shape[1]
            src = cyl.source(depth,probe).reshape(-1,r)/np.sqrt(ny)
            dst = [src*np.repeat(np.exp(-1j*cyl.k*d),2*width)[:,None] for d in distances]
            proj = local_v[:2,:].conj().T @ orbitals(probe)
            for cutoff in cutoffs:
                h, lh = entanglement_energy(e,cutoff), entanglement_energy(local_e,cutoff)
                for s in times:
                    full = src * np.exp(1j*s*h)[:,None]
                    loc = cyl.to_modes(ab,local_v @ (np.exp(1j*s*lh)[:,None]*proj))
                    qfull = contour(e,[full,full])
                    qloc = contour(e,[loc,loc])
                    cross = contour(e,[full,loc])
                    e2 = (qfull+qloc-2*cross).real
                    err = np.sqrt(max(e2,0.))
                    for distance, b in zip(distances,dst):
                        f = contour(e,[full,b,full,b])
                        fl = contour(e,[loc,b,loc,b])
                        qb = contour(e,[b,b]).real
                        results.append(dict(depth=depth,probe=probe,ell=ell,eta=eta,s=s,cutoff=cutoff,
                            distance=distance,E2_raw=e2,E=err,F=f.real,F_loc=fl.real,Qfull=qfull.real,
                            Qloc=qloc.real,Qb=qb,G=(f-qfull*qb).real,G_loc=(fl-qloc*qb).real,
                            bound=theorem3(eta,s),imag_max=max(abs(z.imag) for z in (f,fl,qfull,qloc,cross))))
    return results
