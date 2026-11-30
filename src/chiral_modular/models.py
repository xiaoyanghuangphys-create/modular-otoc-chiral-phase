"""Two-band QWZ projector and gauge-invariant geometry, C_ij=<c_j^dagger c_i>."""
import numpy as np


def bloch_field(Lx, Ly, m, *, reflect=False, anisotropy=1.0, atomic=False):
    kx = (2 * np.pi * np.arange(Lx) / Lx)[:, None]
    ky = (2 * np.pi * np.arange(Ly) / Ly)[None, :]
    if atomic:
        return np.broadcast_arrays(np.zeros_like(kx), np.zeros_like(ky), 1.0)
    return np.broadcast_arrays(anisotropy * np.sin(kx), (-1 if reflect else 1) * np.sin(ky),
                               m + np.cos(kx) + np.cos(ky))


def projector_k(Lx, Ly, m, *, reflect=False, anisotropy=1.0, atomic=False):
    dx, dy, dz = bloch_field(Lx, Ly, m, reflect=reflect, anisotropy=anisotropy, atomic=atomic)
    norm = np.sqrt(dx**2 + dy**2 + dz**2)
    if np.min(norm) < 1e-13:
        raise ValueError("Gapless sampled Bloch Hamiltonian")
    out = np.empty((Lx, Ly, 2, 2), complex)
    out[..., 0, 0] = .5 * (1 - dz / norm)
    out[..., 1, 1] = .5 * (1 + dz / norm)
    out[..., 0, 1] = -.5 * (dx - 1j * dy) / norm
    out[..., 1, 0] = out[..., 0, 1].conj()
    return out


def real_kernel(projectors):
    return np.fft.ifft2(projectors, axes=(0, 1))


def take_cov(kernel, sites):
    """Return site-major then orbital-major covariance in supplied site order."""
    coords = np.asarray(list(sites), dtype=int).reshape(-1, 2)
    delta = coords[:, None, :] - coords[None, :, :]
    blocks = kernel[delta[..., 0] % len(kernel), delta[..., 1] % kernel.shape[1]]
    return blocks.transpose(0, 2, 1, 3).reshape(2 * len(coords), 2 * len(coords))


def band_invariants(Lx, Ly, m, *, reflect=False, anisotropy=1.0, atomic=False):
    """FHS Chern using A=i<u|d u>, positively oriented (kx,ky) plaquettes."""
    params = dict(reflect=reflect, anisotropy=anisotropy, atomic=atomic)
    p = projector_k(Lx, Ly, m, **params)
    u = np.linalg.eigh(p)[1][..., -1]
    links = []
    for axis in (0, 1):
        inner = np.sum(u.conj() * np.roll(u, -1, axis=axis), axis=-1)
        if np.min(abs(inner)) < 1e-10:
            raise ValueError("Undefined link; use a finer mesh")
        links.append(inner / abs(inner))
    ux, uy = links
    loop = ux * np.roll(uy, -1, axis=0) * np.roll(ux, -1, axis=1).conj() * uy.conj()
    chern = -np.sum(np.angle(loop)) / (2 * np.pi)
    field = bloch_field(Lx, Ly, m, **params)
    gap = 2 * np.sqrt(np.sum(np.asarray(field)**2, axis=0)).min()
    return int(round(chern)), float(gap)
