"""Tripartite Gaussian modular commutator in the C_ij=<c_j^† c_i> convention."""
import numpy as np
from scipy import linalg, special


def orbitals(site_indices):
    return (2 * np.asarray(site_indices, dtype=int)[:, None] + np.arange(2)).ravel()


def disk_regions(L, radius, offset=(0.5, 0.5), angle=0.163, aspect=1.0):
    """Clockwise A,B,C sectors of 120 degrees in mathematical x-right, y-up coordinates.

    Aspect scales the selection ellipse along x and inversely along y.
    Angles use physical, unscaled displacements. Radius is strictly below L/2.
    """
    if radius * max(aspect, 1 / aspect) + 1 >= L / 2:
        raise ValueError("disk must be interior to the coordinate patch")
    xy = np.array([(x, y) for x in range(L) for y in range(L)])
    dx, dy = (xy - (L // 2 + np.array(offset))).T
    keep = (dx / aspect) ** 2 + (dy * aspect) ** 2 <= radius ** 2
    phase = np.mod(np.arctan2(dy[keep], dx[keep]) - angle, 2 * np.pi)
    sectors = 2 - np.floor(phase / (2 * np.pi / 3)).astype(int)
    return [tuple(i) for i in xy[keep]], sectors


def entropy(cov):
    q = np.clip(linalg.eigvalsh(cov, check_finite=False), 0, 1)
    return float(-np.sum(special.xlogy(q, q) + special.xlogy(1 - q, 1 - q)))


def restriction(cov, indices):
    return cov[np.ix_(indices, indices)]


def marginal_generator(cov, indices, cutoff):
    q, v = linalg.eigh(restriction(cov, indices), driver="evd", check_finite=False)
    t = np.clip(q, cutoff, 1 - cutoff)
    energy = np.log1p(-t) - np.log(t)
    h = np.zeros_like(cov)
    h[np.ix_(indices, indices)] = (v * energy) @ v.conj().T
    return h, energy, v, q


def evaluate(cov, ab, bc, cutoff=1e-11, steps=()):
    """i tr C[h_AB,h_BC] = -2 Im tr(C h_AB h_BC)."""
    h1, energy, modes, q1 = marginal_generator(cov, ab, cutoff)
    h2, _, _, q2 = marginal_generator(cov, bc, cutoff)
    product_trace = np.einsum('ij,ji->', cov @ h1, h2)
    j = -2 * float(product_trace.imag)
    deriv = {}
    for dt in steps:
        ent = []
        for s in (-dt, dt):
            u = np.eye(len(cov), dtype=complex)
            u[np.ix_(ab, ab)] = (modes * np.exp(-1j * s * energy)) @ modes.conj().T
            ent.append(entropy(restriction(u @ cov @ u.conj().T, bc)))
        deriv[dt] = (ent[1] - ent[0]) / (2 * dt)
    eig = np.concatenate((q1, q2))
    distances = np.minimum(eig, 1 - eig)
    resolved = distances[distances > 16 * np.finfo(float).eps * len(cov)]
    diagnostics = dict(count_clipped=int((distances < cutoff).sum()),
                       min_eig=float(eig.min()), max_eig=float(eig.max()),
                       min_resolved=float(resolved.min()) if resolved.size else float("nan"))
    return j, deriv, diagnostics
