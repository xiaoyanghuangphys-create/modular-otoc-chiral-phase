"""Conditional information for nested graph neighborhoods in periodic strips."""
import numpy as np
from scipy.special import xlogy
from .models import take_cov


def entropy(matrix):
    if matrix.size == 0:
        return 0.0
    ev = np.linalg.eigvalsh(matrix)
    if ev.min() < -1e-10 or ev.max() > 1.0 + 1e-10:
        raise ValueError("Unphysical covariance spectrum")
    ev = np.clip(ev, 0., 1.)
    return float(-np.sum(xlogy(ev, ev) + xlogy(1-ev, 1-ev)))


def neighborhood_distances(coords, core, Lx, Ly, periodic_x=False):
    """Nearest Manhattan distance, periodic in y, periodic in x only on the full torus."""
    coords = np.asarray(coords)
    delta = abs(coords[:, None] - np.asarray(core)[None, :])
    if periodic_x:
        delta[..., 0] = np.minimum(delta[..., 0], Lx - delta[..., 0])
    delta[..., 1] = np.minimum(delta[..., 1], Ly - delta[..., 1])
    return delta.sum(axis=-1).min(axis=-1)


class RegionEntropies:
    def __init__(self, kernel, width, pure_parent):
        self.kernel = kernel
        self.width = width
        self.Lx, self.Ly = kernel.shape[:2]
        self.coords = np.asarray([(x,y) for x in range(width) for y in range(self.Ly)])
        self.pure_parent = pure_parent and width == self.Lx
        self.cache = {}
        self.cov = None if self.pure_parent else take_cov(kernel, self.coords)

    def entropy(self, mask):
        mask = np.asarray(mask, dtype=bool)
        if self.pure_parent and 2*mask.sum() > len(mask):
            mask = ~mask
        key = np.packbits(mask).tobytes()
        if key not in self.cache:
            if self.cov is None:
                sub = take_cov(self.kernel, self.coords[mask])
            else:
                idx = np.flatnonzero(np.repeat(mask, 2))
                sub = self.cov[np.ix_(idx,idx)]
            self.cache[key] = entropy(sub)
        return self.cache[key]

    def profile(self, distances, core_radius, buffer):
        A = distances <= core_radius
        AB = distances <= core_radius + buffer
        B = AB & ~A
        C = ~AB
        s_a, s_b, s_ab, s_c, s_ac, s_bc, s_abc = (
            self.entropy(mask) for mask in (A, B, AB, C, ~B, ~A, np.ones_like(A)))
        mi = s_a + s_c - s_ac
        cmi = s_ab + s_bc - s_b - s_abc
        return dict(mi=mi,cmi=cmi,A=int(A.sum()),B=int(B.sum()),C=int(C.sum()),
                    s_a=s_a,s_b=s_b,s_ab=s_ab,s_c=s_c,s_ac=s_ac,s_bc=s_bc,s_abc=s_abc)
