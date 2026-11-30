"""Two-sided resolvent finite sections for the whole-exterior half-plane CMI."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parents[1]
PREVIOUS = HERE.parent / "noiseless_boundary_markov"
sys.path[:0] = [str(PREVIOUS/"src"), str(PREVIOUS/"scripts")]
from cmi_resolvent import quadrature, difference, transform, local_measure, symbol
from cmi_brackets import factors


def edge_measure(pk, width, band):
    """Separated band-factor SVD for every k. Retain two edge spectral measures."""
    eig, vectors = factors(pk, width, band)
    edges = []
    for v in (vectors[:, :2], vectors[:, -2:]):
        u = v.transpose(0, 2, 1)
        edges.append(u[:, :, :, None] * u[:, :, None, :].conj())
    return eig, edges


def edge_moments(measure, order, side):
    eig, edges = measure
    weights = edges[side]
    t, _, u, _, _ = quadrature(order)
    out = []
    for coords, small in ((t, True), (u, False)):
        blocks = []
        for points in np.array_split(coords, max(1, len(coords)//12)):
            p = points[:, None, None]
            coeff = p/(p+eig) if small else eig**2/(1+p*eig)
            blocks.append(np.einsum("tkj,kjab->tkab", coeff, weights, optimize=True))
        out.append(np.concatenate(blocks))
    lin = np.einsum("kj,kjab->kab", eig, weights, optimize=True)
    return *out, lin


def hermitian(a):
    return .5*(a+a.swapaxes(-1, -2).conj())


def invert_opposite(small, second, linear, order):
    """Image of an opposite-edge hole resolvent under exact projector duality.

    For u=1/t near zero, use a finite remainder, without dividing a small
    difference by u². The leading terms are I-u*Pcore on the upper side.
    """
    t, _, u, _, _ = quadrature(order)
    ident = np.eye(2)
    hi = t[:,None,None,None]/(1+t[:,None,None,None])*np.linalg.inv(small)
    u = u[:,None,None,None]
    P = ident-linear
    D = (1+u)*second-linear
    denom = ident + u*P + u*u*D
    second_upper = np.linalg.solve(denom, P@P-D+u*(D@P))
    return hermitian(hi), hermitian(second_upper), hermitian(P)


def halfline_bounds(pk, width, orders=(10, 16)):
    """Bound the per-sign core resolvent in the parent repeated along x.

    At finite Nx the transverse symbol is represented by quadrature.
    Algebraic truncation inequalities hold for the continuum symbol and
    the reported finite periodic parent with disjoint left/right sections.
    """
    sources = [edge_measure(pk, width, band) for band in (1, 0)]
    result = {}
    for order in orders:
        lower = []
        upper = []
        diagnostic = []
        for band in (0, 1):
            lo = edge_moments(sources[band], order, 0)
            opposite = edge_moments(sources[1-band], order, 1)
            hi = invert_opposite(*opposite, order)
            # Invert at each k *before* averaging over the tangential circle.
            left = [a.mean(axis=-3) for a in lo]
            right = [a.mean(axis=-3) for a in hi]
            lower.append(left)
            upper.append(right)
            diagnostic.append(float(np.linalg.eigvalsh(hermitian(right[0]-left[0])).min()))
        result[order] = (lower, upper, min(diagnostic))
    return result


def profile(brackets, local, order):
    lower, upper, _ = brackets[order]
    ref = transform(local, order)
    ls, _ = difference(lower, ref, order)
    us, _ = difference(upper, ref, order)
    return float(ls.sum()), float(us.sum())
