"""Recompute the strongest p=0 regulated-depth row from occupied and empty band factors.

The two SVDs avoid subtracting eigenvalues close to one. No saved covariance,
OTOC, overlap, or production-method function is used. Memory is bounded by
chunking the Bloch spinor/SVD construction over ky. The remaining persistent
arrays are the W=10 one-particle strip eigenbasis and a few doubled orbitals.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import csv
import hashlib
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.linalg import expm


ROOT = Path(__file__).resolve().parents[1]
LX, LY, WIDTH = 32, 4096, 10
TIME, Y, GAP = 128, -135, 8
CUTOFFS = (1e-8, 1e-11, 1e-14, 1e-20, 1e-29)


def band_factors(kx, ky, site_phase):
    """Return both strip restrictions of orthonormal real-space Bloch spinors."""
    dz = -1 + np.cos(kx)[None, :] + np.cos(ky)[:, None]
    bloch = np.empty((*dz.shape, 2, 2), complex)
    bloch[:, :, 0, 0] = dz
    bloch[:, :, 1, 1] = -dz
    bloch[:, :, 0, 1] = np.sin(kx)[None, :] - 1j * np.sin(ky)[:, None]
    bloch[:, :, 1, 0] = bloch[:, :, 0, 1].conj()
    spinors = np.linalg.eigh(bloch)[1]
    factors = []
    for band in range(2):
        modes = spinors[..., band][:, None, :, :] * site_phase[None, :, :, None]
        factors.append(modes.transpose(0, 1, 3, 2).reshape(len(ky), 2*WIDTH, LX))
    return factors


def resolved_spectrum(chunk):
    kx = 2*np.pi*np.arange(LX)/LX
    ky = 2*np.pi*np.arange(LY)/LY
    site_phase = np.exp(1j*np.arange(WIDTH)[:, None]*kx) / np.sqrt(LX)
    particle = np.empty((LY, 2*WIDTH))
    hole = np.empty_like(particle)
    vec = np.empty((LY, 2*WIDTH, 2*WIDTH), complex)
    unit_residual = 0.
    factor_residual = 0.
    for start in range(0, LY, chunk):
        idx = slice(start, min(start+chunk, LY))
        occupied, empty = band_factors(kx, ky[idx], site_phase)
        u_occ, s_occ, _ = np.linalg.svd(occupied, full_matrices=False)
        u_emp, s_emp, _ = np.linalg.svd(empty, full_matrices=False)
        # Ascending occupation corresponds to descending hole probability.
        p_small = s_occ[:, ::-1]**2
        u_occ = u_occ[:, :, ::-1]
        h_small = s_emp**2
        corr = occupied @ occupied.conj().swapaxes(1, 2)
        e, v_mid = np.linalg.eigh(corr)
        low, high = e < .25, e > .75
        block = np.where(low[:, None, :], u_occ, np.where(high[:, None, :], u_emp, v_mid))
        vec[idx] = block
        particle[idx] = np.where(low, p_small, np.where(high, 1-h_small, e))
        hole[idx] = np.where(low, 1-p_small, np.where(high, h_small, 1-e))
        eye = np.eye(2*WIDTH)
        unit_residual = max(unit_residual, np.max(abs(block.conj().swapaxes(1, 2) @ block-eye)))
        factor_residual = max(factor_residual, np.max(abs(corr+empty@empty.conj().swapaxes(1, 2)-eye)))
    return ky, particle, hole, vec, unit_residual, factor_residual


def contour(p, h, vectors):
    """Direct one-point low-rank determinant; no spatial FFT for the measured F."""
    degree = len(vectors)
    matrix = np.eye(degree, dtype=complex)
    for i, left in enumerate(vectors):
        row = (i+1) % degree
        for j, right in enumerate(vectors):
            power = (j-row) % degree
            sign = (-1 if j==degree-1 else 1)*(-1 if row+power>=degree else 1)
            weight = 2*sign*h**((degree-1-power)/degree)*p**((power+1)/degree)
            matrix[i, j] += np.sum(left.conj()*right*weight)
    return np.linalg.det(matrix)


def local_overlap(p, h, source, bases):
    """Inner-core doubled rotation, using QR to span its active four-dimensional space."""
    a, b = np.sqrt(p), np.sqrt(h)
    orbital = np.sqrt(a*b)*source
    nu = np.vdot(orbital, orbital).real
    orbital /= np.sqrt(nu)
    alpha = 1-2*np.vdot(source, p*source).real
    qb = alpha**2 + 4*nu**2
    theta = np.arctan2(2*nu, alpha)
    if theta>np.pi/2:
        theta -= np.pi
    occupied = np.stack((a*orbital, b*orbital), axis=-1)
    unoccupied = np.stack((b*orbital, -a*orbital), axis=-1)
    plane = np.stack((occupied, unoccupied), axis=-1)
    ys = np.arange(LY)
    inner = (np.minimum(ys, LY-ys)[:, None] + np.repeat(np.arange(WIDTH), 2)[None, :]) < GAP
    spatial = np.einsum('kij,kjac->kiac', bases, plane)
    spatial = np.fft.ifft(spatial, axis=0, norm='ortho')*inner[:, :, None, None]
    momentum = np.fft.fft(spatial, axis=0, norm='ortho')
    local = np.einsum('kji,kjac->kiac', bases.conj(), momentum)
    columns = np.concatenate((plane, local), axis=-1).reshape(-1, 4)
    span = np.linalg.qr(columns, mode='reduced')[0]
    split = span.reshape(LY, 2*WIDTH, 2, 4)
    projection = (a[:, :, None]*split[:, :, 0]+b[:, :, None]*split[:, :, 1]).reshape(-1, 4)
    gram = projection.conj().T @ projection
    ab = span.conj().T @ plane.reshape(-1, 2)
    cd = span.conj().T @ local.reshape(-1, 2)
    skew = np.array([[0., 1.], [-1., 0.]])
    full = expm(theta*ab@skew@ab.conj().T)
    restricted = expm(theta*cd@skew@cd.conj().T)
    eye = np.eye(4)
    overlap = abs(np.linalg.det(eye+(full.conj().T@restricted-eye)@gram))
    chi = 2*qb*np.sqrt(max(0., 1-overlap**2)+1e-12)
    return qb, overlap, chi


def run(out, chunk):
    ky, p, h, vec, unit_residual, factor_residual = resolved_spectrum(chunk)
    source = vec[:, 0, :].conj()/np.sqrt(LY)
    destination = source*np.exp(-1j*Y*ky)[:, None]
    q = contour(p, h, [source, source])
    qb, overlap, chi = local_overlap(p, h, source, vec)
    weights = np.sqrt(p*h)*abs(source)**2
    total = weights.sum()
    if abs(q-qb)>1e-11 or unit_residual>1e-11 or factor_residual>1e-11:
        raise ArithmeticError("SVD basis, band-factor identity, or disconnected baseline failed")
    identity = dict(model="QWZ", mass=-1, anisotropy=1., noise=0., Lx=LX, Ly=LY, W=WIDTH,
                    source="left cut x=0,y=0,orb1", time=TIME, target_y=Y, target_orbital="orb1",
                    core="intrinsic graph distance <g", g=GAP, epsilon=.001, causal_range=1,
                    Q=float(q.real), static_correction=chi, inner_overlap=overlap,
                    unitarity_residual=unit_residual, factor_residual=factor_residual,
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    rows = []
    for cut in CUTOFFS:
        phase = np.exp(1j*TIME*(np.log(np.maximum(h,cut))-np.log(np.maximum(p,cut))))
        evolved = source*phase
        g_value = contour(p, h, [evolved,destination,evolved,destination])-q*q
        tail = weights[np.minimum(p,h)<cut].sum()
        lost = min(total, 2*tail)
        guard = 2*np.sqrt(8*lost*(2*total-lost))
        margin = abs(g_value.real) - guard - 1e-8 - chi - 8*identity["epsilon"]
        rows.append(dict(**identity, cutoff=cut, G=float(g_value.real), imag_G=float(g_value.imag),
                         phase_guard=guard, numerical_guard=1e-8, margin=margin,
                         depth_at_least=abs(Y)-GAP+1 if margin>0 else 0))
    with out.open('w', newline='') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(f"cutoff={row['cutoff']:.0e} G={row['G']:.12g} chi={chi:.10g} "
              f"margin={row['margin']:.8g} D>={row['depth_at_least']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"data"/"depth_svd.csv")
    parser.add_argument("--chunk", type=int, default=64,
                        help="Number of independent ky sectors per SVD batch (default 64)")
    args = parser.parse_args()
    if args.chunk<1:
        parser.error("chunk must be a positive integer")
    run(args.out, args.chunk)
