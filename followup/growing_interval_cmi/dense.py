"""Independent check of growing-interval CMI by dense Gaussian entropies."""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from chiral_modular.models import projector_k, real_kernel, take_cov

LENGTHS = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96)
ASPECTS = (1, 2, 4)


def interval_entropy(eigenvalues, symmetry=False):
    if eigenvalues[0] < -1e-10 or eigenvalues[-1] > 1 + 1e-10:
        raise ValueError("Unphysical covariance spectrum")
    vals = eigenvalues[:len(eigenvalues)//2] if symmetry else eigenvalues
    vals = np.clip(vals, 0.0, 1.0)
    entropies = -xlogy(vals, vals) - xlogy(1 - vals, 1 - vals)
    return math.fsum(entropies) * (2 if symmetry else 1)


def grid_scan(kernel, width, lengths, extra_solver):
    max_n = max(lengths)
    covariance = take_cov(kernel, [(x, y) for y in range(max_n) for x in range(width)])
    table = {}
    for n in sorted(lengths):
        dim = n * width * 2
        section = covariance[:dim, :dim]
        vals = eigvalsh(section, driver="evr", check_finite=False)
        original = interval_entropy(vals)
        # A reflected rectangle has a particle-hole paired spectrum. Folding
        # the spectrum checks sensitivity to near-one subtraction errors.
        table[n] = {"entropy": original, "folded": interval_entropy(vals, True),
                    "min_occ": float(vals[0]), "max_occ": float(vals[-1])}
        if extra_solver:
            vals_qr = eigvalsh(section, driver="ev", lower=False, check_finite=False)
            table[n]["qr"] = interval_entropy(vals_qr)
    return table


def triplet_cmi(entropies, key, ell, k):
    return math.fsum((2 * entropies[(k+1)*ell][key],
                      -entropies[k*ell][key], -entropies[(k+2)*ell][key]))


def run(masses, widths, nx, ny, dim_cap, out_dir, anisotropy):
    out_dir.mkdir(exist_ok=True, parents=True)
    stem = "dense" if anisotropy == 1 else f"dense_ax{anisotropy:g}"
    with (out_dir / f"{stem}_cmi.csv").open("w", newline="") as f_cmi, (
            out_dir / f"{stem}_entropies.csv").open("w", newline="") as f_s:
        cmi_writer = ent_writer = None
        for mass in masses:
            kernels = [real_kernel(projector_k(scale*nx, scale*ny, mass, anisotropy=anisotropy)) for scale in (1, 2)]
            for width in widths:
                # Longer lengths deep past the double-precision floor add no
                # independent resolution. Keep those scans short for controls.
                ell_cap = 24 if width == 1 or (anisotropy == 1 and mass in (-1.5, 2.5)) else 96
                cases = [(ell, k) for k in ASPECTS for ell in LENGTHS
                         if ell <= ell_cap and (k+2)*ell*2*width <= dim_cap]
                sizes = {j*ell for ell, k in cases for j in range(k,k+3)}
                if not sizes or max(sizes) >= ny//2:
                    raise ValueError("Increase the parent grid or the matrix dimension cap")
                coarse = grid_scan(kernels[0], width, sizes, False)
                fine = grid_scan(kernels[1], width, sizes, True)
                for n in sorted(sizes):
                    row = dict(m=mass, W=width, n=n, nx=2*nx, ny=2*ny,
                               S=fine[n]["entropy"], S_coarse=coarse[n]["entropy"],
                               S_QR=fine[n]["qr"], S_folded=fine[n]["folded"],
                               lambda_min=fine[n]["min_occ"], lambda_max=fine[n]["max_occ"])
                    if ent_writer is None:
                        ent_writer = csv.DictWriter(f_s, fieldnames=list(row))
                        ent_writer.writeheader()
                    ent_writer.writerow(row)
                for ell, k in cases:
                    val = triplet_cmi(fine, "entropy", ell, k)
                    c_coarse = triplet_cmi(coarse, "entropy", ell, k)
                    c_qr = triplet_cmi(fine, "qr", ell, k)
                    c_fold = triplet_cmi(fine, "folded", ell, k)
                    absolute_scale = math.fsum((fine[k*ell]["entropy"],
                            2*fine[(k+1)*ell]["entropy"], fine[(k+2)*ell]["entropy"]))
                    spread = max(abs(test-val) for test in (c_coarse, c_qr, c_fold))
                    allowance = max(4 * spread, 8*np.finfo(float).eps*absolute_scale)
                    row = dict(m=mass, W=width, ell=ell, k=k, b=k*ell, nx=2*nx, ny=2*ny,
                               cmi_nats=val, cmi_coarse=c_coarse, cmi_qr=c_qr,
                               cmi_folded=c_fold, allowance=allowance,
                               resolved=int(val>3*allowance))
                    if cmi_writer is None:
                        cmi_writer = csv.DictWriter(f_cmi, fieldnames=list(row))
                        cmi_writer.writeheader()
                    cmi_writer.writerow(row)
                f_s.flush()
                f_cmi.flush()
                print(f"m={mass:g} W={width}: {len(sizes)} interval spectra, {len(cases)} CMIs",
                      flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses", type=float, nargs="+", default=[-0.5,-1,-1.5,2.5])
    parser.add_argument("--anisotropy", type=float, default=1.)
    parser.add_argument("--widths", type=int, nargs="+", default=[1,2,3,4,6])
    parser.add_argument("--nx", type=int, default=80)
    parser.add_argument("--ny", type=int, default=2048)
    parser.add_argument("--dim-cap", type=int, default=1152)
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    args = parser.parse_args()
    run(args.masses, args.widths, args.nx, args.ny, args.dim_cap, args.out_dir, args.anisotropy)
