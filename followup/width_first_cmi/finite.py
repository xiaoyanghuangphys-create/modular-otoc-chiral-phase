"""Full-width rectangle CMI by direct diagonalization in an inversion sector."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "followup" / "growing_interval_cmi"))
from chiral_modular.models import projector_k, real_kernel, take_cov
from dense import interval_entropy

WIDTHS = (2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128)
LENGTHS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32)


def real_column_lags(kernel, width, max_n):
    """Fixed real basis of R_x K, with x an arbitrary one of the two axes."""
    x = np.arange(width)
    dx = x[:, None] - x
    tmp = kernel[dx, :max_n]
    cov = tmp.transpose(2, 0, 3, 1, 4).reshape(max_n, 2*width, 2*width)
    u = np.eye(width, dtype=complex)
    px = np.ones(width, dtype=int)
    for i in range(width//2):
        j = width-i-1
        u[i,i] = u[j,i] = 1/np.sqrt(2)
        u[i,j] = 1j/np.sqrt(2)
        u[j,j] = -1j/np.sqrt(2)
        px[j] = -1
    u = np.kron(u, np.eye(2))
    real = u.conj().T @ cov @ u
    if np.max(abs(real.imag)) > 2e-14:
        raise ArithmeticError("Transverse real basis check failed")
    parity = np.kron(px, [1,-1])
    return real.real.copy(), parity


def sector_matrix(lags, parity, n, sign):
    """Compress to eigenspace sign of R_x R_y sigma_z, including midpoint modes."""
    size = len(parity)
    half = n//2
    mid = np.flatnonzero(parity == sign) if n%2 else np.array([], dtype=int)
    reps = [np.arange(size)]*half + ([mid] if n%2 else [])
    offsets = np.r_[0, np.cumsum([len(i) for i in reps])]
    out = np.empty((offsets[-1], offsets[-1]), order="F")
    for y, iy in enumerate(reps):
        for v, iv in enumerate(reps[:y+1]):
            # Both y and v are in the left half, so y+v-(n-1) is nonpositive.
            block = lags[y-v] + sign*lags[n-1-y-v].T*parity[None,:]
            if n%2 and y == half:
                block = block[iy]/np.sqrt(2)
            if n%2 and v == half:
                block = block[:,iv]/np.sqrt(2)
            a, b = slice(offsets[y],offsets[y+1]), slice(offsets[v],offsets[v+1])
            out[a,b] = block
    return out


def sector_entropy(lags, parity, n, sign, driver):
    a = sector_matrix(lags, parity, n, sign)
    v = eigvalsh(a, lower=True, driver=driver, overwrite_a=True, check_finite=False)
    return 2*interval_entropy(v), float(v.min()), float(v.max())


def write_table(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def scan(mass, ax, dims, wide, grids):
    # Isotropic square lattice rotations allow reuse of duplicate rectangle sizes.
    # We retain the original orientation for anisotropy.
    keys = {}
    geometries = []
    for width in WIDTHS:
        for k in (1,2,4):
            for ell in LENGTHS:
                lengths = tuple(j*ell for j in range(k,k+3))
                if width*max(lengths) > dims:
                    continue
                if wide and (k != 1 or ell not in (6,8,12,16,24,32) or width*max(lengths) <= 1536):
                    continue
                geometries.append((width,ell,k,lengths))
                for n in lengths:
                    keys[width,n] = tuple(sorted((n,width))) if ax==1 else (width,n)
    needed = {}
    for width, n in set(keys.values()):
        needed.setdefault(width,[]).append(n)
    ker = [real_kernel(projector_k(g,g,mass,anisotropy=ax)) for g in grids]
    if min(grids)<2*max(max(key) for key in keys):
        raise ValueError("Increase the parent momentum grid")
    ent = {}
    for w, ns in sorted(needed.items()):
        bases = [real_column_lags(kernel,w,max(ns)) for kernel in ker]
        for n in sorted(ns):
            s, lo, hi = sector_entropy(*bases[1],n,1,"evr")
            check, _, _ = sector_entropy(*bases[0],n,-1,"evd")
            # Compare with a conventional full covariance for a small subset.
            direct = np.nan
            if w<=4 and n in (2,3,4,8,12,16):
                rect = take_cov(ker[-1], [(x,y) for x in range(w) for y in range(n)])
                direct = interval_entropy(eigvalsh(rect,check_finite=False))
                if abs(direct-s)>2e-10:
                    raise ArithmeticError("Full covariance disagrees with inversion-reduced entropy")
            ent[w,n] = dict(s=s,check=check,lo=lo,hi=hi,direct=direct)
        print(f"m={mass:g} ax={ax:g}, W={w}, {len(ns)} distinct spectra",flush=True)
    entropy_table = [dict(m=mass,ax=ax,W=w,n=n,S=v["s"],S_check=v["check"],S_full=v["direct"],
                          min_occupation=v["lo"],max_occupation=v["hi"]) for (w,n),v in sorted(ent.items())]
    cmi_table = []
    for w,ell,k,ns in geometries:
        vals = [ent[keys[w,n]] for n in ns]
        s = np.array([v['s'] for v in vals])
        c = np.array([v['check'] for v in vals])
        coef = np.array([-1,2,-1])
        val = coef @ s
        # Absolute entropy perturbations bound direct cancellation error; the
        # safety factor also covers levels close to deterministic occupations.
        allowance = max(4*(abs(coef) @ abs(s-c)), 32*np.finfo(float).eps*(abs(coef)@s))
        cmi_table.append(dict(m=mass,ax=ax,W=w,ell=ell,k=k,b=k*ell,cmi_nats=val,cmi_check=coef@c,
                              allowance=allowance,resolved=int(val>3*allowance)))
    return entropy_table,cmi_table


def summarize_width_differences(out):
    groups = {}
    for path in sorted(out.glob("finite_*_cmi.csv")):
        with path.open() as f:
            for row in csv.DictReader(f):
                key = (float(row["m"]),float(row["ax"]),int(row["ell"]),int(row["k"]))
                by_width = groups.setdefault(key,{})
                w = int(row["W"])
                if w in by_width:
                    raise ValueError(f"Repeated CMI for parameters {key} and width {w}")
                by_width[w] = row
    rows = []
    for (m,ax,l,k), group in sorted(groups.items()):
        ws = sorted(group)
        for a,b in zip(ws,ws[1:]):
            y,z = group[a],group[b]
            slope = (float(z["cmi_nats"])-float(y["cmi_nats"]))/(b-a)
            err = (float(y["allowance"])+float(z["allowance"]))/(b-a)
            rows.append(dict(m=m,ax=ax,ell=l,k=k,W_lo=a,W_hi=b,
                             slope=slope,allowance=err,resolved=int(abs(slope)>3*err)))
    write_table(out/"finite_slopes.csv",rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses",nargs="+",type=float,default=[-1.5,-1.,-.5])
    parser.add_argument("--ax",type=float,default=1.)
    parser.add_argument("--cap",type=int,help="Maximum real symmetry-sector dimension (1536 base or 3072 wide)")
    parser.add_argument("--grids",nargs=2,type=int,default=(384,512))
    parser.add_argument("--wide",action="store_true",help="Supplementary k=1 scan above 1536 sector modes")
    parser.add_argument("--out",type=Path,default=HERE/"data")
    parser.add_argument("--summarize",action="store_true",help="Rebuild all adjacent-width slope estimates")
    p=parser.parse_args()
    p.out.mkdir(exist_ok=True,parents=True)
    if p.summarize:
        summarize_width_differences(p.out)
        return
    cap = p.cap if p.cap is not None else (3072 if p.wide else 1536)
    for m in p.masses:
        ent,cmi = scan(m,p.ax,cap,p.wide,p.grids)
        stem=f"finite_{'wide_' if p.wide else ''}m{m:g}_ax{p.ax:g}"
        write_table(p.out/(stem+"_entropies.csv"),ent)
        write_table(p.out/(stem+"_cmi.csv"),cmi)


if __name__ == "__main__":
    main()
