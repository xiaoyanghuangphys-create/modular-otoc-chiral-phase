"""Positive von Neumann CMI of consecutive full-width intervals of a QWZ strip."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from chiral_modular.models import projector_k


def column_lags(mass, width, maxlag, nx, ny, shift=0.16, anisotropy=1.):
    """Toeplitz moments from an analytic tangential contour, real in an R_x K basis."""
    if min(width, maxlag) < 1:
        raise ValueError("Width and maximum lag must be positive")
    if nx < 2 * width or 2 * maxlag >= ny:
        raise ValueError("Increase the parent quadrature for these intervals.")
    kx = 2*np.pi*np.arange(nx)[:, None]/nx
    ky = 2*np.pi*np.arange(ny)[None, :]/ny + 1j*shift
    if shift:
        dx, dy = anisotropy*np.sin(kx), np.sin(ky)
        dz = mass + np.cos(kx) + np.cos(ky)
        norm2 = dx**2 + dy**2 + dz**2
        # Minimize Re(E²) throughout the contour translation (u=cos kx).
        # For either endpoint cos(Re ky)=±1 this is quadratic in u.
        for sign in (-1.,1.):
            u = [-1.,1.]
            if anisotropy**2 < 1:
                u.append(np.clip((sign*np.cosh(shift)-mass)/(1-anisotropy**2),-1,1))
            u = np.array(u)
            lower = 1+(mass+u)**2+anisotropy**2*(1-u**2)-2*sign*(mass+u)*np.cosh(shift)
            if lower.min() <= 0:
                raise ValueError("Contour crosses the certified right half-plane for E squared")
        norm = np.sqrt(norm2)
        symbol = np.empty((nx, ny, 2, 2), complex)
        symbol[..., 0, 0] = (1 - dz/norm)/2
        symbol[..., 1, 1] = (1 + dz/norm)/2
        symbol[..., 0, 1] = -(dx-1j*dy)/(2*norm)
        symbol[..., 1, 0] = -(dx+1j*dy)/(2*norm)
    else:
        symbol = projector_k(nx, ny, mass, anisotropy=anisotropy)
    # Project normal Fourier modes first so that FFT storage is O(nx*ny) rather
    # than O(width**2 * nx * ny). Keep column y=lag minus column y=0.
    dx = np.arange(width)[:, None] - np.arange(width)[None, :]
    cov = np.fft.ifft(symbol, axis=0)[np.arange(1-width, width)]
    cov = np.fft.ifft(cov, axis=1)[:, :maxlag+1]
    cov *= np.exp(-shift*np.arange(maxlag+1))[None, :, None, None]
    blocks = cov[dx+width-1].transpose(2, 0, 3, 1, 4).reshape(maxlag+1, 2*width, 2*width)
    transform = np.eye(width, dtype=complex)
    for x in range(width//2):
        reflected = width-1-x
        transform[x,x] = transform[reflected,x] = 1/np.sqrt(2)
        transform[x,reflected] = 1j/np.sqrt(2)
        transform[reflected,reflected] = -1j/np.sqrt(2)
    u = np.kron(transform, np.eye(2))
    transformed = u.conj().T @ blocks @ u
    if np.max(abs(transformed.imag)) > 8e-15:
        raise ArithmeticError("Transverse reflection reality check failed")
    lags = transformed.real.copy()
    lags[0] = (lags[0] + lags[0].T)/2
    return lags


def nodes(order, logmin):
    """Gauss-Legendre per log panel below t=1 and in y=1/t above t=1."""
    z, w = np.polynomial.legendre.leggauss(order)
    edges = np.arange(logmin, 1, 4.)
    if edges[-1] != 0:
        raise ValueError("Lower log endpoint should be a multiple of 4")
    logt = (edges[:-1, None] + 2*(1+z)).ravel()
    t = np.exp(logt)
    y = (1+z)/2
    return np.r_[t, 1/y], np.r_[np.tile(2*w, len(edges)-1)*t, w/(2*y**2)]


def reflect_integrands(lags, nodes_t):
    """Integrands by n and t. d(n) uses the reflection at lag n+1.

    Forward/backward monic prediction filters use coefficients in increasing
    order of lag. Kf and Kb need not coincide for matrix-valued moments.
    """
    lagmax, modes = len(lags)-1, lags.shape[1]
    count = len(nodes_t)
    out = np.full((lagmax, count), np.nan)
    ef = lags[0][None] + nodes_t[:, None, None]*np.eye(modes)
    eb = ef.copy()
    a = np.zeros((count, lagmax, modes, modes))
    b = np.zeros_like(a)
    a[:, 0] = b[:, 0] = np.eye(modes)
    active = np.arange(count)
    for p in range(lagmax):
        # Matrix contribution from each preceding lag to the new covariance.
        delta = np.einsum('qtij,tjk->qik', a[:, :p+1], lags[p+1:0:-1], optimize=False)
        lf = np.linalg.cholesky(ef)
        lb = np.linalg.cholesky(eb)
        lt = np.linalg.solve(lf, delta)
        normalized = np.linalg.solve(lb, lt.transpose(0,2,1)).transpose(0,2,1)
        sv = np.linalg.svd(normalized, compute_uv=False)
        good = np.flatnonzero(sv[:,0] < 1-2*np.finfo(float).eps)
        if len(good) < len(active):
            active = active[good]
            if not len(active):
                break
            sv, ef, eb, delta = (arr[good] for arr in (sv, ef, eb, delta))
            a,b = a[good], b[good]
        out[p,active] = -np.log1p(-sv**2).sum(axis=1)
        if p == lagmax-1:
            break
        kf = np.linalg.solve(eb, delta.transpose(0,2,1)).transpose(0,2,1)
        kb = np.linalg.solve(ef, delta).transpose(0,2,1)
        ef -= kf @ delta.transpose(0,2,1)
        eb -= kb @ delta
        ef = (ef+ef.transpose(0,2,1))/2
        eb = (eb+eb.transpose(0,2,1))/2
        # Although truncation is limited to the active filter, both new
        # sequences must reference the same previous-order filters.
        diff_a = kf[:,None] @ b[:,p::-1]
        diff_b = kb[:,None] @ a[:,p::-1]
        a[:,1:p+2] -= diff_a
        b[:,1:p+2] -= diff_b
    return out


def curvature(mass, width, maxlag, nx, ny, shift, order, logmin, check_hole=False, anisotropy=1.):
    lag = column_lags(mass, width, maxlag, nx, ny, shift, anisotropy)
    t, weights = nodes(order, logmin)
    particle = reflect_integrands(lag,t)
    if check_hole:
        h = -lag.copy()
        h[0] += np.eye(2*width)
        hole = reflect_integrands(h,t)
        signal = particle + hole
    else:
        # R_x sigma_x sends H(kx,ky) to -H(-kx,ky), preserving every rectangle.
        signal = 2*particle
    bins = signal * weights
    # Drop any failed node and all lower nodes in that curvature. A positive
    # truncated integral, with recorded t floor. Numerical certification uses
    # grid/order/floor variants and independent higher precision.
    bad = np.max(np.where(np.isfinite(bins), 0, t[None,:]), axis=1)
    keep = t[None,:] > bad[:,None]
    bins = np.where(keep,bins,0.)
    result = {"cmi":bins.sum(axis=1), "failed_tmax":bad}
    for tcut in (-36,-32,-28,-24):
        result[f"above_exp{tcut}"] = bins[:,t>np.exp(tcut)].sum(axis=1)
    return result


def make_rows(mass,width,mesh,curv,ks,ells,anisotropy=1.):
    elementary, growing = [], []
    for n in range(len(curv["cmi"])):
        elementary.append(dict(mass=mass,width=width,ax=anisotropy,mesh=mesh,n=n,
                               **{name:array[n] for name,array in curv.items()}))
    for ell in ells:
        for k in ks:
            stop = (k+2)*ell-1
            if stop > len(curv["cmi"]):
                continue
            interval = slice(k*ell, stop)
            w = np.convolve(np.ones(ell,dtype=int),np.ones(ell,dtype=int))
            vals = {name:(array[interval].max() if name=="failed_tmax" else w @ array[interval])
                    for name,array in curv.items()}
            growing.append(dict(mass=mass,width=width,ax=anisotropy,mesh=mesh,ell=ell,k=k,**vals))
    return elementary,growing


def write_rows(path,rows):
    with path.open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run(mass,width,ax,maxlag,mesh):
    nx,ny,shift,order,logmin = {"base":(96,1536,.10,10,-40),
                                "fine":(160,2048,.16,14,-44),
                                "plain":(128,1536,0.,8,-36)}[mesh]
    # Contour translation multiplies the absolute FFT floor by e^(-shift*n).
    # For the margin controls we can put the contour closer to the bulk gap.
    if mesh != "plain" and (width == 1 or mass == -1.5):
        shift = ({"base":.25,"fine":.32} if mass == -.5
                 else {"base":.45,"fine":.54})[mesh]
    curv = curvature(mass,width,maxlag,nx,ny,shift,order,logmin,
                     check_hole=(mesh=="base"),anisotropy=ax)
    return make_rows(mass,width,mesh,curv,[1,2,4],range(1,maxlag//3+2),ax)


STUDY = [(-.5,2,1.,576),(-1.,2,1.,384),(-1.5,2,1.,192),(-1.,2,.7,576)]
STUDY += [(m,1,1.,144) for m in (-.5,-1.,-1.5)]
STUDY += [(m,3,1.,150) for m in (-.5,-1.,-1.5)]


def compare_rows(base,fine):
    """Compare two independent contours, momentum grids, quadratures and sectors."""
    if len(base) != len(fine):
        raise ValueError("Cannot compare different lag ranges")
    combined = []
    for first,second in zip(base,fine):
        row = {key:second[key] for key in ("mass","width","ax","ell","k","n") if key in second}
        if any(first[key] != value for key,value in row.items()):
            raise ValueError("Row coordinate mismatch")
        cmi = float(second["cmi"])
        base_cmi = float(first["cmi"])
        mesh_delta = abs(cmi-base_cmi)
        floor_delta = abs(cmi-float(second["above_exp-36"]))
        failed = max(float(first["failed_tmax"]),float(second["failed_tmax"]))
        # A deliberately stricter low-t truncation tests the mesh beneath the
        # double precision energy scale. The allowance is empirical, not a bound.
        allowance = 4*(mesh_delta+floor_delta) + 1.e-12*cmi
        row.update(cmi=cmi,cmi_base=base_cmi,rel_mesh=mesh_delta/cmi,
                   rel_low_t=floor_delta/cmi,allowance=allowance,
                   resolved=int(allowance <= .05*cmi and failed < np.exp(-36)),
                   failed_tmax=failed)
        combined.append(row)
    return combined


def stem(mass,width,ax,mesh):
    name = f"positive_m{mass:g}_w{width}_{mesh}"
    return name if ax == 1 else name+f"_ax{ax:g}"


def study(output):
    all_elementary, all_growing = [], []
    for mass, width, ax, maxlag in STUDY:
        base = run(mass, width, ax, maxlag, "base")
        fine = run(mass, width, ax, maxlag, "fine")
        all_elementary.extend(compare_rows(base[0], fine[0]))
        all_growing.extend(compare_rows(base[1], fine[1]))
    write_rows(output/"positive_curvatures.csv",all_elementary)
    write_rows(output/"positive_growing.csv",all_growing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",action="store_true",help="Reproduce both complete comparison tables")
    parser.add_argument("--mass",type=float)
    parser.add_argument("--width",type=int)
    parser.add_argument("--ax",type=float,default=1.)
    parser.add_argument("--maxlag",type=int,default=192)
    parser.add_argument("--mesh",choices=["base","fine","plain"],default="fine")
    parser.add_argument("--output",type=Path,default=Path(__file__).parent/"data")
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    if args.study:
        study(args.output)
        return
    if args.width is None or args.mass is None:
        parser.error("--width and --mass are required for an individual run")
    elementary,growing = run(args.mass,args.width,args.ax,args.maxlag,args.mesh)
    name = stem(args.mass,args.width,args.ax,args.mesh)
    write_rows(args.output/(name+"_curvature.csv"),elementary)
    write_rows(args.output/(name+"_growing.csv"),growing)


if __name__ == "__main__":
    main()
