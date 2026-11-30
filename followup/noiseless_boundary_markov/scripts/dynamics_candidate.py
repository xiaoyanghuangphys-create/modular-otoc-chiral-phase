"""Recompute the candidate's chirality and boundary modular dynamics on finite tori."""
import argparse
import csv
import hashlib
import json
import os
import platform
from pathlib import Path
import sys
import time

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
import scipy

HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'src'))
from chiral_modular.commutator import disk_regions, evaluate, orbitals
from chiral_modular.dynamics import Cylinder, fixed_source_map, truncations
from chiral_modular.models import band_invariants, projector_k, real_kernel, take_cov

MODELS = {'candidate': (-1.5, {}), 'reference': (-1., {}), 'simple_zero': (-.5, {}),
          'reflected': (-1.5, {'reflect': True}), 'trivial': (2.5, {}), 'trivial3': (3., {}),
          'deep': (-1.8, {}), 'near': (-1.2, {}), 'deformed': (-1.5, {'anisotropy': .7})}
CUTOFF = 1e-11


def write_table(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def model_info(label, lx, ly):
    mass, params = MODELS[label]
    chern, gap = band_invariants(lx, ly, mass, **params)
    return dict(model=label, mass=mass, tau=-1 if params.get('reflect') else 1,
                ax=params.get('anisotropy', 1.), chern=chern, mesh_gap=gap, Lx=lx, Ly=ly)


def disks(dest, smoke):
    rows = []
    for label in (['candidate'] if smoke else MODELS):
        mass, params = MODELS[label]
        sizes = [48, 64] if label in ('candidate', 'deep', 'near') else [48]
        if smoke:
            sizes = [32]
        for length in sizes:
            info = model_info(label, length, length)
            kernel = real_kernel(projector_k(length, length, mass, **params))
            radii = [4] if smoke else ([4, 8, 12, 15] if length == 64 else [4, 6, 8, 10, 12])
            for radius in radii:
                sites, sectors = disk_regions(length, radius)
                ab, bc = [orbitals(np.flatnonzero(sectors != j)) for j in (2, 0)]
                cov = take_cov(kernel, sites)
                cuts = [1e-8, CUTOFF, 1e-14] if label == 'candidate' and radius in (4, 12) else [CUTOFF]
                for cut in cuts:
                    steps = (.01, .003, .001, .0003) if radius == 4 and cut == CUTOFF else ()
                    j, deriv, diag = evaluate(cov, ab, bc, cut, steps=steps)
                    for step, resp in (deriv.items() if deriv else [('', '')]):
                        rows.append(dict(**info, radius=radius, nsites=len(sites), cutoff=cut, J=j,
                                         dt=step, entropy_derivative=resp, **diag))
    write_table(dest / 'dynamics_disk.csv', rows)


def phase_guard(cyl, depth, probe, cutoff):
    u = cyl.source(depth, probe)[:, :, 0] / np.sqrt(cyl.ny)
    weights = np.sqrt(cyl.e * (1 - cyl.e)) * abs(u)**2
    total = weights.sum()
    lost = weights[np.minimum(cyl.e, 1-cyl.e) < cutoff].sum()
    a = min(total, 2*lost)
    return float(2*np.sqrt(8*a*(2*total-a)))


def map_grid(smoke):
    if smoke:
        yield 'candidate', 24, 6, 32, np.array([-4., 0., 4.]), [(0, 'orb1', CUTOFF)], 'smoke'
        return
    times = np.arange(-12., 12.01, .25)
    for label in MODELS:
        probes = [(0, 'orb1', CUTOFF)]
        if label == 'candidate':
            probes += [(9, 'orb1', CUTOFF), (0, 'plus_y', CUTOFF), (0, 'minus_y', CUTOFF),
                       (0, 'orb1', 1e-8), (0, 'orb1', 1e-14)]
        yield label, 64, 10, 256, times, probes, 'map'
    for lx, w, ly in [(32, 10, 256), (64, 16, 256), (64, 24, 256), (64, 10, 128), (64, 10, 512)]:
        yield 'candidate', lx, w, ly, times[::4], [(0, 'orb1', CUTOFF)], 'size'
    late = np.r_[np.arange(0, 32.1, 2), np.arange(40, 128.1, 8), np.arange(144, 256.1, 16), 384., 512., 640., 768.]
    for w, ly in [(10, 2048), (10, 4096), (10, 8192), (16, 4096), (24, 2048)]:
        chosen = late if w == 10 and ly == 4096 else np.array([0., 16, 32, 64, 128, 256, 384, 512, 640, 768])
        probes = [(0, 'orb1', CUTOFF)]
        if w == 10 and ly == 4096:
            probes += [(0, 'orb1', 1e-14)]
        yield 'candidate', 64, w, ly, chosen, probes, 'late'


def propagation(dest, smoke):
    maps = dest / 'dynamics_arrays'
    maps.mkdir(exist_ok=True, parents=True)
    records, fronts = [], []
    for label, lx, width, ly, ts, probes, group in map_grid(smoke):
        info = model_info(label, lx, ly)
        mass, params = MODELS[label]
        cyl = Cylinder(projector_k(lx, ly, mass, **params), width)
        y = np.rint(np.fft.fftfreq(ly)*ly).astype(int)
        for depth, probe, cut in probes:
            f, q = fixed_source_map(cyl, depth, probe, ts, cut)
            g = f.real - q.real**2
            d = f.real - f.real[ts == 0]
            fn = f'{group}_{label}_X{lx}_W{width}_Y{ly}_d{depth}_{probe}_e{cut:g}.npz'
            np.savez_compressed(maps / fn, F=f.real, s=ts, y=y, Q=q.real, disconnected=q.real**2,
                                G=g, abs_G=np.abs(g), F_minus_F0=d)
            guard = phase_guard(cyl, depth, probe, cut)
            record = dict(**info, W=width, depth=depth, probe=probe, cutoff=cut, series=group,
                          file=fn, phase_guard=guard, Q=q.real, imag_max=abs(f.imag).max())
            records.append(record)
            for s, gs, ds in zip(ts, g, d):
                for sign in (-1, 1):
                    region = np.flatnonzero((sign*y > 0) & (sign*y <= ly//4))
                    a = abs(gs[region]); imax = np.argmax(a)
                    row = dict(file=fn, s=s, direction=sign, max_radius=ly//4, peak_y=y[region[imax]],
                               peak_G=gs[region[imax]], global_max_abs_G=abs(gs).max())
                    for delta in (.005,.01,.02,.04):
                        for name, measure in [('G',abs(gs[region])), ('change', abs(ds[region]))]:
                            radii = sign*y[region[measure >= delta]]
                            row[f'{name}_{delta:g}_radius'] = int(radii.max()) if len(radii) else ''
                    fronts.append(row)
        print('mapped', label, (lx,width,ly), group, flush=True)
        del cyl
    write_table(dest / 'dynamics_maps.csv', records)
    write_table(dest / 'dynamics_fronts.csv', fronts)


def truncation(dest, smoke):
    rows = []
    for label in (['candidate'] if smoke else ['candidate','reference','simple_zero','trivial']):
        info = model_info(label, 24, 32)
        mass, params = MODELS[label]
        c = Cylinder(projector_k(24, 32, mass, **params), 6)
        cuts = [1e-8, CUTOFF, 1e-14] if label == 'candidate' and not smoke else [CUTOFF]
        for r in truncations(c, [0, .25, 1., 4.], cuts, [2, 4, 6, 8], distances=[-6,6]):
            rows.append(dict(**info, W=6, **r))
    write_table(dest/'dynamics_truncation.csv', rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE/'data')
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    disks(args.output, args.smoke)
    propagation(args.output, args.smoke)
    truncation(args.output, args.smoke)
    files = [Path(__file__), *(REPO/'src/chiral_modular'/f for f in ('commutator.py','dynamics.py','models.py'))]
    manifest = dict(elapsed_seconds=time.monotonic()-start, python=platform.python_version(), numpy=np.__version__,
                    scipy=scipy.__version__, seed='all grids deterministic', smoke=args.smoke, threads=1,
                    geometry='periodic square-lattice parent, x=0..W-1, y periodic; disk clockwise sectors, center half-site offset in both coordinates; no noise',
                    convention='C_ij=<cj^dagger ci>, s dimensionless, evolve source, y increasing along positive tangent; F at -y gives moving-source convention',
                    source_sha256={str(f.relative_to(REPO)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    (args.output/'dynamics_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
