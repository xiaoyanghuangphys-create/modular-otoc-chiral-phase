"""The transverse density must include the full normalized momentum average."""
from pathlib import Path
import sys

import numpy as np
from scipy.special import xlogy

from chiral_modular.models import projector_k, real_kernel, take_cov
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "followup" / "width_first_cmi"))
from bulk import direct
from lower_bound import log_curvature_bound, growing_bound


def test_fiber_density_equals_cylinder_with_all_transverse_rows():
    mass, width, ny, ell, k = -.5, 10, 96, 2, 2
    kernel = real_kernel(projector_k(width, ny, mass))
    entropies = []
    for n in (k*ell, (k+1)*ell, (k+2)*ell):
        cov = take_cov(kernel, [(x, y) for x in range(width) for y in range(n)])
        v = np.clip(np.linalg.eigvalsh(cov), 0, 1)
        entropies.append(-np.sum(xlogy(v,v)+xlogy(1-v,1-v)))
    direct_density = (2*entropies[1]-entropies[0]-entropies[2])/width
    fiber_density = direct(mass,width,ny,[ell])[ell,k]
    np.testing.assert_allclose(fiber_density, direct_density, atol=2e-12, rtol=0)
    # The bound is for continuous momenta. Compare with a separately resolved fine mesh.
    continuum = direct(mass,96,192,[ell])[ell,k]
    logd = log_curvature_bound(mass, (k+2)*ell-2)
    assert 0 < np.exp(growing_bound(logd,ell,k)) < continuum
