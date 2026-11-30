"""Exact scalar Toeplitz reference for the growing-interval CMI calculation."""
import sys
from pathlib import Path

import numpy as np
from scipy.special import zeta

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "followup" / "growing_interval_cmi"))
from positive import make_rows, nodes, reflect_integrands


def interval_correction(n):
    # At C(k)=(1-cos k)/2 the n open-chain eigenvalues are sin²(jπ/[2(n+1)]).
    # Fourier summation gives this convergent series for S(n) minus its affine part.
    powers = np.arange(3, 34, 2, dtype=float)
    return -(n + 1) * np.sum(2 * zeta(powers) / (2.0 * (n + 1))**powers)


def test_positive_growing_matches_exact_open_chain():
    lag = np.zeros((50, 1, 1))
    lag[:2, 0, 0] = [0.5, -0.25]
    t, weights = nodes(10, -40)
    # The complementary symbol is translated by π and gives the same determinant.
    curvature = 2 * (reflect_integrands(lag, t) @ weights)
    for n in (3, 12, 37):
        exact = 2*interval_correction(n+1) - interval_correction(n) - interval_correction(n+2)
        np.testing.assert_allclose(curvature[n], exact, rtol=2e-7, atol=0)
    _, growing = make_rows(0, 1, "reference", {"cmi": curvature}, [1, 2, 4], [2, 4, 8])
    assert len(growing) == 9
    for row in growing:
        ell, k = row["ell"], row["k"]
        b = k*ell
        exact = 2*interval_correction(b+ell) - interval_correction(b) - interval_correction(b+2*ell)
        np.testing.assert_allclose(row["cmi"], exact, rtol=2e-7, atol=0)
