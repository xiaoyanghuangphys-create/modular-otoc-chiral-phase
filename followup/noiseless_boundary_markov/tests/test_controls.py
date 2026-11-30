"""Small-system checks on whole-exterior MI and pure/partial shields."""
from pathlib import Path
import sys

import numpy as np
import pytest

STUDY = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(STUDY/'src'), str(STUDY.parents[1]/'src')]
from chiral_modular.models import projector_k, real_kernel, take_cov
from exterior_information import box_sites, dense_profile, dofs, entropy, exterior_mi, mi_bracket, parts


@pytest.mark.parametrize('m', [-1.5, -1.0, -.5, 2.5])
def test_whole_exterior_mi_against_dense(m):
    pk = projector_k(12, 18, m)
    kernel = real_kernel(pk)
    grid = box_sites(5, 18)
    covariance = take_cov(kernel, grid)
    masks = parts(kernel, grid, [(0, 0)], 3)
    exact = dense_profile(covariance, masks, {})['mi']
    result = exterior_mi(pk, kernel, 5, [(0, 0)], 3, steps=(4, 32))
    assert result['lower'] <= exact <= result['upper']
    assert result['mi_k1'] <= result['mi_k2'] + 1e-11
    assert result['mi_k2'] <= exact + 1e-10
    assert abs(result['mi_k2'] - exact) < .01 * exact


def test_information_bounds_random_covariances():
    rng = np.random.default_rng(32)
    for rank in (1, 3, 7):
        for _ in range(10):
            q, _ = np.linalg.qr(rng.normal(size=(8,8)) + 1j*rng.normal(size=(8,8)))
            probs = np.zeros(8)
            probs[:rank] = rng.random(rank)
            c = (q * probs) @ q.conj().T
            low, upper, _ = mi_bracket(c[:3,:3], c[3:,:3])
            mi = entropy(c[:3,:3]) + entropy(c[3:,3:]) - entropy(c)
            assert low - 1e-13 <= mi <= upper + 1e-13


def test_atomic_disjoint_regions():
    pk = projector_k(9, 14, 0, atomic=True)
    kernel = real_kernel(pk)
    grid = box_sites(5, 14)
    core = [(0,0),(0,1),(1,0)]
    profile = dense_profile(take_cov(kernel,grid), parts(kernel,grid,core,3), {})
    assert abs(profile['mi']) + abs(profile['cmi']) < 1e-11
    result = exterior_mi(pk, kernel, 5, core, 3, steps=(2,3))
    assert result['mi_k2'] < 1e-24


def test_pure_parent_and_exterior_data_processing():
    lx,ly,w = 8,10,5
    ker = real_kernel(projector_k(lx,ly,-1.))
    core = [(2,0),(2,1)]
    parent = box_sites(lx,ly)
    reduced = box_sites(w,ly)
    pm = parts(ker,parent,core,1,True)
    rm = parts(ker,reduced,core,1)
    assert np.array_equal(parent[pm['AB']], reduced[rm['AB']])
    p = dense_profile(take_cov(ker,parent),pm,{})
    r = dense_profile(take_cov(ker,reduced),rm,{})
    assert abs(p['mi'] - p['cmi']) < 3e-11
    assert r['cmi'] <= p['cmi'] + 2e-11
    assert r['mi'] <= p['mi'] + 2e-11
