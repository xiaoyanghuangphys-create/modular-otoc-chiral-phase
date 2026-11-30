"""Checks of the static polarization and the spectral-shift entropy estimate."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import entr


def hermitian(matrix):
    return (matrix + matrix.conj().T) / 2


def test_polarization_and_global_weight_lipschitz():
    rng = np.random.default_rng(12977)
    n = 9

    def random_matrix():
        return rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))

    def contraction():
        op = hermitian(random_matrix())
        return op / np.linalg.norm(op, 2)

    z = random_matrix()
    rho = z @ z.conj().T
    nvals, vec = eigh(rho / rho.trace())
    eighth = (vec * nvals**0.125) @ vec.conj().T
    quarter = eighth @ eighth
    x, b, y = contraction(), contraction(), contraction()

    def f(z):
        a = quarter @ z @ quarter
        return np.trace(a @ b @ a @ b)

    def q(z):
        return np.linalg.norm(quarter @ z @ quarter, 'fro')**2

    def fourth_moment(z):
        a = eighth @ z @ eighth
        aa = a.conj().T @ a
        return np.trace(aa @ aa)

    polarized = (fourth_moment(x+b) + fourth_moment(x-b)
                 - fourth_moment(x+1j*b) - fourth_moment(x-1j*b)) / 8
    assert abs(polarized - f(x)) < 1e-14
    e = np.linalg.norm(quarter @ (x-y) @ quarter, 'fro')
    assert abs(f(x)-f(y)) <= 2*e+1e-14
    assert abs(f(x)-f(y)-(q(x)-q(y))*q(b)) <= 4*e+1e-14


def test_spectral_shift_entropy_bound_with_singular_occupations():
    rng = np.random.default_rng(60501)
    n = 15
    modes = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    u, _ = np.linalg.qr(modes)
    projector = u[:, :6] @ u[:, :6].conj().T
    h0 = projector.copy()
    h0[:2, 2:] = h0[2:, :2] = 0
    rank_bound = 4

    def entropy(matrix):
        v = np.clip(np.linalg.eigvalsh(matrix), 0, 1)
        return (entr(v) + entr(1-v)).sum()

    for mixing in (0, 1e-8, 0.03, .5, 1):
        h1 = mixing*projector+(1-mixing)*h0
        eps = np.linalg.norm(h1-h0, 'nuc')
        tail = min(.5, eps/(2*rank_bound))
        bound = 2*rank_bound*(entr(tail)+entr(1-tail))
        info = entropy(h0)-entropy(h1)
        assert -1e-11 <= info <= bound+1e-11


def test_vectorized_parity_witness_for_number_changing_exterior_probe():
    """Three physical modes. The outer-pair probe crosses the inner site's JW string."""
    from itertools import product
    from scipy.linalg import expm

    n = 3
    occ = [tuple(j for j, bit in enumerate(bits) if bit)
           for bits in product((0, 1), repeat=n)]

    def gamma(m):
        return np.array([[np.linalg.det(m[np.ix_(i, j)]) if len(i)==len(j) else 0
                          for j in occ] for i in occ])

    def annihilator(n_modes, j):
        eye, parity = np.eye(2), np.diag([1., -1.])
        factors = [parity]*j + [np.array([[0., 1.], [0., 0.]])] + [eye]*(n_modes-j-1)
        result = np.ones((1, 1))
        for factor in factors:
            result = np.kron(result, factor)
        return result

    def herm_power(m, a):
        vals, vec = eigh(m)
        return (vec*vals**a)@vec.conj().T

    hodge = np.zeros((2**n, 2**n))
    for j, subset in enumerate(occ):
        k = len(subset)
        complement = tuple(i for i in range(n) if i not in subset)
        hodge[occ.index(complement), j] = (-1)**(sum(subset) - k*(k-1)//2)
    rng = np.random.default_rng(28287)
    t = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    r = t @ t.conj().T + .1*np.eye(n)
    rho = gamma(r) / np.linalg.det(np.eye(n)+r)
    y = herm_power(rho, .5)
    fourth = herm_power(rho, .25)
    parity = np.diag([1., -1., 1.])
    z = fourth @ gamma(parity) @ fourth
    q_b = np.linalg.norm(z, 'fro')**2
    pair = annihilator(n, 0) @ annihilator(n, 2)
    x = pair+pair.conj().T
    tensor_probe = np.kron(x, hodge @ x.T @ hodge.conj().T)
    ket_z = (z @ hodge.T).flatten()/np.sqrt(q_b)
    ket_y = (y @ hodge.T).flatten()
    expected = np.trace(x @ z @ x @ z)-q_b*np.trace(x @ y @ x @ y)
    actual = q_b*(np.vdot(ket_z, tensor_probe @ ket_z)-np.vdot(ket_y, tensor_probe @ ket_y))
    assert abs(expected-actual) < 2e-14

    # The right Hodge convention must produce the same normalized Slater ket.
    quarter = herm_power(r, .25)
    graph = np.vstack([quarter @ parity @ quarter, np.eye(n)])
    amplitudes = []
    for left in occ:
        for right in occ:
            rows = list(left)+[n+j for j in right]
            amplitudes.append(np.linalg.det(graph[rows]) if len(rows)==n else 0)
    slater = np.array(amplitudes)/np.linalg.norm(amplitudes)
    assert abs(abs(np.vdot(ket_z, slater))-1) < 2e-14

    # An admissible core rotation mixes copies and commutes with all outer even operators.
    hop = annihilator(2*n, 1).conj().T @ annihilator(2*n, n+1)
    local = expm(.3j*(hop+hop.conj().T))
    assert np.linalg.norm(local @ tensor_probe - tensor_probe @ local) < 1e-13
    overlap = abs(np.vdot(ket_y, local @ ket_z))
    assert abs(expected) <= 2*q_b*np.sqrt(1-overlap**2)+1e-13
