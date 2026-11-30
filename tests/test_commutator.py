import numpy as np
from scipy import linalg
from chiral_modular.commutator import evaluate, restriction, entropy


def fermions(n):
    """Jordan-Wigner occupation basis, with mode 0 the first tensor axis."""
    a = np.array([[0, 1], [0, 0]])
    z = np.diag([1, -1])
    ops = []
    for i in range(n):
        op = np.eye(1)
        for k in range(n):
            op = np.kron(op, z if k < i else a if k == i else np.eye(2))
        ops.append(op)
    return ops


def fock_rho(h):
    ops = fermions(len(h))
    K = sum(h[i,j] * a.T @ b for i,a in enumerate(ops) for j,b in enumerate(ops))
    rho = linalg.expm(-K)
    return rho / np.trace(rho)


def check_ed():
    rng = np.random.default_rng(21397)
    t = rng.normal(size=(4,4)) + 1j*rng.normal(size=(4,4))
    h = (t+t.conj().T)/2
    cov = linalg.inv(np.eye(4)+linalg.expm(h))
    rho = fock_rho(h)
    rab = rho.reshape(8,2,8,2).trace(axis1=1,axis2=3)
    rbc = rho.reshape(2,8,2,8).trace(axis1=0,axis2=2)
    k1 = np.kron(-linalg.logm(rab), np.eye(2))
    k2 = np.kron(np.eye(2), -linalg.logm(rbc))
    exact = (1j*np.trace(rho @ (k1 @ k2-k2 @ k1))).real
    j, deriv, _ = evaluate(cov, [0,1,2], [1,2,3], steps=(1e-2, 1e-3, 1e-4))
    er = abs(entropy(restriction(cov,[0,1,2])) + np.trace(rab @ linalg.logm(rab)).real)
    rev = evaluate(cov,[1,2,3],[0,1,2])[0]
    return dict(fock_J=float(exact), J=j, trace_error=float(abs(exact-j)), entropy_error=float(er),
                swap_residual=float(abs(j+rev)), finite_differences=deriv)


def test_fock_commutator():
    record = check_ed()
    assert abs(record['J']) > 1e-4
    assert max(record[k] for k in ('trace_error','entropy_error','swap_residual')) < 1e-11
    errors = [abs(v-record['J']) for v in record['finite_differences'].values()]
    assert errors[-1] < 1e-8 and errors[0] > 3000 * errors[-1]
