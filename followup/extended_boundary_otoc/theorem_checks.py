"""Evaluate flow-comparison ceilings and check the ancilla construction."""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def write(name, rows):
    with (HERE / "data" / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ceiling(s, eta, log_d):
    if s == 0 or eta == 0:
        return 0.
    t = np.pi * abs(s)
    log_kappa = t + np.log(-np.expm1(-2*t)) - np.log(2*np.pi)
    log_eta = np.log(eta)
    root = np.sqrt(2*(np.log(4)+log_d-log_eta))
    log_q = .5*log_eta + np.log(2+root)
    return np.exp(min(np.log(2.), np.log(2*np.sqrt(2.))+.5*(log_kappa+log_q)))


def ceilings():
    rows = []
    for mass in (-.5,-1.):
        source = HERE.parent / "growing_interval_cmi" / "data" / f"precision_fine_m{mass:g}_growing.csv"
        with source.open() as f:
            cases = list(csv.DictReader(f))
        for case in cases:
            ell, k = int(case["ell"]), int(case["k"])
            if k != 1 or ell not in (8,16,32,64,128,256):
                continue
            eta = float(case["cmi"])
            for scaling, s in (("fixed quarter",.25),("fixed one",1.),
                               ("logarithmic",np.log(ell)/(4*np.pi)),("ballistic",float(ell))):
                rows.append(dict(m=mass,W=2,ell=ell,k=k,eta=eta,time=scaling,s=s,
                                 source_ceiling=ceiling(s,eta,4*ell*np.log(2)),
                                 qubit_ceiling=ceiling(s,min(eta,2*np.log(2)),np.log(2))))
    write("theorem_ceilings.csv", rows)


def partial_trace(rho, dims, keep):
    trace = tuple(i for i in range(len(dims)) if i not in keep)
    axes = keep + trace
    blocks = rho.reshape(dims+dims).transpose(axes+tuple(i+len(dims) for i in axes))
    da = int(np.prod([dims[i] for i in keep]))
    db = rho.shape[0]//da
    return blocks.reshape(da,db,da,db).trace(axis1=1,axis2=3)


def power(rho, z):
    ev, u = np.linalg.eigh(rho)
    return (u*np.exp(z*np.log(ev))) @ u.conj().T


def entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    return -np.dot(ev,np.log(ev))


def cmi(rho, dims):
    return (entropy(partial_trace(rho,dims,(0,1))) + entropy(partial_trace(rho,dims,(1,2)))
            - entropy(partial_trace(rho,dims,(1,))) - entropy(rho))


def difference(rho, dims, probe, s):
    da,db,dc = dims
    u = power(rho,1j*s)
    v = np.kron(power(partial_trace(rho,dims,(0,1)),1j*s),np.eye(dc))
    obs = np.kron(probe,np.eye(db*dc))
    weight = power(rho,.25)
    delta = u.conj().T@obs@u-v.conj().T@obs@v
    return np.linalg.norm(weight@delta@weight)


def instance():
    rng = np.random.default_rng(718221)
    def random_density(dim):
        m = rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim))
        a = m@m.conj().T + dim*np.eye(dim)
        return a/a.trace()

    da,db,dc = 8,2,4
    uncoupled = np.kron(random_density(da),random_density(db*dc))
    coupled = random_density(da*db*dc)
    x = rng.normal(size=(da,da))+1j*rng.normal(size=(da,da))
    x /= np.linalg.norm(x,2)
    left, sv, right = np.linalg.svd(x)
    left_plus = sv+1j*np.sqrt(np.maximum(0,1-sv**2))
    unitaries = [(left*phase)@right for phase in (left_plus,left_plus.conj())]
    assert np.allclose(sum(unitaries)/2,x)
    zero = np.zeros_like(x)
    xhat = np.block([[zero,x],[x.conj().T,zero]])
    rows = []
    for mixing in (.02,.2):
        rho = (1-mixing)*uncoupled + mixing*coupled
        extended = np.kron(np.eye(2)/2,rho)
        eta = cmi(rho,(da,db,dc))
        refined = []
        errors = []
        for unitary in unitaries:
            # In the columns of change, the off-diagonal dilation is Z ⊗ I.
            change = np.block([[unitary,unitary],[np.eye(da),-np.eye(da)]])/np.sqrt(2)
            transform = np.kron(change,np.eye(db*dc))
            rotated = transform.conj().T@extended@transform
            refined.append(cmi(rotated,(2,da*db,dc)))
            errors.append(difference(rotated,(2,da*db,dc),np.diag([1.,-1.]),.25))
        e = difference(rho,(da,db,dc),x,.25)
        eh = difference(extended,(2*da,db,dc),xhat,.25)
        bound = ceiling(.25,min(eta,2*np.log(2)),np.log(2))
        assert max(refined) <= eta+2e-13 and abs(e-eh)<2e-13
        assert e <= np.mean(errors)+2e-13 and max(errors) <= bound+2e-13
        rows.append(dict(mixing=mixing,s=.25,eta=eta,qubit_eta_plus=refined[0],
                         qubit_eta_minus=refined[1],weighted_error=e,
                         dilation_error=eh,mean_reflection_error=np.mean(errors),qubit_ceiling=bound))
    write("theorem_instance.csv",rows)


if __name__ == "__main__":
    ceilings()
    instance()
