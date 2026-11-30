"""Check every Gaussian cyclic sign and regulator against a genuine Fock trace."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"followup"/"extended_boundary_otoc"))
from wick import contour_blocks, four_point, kinetic_probe, centered_norm


def lift(matrix):
    n=len(matrix)
    lowers=[]
    for j in range(n):
        z=np.zeros((2**n,2**n))
        for state in range(2**n):
            if (state>>j)&1:
                parity=bin(state&((1<<j)-1)).count("1")
                z[state^(1<<j),state]=(-1)**parity
        lowers.append(z)
    return sum(matrix[i,j]*lowers[i].T@lowers[j] for i in range(n) for j in range(n))


def test_centered_quarter_bilinears_against_fock_trace():
    rng=np.random.default_rng(2027)
    modes=4
    u=np.linalg.qr(rng.normal(size=(modes,modes))+1j*rng.normal(size=(modes,modes)))[0]
    a,c=u[:,:2],u[:,2:]
    ba=np.array([[.4,.3j],[-.3j,-.2]])
    bc=np.array([[-.7,.1+.4j],[.1-.4j,.2]])
    occ=np.array([.063,.23,.68,.982])
    energies=np.log((1-occ)/occ)
    rho=np.prod([np.where((np.arange(2**modes)>>i)&1,n,1-n) for i,n in enumerate(occ)],axis=0)
    for s in (0.,1.31,-.35):
        moved=np.exp(1j*s*energies)[:,None]*a
        A,C=(lift(v@b@v.conj().T) for v,b in [(moved,ba),(c,bc)])
        mean=np.dot(rho,np.diag(A))
        A=A-mean*np.eye(len(rho))
        C=C-np.dot(rho,np.diag(C))*np.eye(len(rho))
        R=np.diag(rho**.25)
        f=np.trace(R@A@R@C@R@A@R@C)
        auto_a=np.trace(R@R@A@R@R@A)
        auto_c=np.trace(R@R@C@R@R@C)
        ac1=np.trace(R@A@R@C@R@R)
        ac3=np.trace(R@A@R@R@R@C)
        exchange=ac1**2+ac3**2
        result=four_point(ba,bc,contour_blocks(occ,energies,a,c,s))
        np.testing.assert_allclose(result["total"],f,atol=3e-15,rtol=0)
        np.testing.assert_allclose(result["q_a"],auto_a,atol=3e-15,rtol=0)
        np.testing.assert_allclose(result["q_c"],auto_c,atol=3e-15,rtol=0)
        np.testing.assert_allclose(result["exchange"],exchange,atol=3e-15,rtol=0)
        np.testing.assert_allclose(result["cumulant"],f-exchange-auto_a*auto_c,atol=3e-15,rtol=0)
        np.testing.assert_allclose(centered_norm(ba,mean),np.linalg.norm(A,2),atol=3e-15,rtol=0)


def test_stack_and_bond_envelope():
    ell=4
    b=kinetic_probe(ell,orbitals=1)
    np.testing.assert_allclose(2*b[1,0].imag,np.sin(np.pi/ell)**2)
    np.testing.assert_allclose(b,b.conj().T)
    p=np.linspace(.22,.77,ell)
    u=np.eye(ell)
    h=np.log((1-p)/p)
    one=four_point(b,b,contour_blocks(p,h,u,u,.6))
    doubled=np.kron(b,np.eye(2))
    two=four_point(doubled,doubled,contour_blocks(np.repeat(p,2),np.repeat(h,2),np.eye(2*ell),np.eye(2*ell),.6))
    np.testing.assert_allclose(two["cumulant"],2*one["cumulant"],atol=1e-15,rtol=0)
    np.testing.assert_allclose(two["exchange"],4*one["exchange"],atol=1e-15,rtol=0)
