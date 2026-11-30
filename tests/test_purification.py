"""Independent Fock-space/Hodge and general even-exterior checks."""
import itertools
import unittest
import numpy as np
from scipy.linalg import expm
from chiral_modular.purification import envelope,rotation
from chiral_modular.dynamics import entanglement_energy, contour
from test_dynamics import annihilators,bilinear,parity


def hodge_matrix(n):
    t=np.zeros((2**n,2**n))
    for b in range(2**n):
        js=[j for j in range(n) if b & (1<<j)]
        k=len(js)
        t[b^((1<<n)-1),b]=(-1)**(sum(js)-k*(k-1)//2)
    return t


def wedge(columns):
    n=columns.shape[1]
    ret=np.zeros((2**n,2**n),complex)
    for ids in itertools.combinations(range(2*n),n):
        idx=sum(1<<i for i in ids)
        ret[idx%(1<<n),idx>>n]=np.linalg.det(columns[list(ids)])
    return ret.ravel()


class Purification(unittest.TestCase):
    def test_fock_space_static_bound(self):
        n=4
        a=annihilators(n)
        rng=np.random.default_rng(3590)
        v=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
        e=np.array([.04,.19,.57,.92])
        A=(v*entanglement_energy(e,1e-14))@v.conj().T
        H=bilinear(a,A)
        y=expm(-H/2)/np.sqrt(np.trace(expm(-H)))
        q4=expm(-H/4)/np.trace(expm(-H))**.25
        target=np.eye(n)[:,1:2]
        b=parity(a,target)
        z=q4@b@q4
        qb=np.trace(z@z).real
        t=hodge_matrix(n)
        psi=(y@t.T).ravel()
        phi=(z@t.T).ravel()/np.sqrt(qb)
        src=(v.conj().T@target).ravel()
        q,angle,plane=rotation(e,src)
        self.assertAlmostEqual(q,qb,places=12)
        v2=np.kron(np.eye(2),v)
        u0=v2 @ np.vstack([np.diag(np.sqrt(e)),np.diag(np.sqrt(1-e))])
        ab=v2@plane
        skew=np.array([[0,1],[-1,0]])
        uex=expm(angle*ab@skew@ab.conj().T)
        self.assertAlmostEqual(abs(np.vdot(wedge(u0),psi)),1,places=12)
        self.assertAlmostEqual(abs(np.vdot(wedge(uex@u0),phi)),1,places=12)
        # Inside includes sites 1 and 3. The exterior {0,2} is disconnected.
        inside=np.tile([False, True,False,True],2)
        core=ab*inside[:,None]
        uin=expm(angle*core@skew@core.conj().T)
        approx=wedge(uin@u0)
        def local(z):return v2.conj().T@(inside[:,None]*(v2@z))
        def inner(z):return u0.conj().T@v2@z
        cert=envelope(e,src,local,inner)
        self.assertAlmostEqual(abs(np.vdot(approx,phi)),cert['overlap'],places=12)
        # Even Hermitian contraction with creation/annihilation *pairs* and hopping.
        part=(.23+.49j)*a[0]@a[2]+(.5-.1j)*a[0].conj().T@a[2]
        X=part+part.conj().T+.3*a[0].conj().T@a[0]
        X=X/np.linalg.norm(X,2)
        XX=np.kron(X,t@X.T@t.T)
        exp=lambda st: np.vdot(st,XX@st)
        self.assertAlmostEqual(abs(exp(approx)-exp(psi)),0,places=12)
        exact=np.trace(X@z@X@z)-qb*np.trace(X@y@X@y)
        self.assertAlmostEqual(abs(exact-qb*(exp(phi)-exp(psi))),0,places=12)
        self.assertLessEqual(abs(exact),cert['chi'])
        print('purification Fock residual',abs(exact-qb*(exp(phi)-exp(psi))),
              'overlap residual',abs(abs(np.vdot(approx,phi))-cert['overlap']))

    def test_phase_guard(self):
        rng=np.random.default_rng(973)
        e=np.array([0.,1e-12,.14,.57,.97,1-1e-12,1.])
        u,b=np.linalg.qr(rng.normal(size=(7,2))+1j*rng.normal(size=(7,2)))[0].T
        d=np.sqrt(e*(1-e))*abs(u)**2
        w=d.sum();tail=d[np.minimum(e,1-e)<1e-11].sum()
        bound=2*np.sqrt(8*(w*w-max(0.,w-2*tail)**2))
        for _ in range(15):
            x=u*np.exp(1j*rng.uniform(size=len(e))*8)
            v=x.copy()
            mask=np.minimum(e,1-e)<1e-11
            v[mask]*=np.exp(1j*rng.uniform(size=mask.sum())*20)
            E2=(contour(e,[x[:,None]]*2)+contour(e,[v[:,None]]*2)
                -2*contour(e,[x[:,None],v[:,None]]).real).real
            analytic=8*(w*w-abs(np.vdot(x,np.sqrt(e*(1-e))*v))**2)
            self.assertAlmostEqual(E2,analytic,places=12)
            f=lambda a:contour(e,[a[:,None],b[:,None]]*2)
            self.assertLessEqual(abs(f(x)-f(v)),bound)


if __name__=='__main__':
    unittest.main()
