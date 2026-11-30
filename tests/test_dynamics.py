import unittest
import numpy as np
from scipy.linalg import expm
from chiral_modular import dynamics as d
from chiral_modular.models import projector_k, real_kernel, take_cov


def annihilators(n):
    a = np.zeros((n,2**n,2**n),complex)
    for i in range(n):
        for k in range(2**n):
            if k & (1 << i):
                a[i,k^(1<<i),k] = (-1)**bin(k% (1<<i)).count('1')
    return a


def bilinear(a,h):
    return sum(h[i,j]*(u.conj().T@v) for i,u in enumerate(a) for j,v in enumerate(a))


def parity(a,v):
    out=np.eye(len(a[0]),dtype=complex)
    for col in v.T:
        b=np.tensordot(col.conj(),a,axes=1)
        out=out @ (np.eye(len(out))-2*b.conj().T@b)
    return out


class Dynamics(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(873)
        self.a = annihilators(4)
        self.results = []

    def basis(self,n):
        return np.linalg.qr(self.rng.normal(size=(n,n))+1j*self.rng.normal(size=(n,n)))[0]

    def check_close(self,a,b,tol=3e-11):
        resid = float(np.max(np.abs(a-b)))
        self.results.append(resid)
        self.assertLess(resid,tol)

    def test_ed(self):
        # Generic full rank and full-rank restriction of an actual pure Slater projector.
        v = self.basis(4)
        u = self.basis(9)[:4,:4]
        slater = u@u.conj().T
        vs = [v@np.diag([.09,.23,.76,.95])@v.conj().T, slater]
        for cov in vs:
            e,v = d.eigcov(cov)
            h = (v*d.entanglement_energy(e,1e-14))@v.conj().T
            H = bilinear(self.a,h)
            rho = expm(-H)
            rho /= np.trace(rho)
            q4=expm(-H/4)/np.trace(expm(-H))**.25
            q2=q4@q4
            self.check_close(d.entropy(e), -np.sum(np.linalg.eigvalsh(rho)*np.log(np.linalg.eigvalsh(rho))))
            for rank in (1,2):
                probe = np.zeros((4,rank),complex)
                probe[:2,:]=self.basis(2)[:,:rank]
                B=self.basis(4)[:,:1]
                O = parity(self.a,probe)
                b = parity(self.a,B)
                for s in (-1.23,0,.45):
                    u = expm(1j*s*H)
                    X = u@O@u.conj().T
                    f = np.trace(q4@X@q4@b@q4@X@q4@b)
                    vec = (v.conj().T@probe) * np.exp(1j*s*d.entanglement_energy(e,1e-14))[:,None]
                    pairs = [vec,v.conj().T@B]*2
                    self.check_close(d.contour(e,pairs),f)
                    self.check_close(d.full_contour(e,pairs),f)
                    q = d.contour(e,[vec]*2)
                    self.check_close(q,np.trace(q2@O@q2@O))
                    self.assertLessEqual(abs(f),1+1e-13)
                    self.check_close(f.imag,0)
                    # Actual marginal on the first three modes embedded in the full space.
                    le,lv=d.eigcov(cov[:3,:3])
                    lh=np.zeros_like(cov)
                    lh[:3,:3]=(lv*d.entanglement_energy(le,1e-14))@lv.conj().T
                    lu=expm(1j*s*bilinear(self.a,lh))
                    Xloc=lu@O@lu.conj().T
                    loc=v.conj().T@expm(1j*s*lh)@probe
                    e2=d.contour(e,[vec]*2)+d.contour(e,[loc]*2)-2*d.contour(e,[vec,loc]).real
                    self.check_close(e2,np.linalg.norm(q4@(X-Xloc)@q4)**2)
                    fl=np.trace(q4@Xloc@q4@b@q4@Xloc@q4@b)
                    self.assertLessEqual(abs(f-fl),2*np.sqrt(max(e2.real,0))+1e-12)
                    eta=d.entropy(le)+d.entropy(np.linalg.eigvalsh(cov[2:,2:]))-d.entropy(np.linalg.eigvalsh(cov[2:3,2:3]))-d.entropy(e)
                    # d_A for two modes = 4 and d_C for one mode = 2; theorem3 uses 4 (conservative).
                    self.assertLessEqual(np.sqrt(max(0,e2.real)),d.theorem3(eta,s)+1e-7)
        print('ED/contour maximum residual',max(self.results))

    def test_tiny_occupations(self):
        # Analytic diagonal Fock weights avoid an ill-conditioned thermal matrix inverse.
        e=np.array([1e-14,.36,.73,1-1e-13])
        v,b=self.basis(4)[:,:2],self.basis(4)[:,:1]
        occ=((np.arange(16)[:,None] >> np.arange(4)) % 2)
        probs=np.prod(np.where(occ,e,1-e),axis=1)
        trueh=np.log1p(-e)-np.log(e)
        z=np.diag(probs**.25)
        O,B=parity(self.a,v),parity(self.a,b)
        errors=[]
        for t in (-4.6,.48,13.):
            u=np.exp(1j*t*(occ@trueh))
            X=u[:,None]*O*u.conj()[None,:]
            exact=np.trace(z@X@z@B@z@X@z@B)
            for cut in (1e-8,1e-11,1e-14):
                p=v*np.exp(1j*t*d.entanglement_energy(e,cut))[:,None]
                val=d.contour(e,[p,b]*2)
                errors.append(abs(val-exact))
                if cut==1e-14:
                    self.check_close(val,exact)
        print('near-singular analytic Fock residual (1e-14)',max(self.results),
              'largest cutoff effect',max(errors))

    def test_exact_support_extension(self):
        e=np.array([0.,.24,.76,1.])
        u,b=self.basis(4)[:,:2],self.basis(4)[:,:1]
        full=[]
        for h in (np.array([0,1.2,-1.2,0]),np.array([4.7,1.2,-1.2,8.9])):
            x=u*np.exp(.73j*h)[:,None]
            full.append(d.contour(e,[x,b]*2))
            self.check_close(full[-1],d.full_contour(e,[x,b]*2))
        self.check_close(full[0],full[1])

    def test_cylinder(self):
        pk=projector_k(8,7,-1)
        c=d.Cylinder(pk,3)
        sites=[(x,y) for x in range(3) for y in range(7)]
        self.check_close(c.real_cov(sites),take_cov(real_kernel(pk),sites))
        for probe in ('orb1','plus_y','onsite'):
            times=[-.6,0,1.]
            arr,q=d.fixed_source_map(c,0,probe,times,1e-11)
            r=d.orbitals(probe).shape[1]
            src=c.source(0,probe).reshape(-1,r)/np.sqrt(c.ny)
            e=c.e.ravel()
            self.check_close(q,d.contour(e,[src]*2))
            for i,s in enumerate(times):
                u=src*np.exp(1j*s*d.entanglement_energy(e,1e-11))[:,None]
                for x in range(c.ny):
                    w=src*np.repeat(np.exp(-1j*c.k*x),2*c.width)[:,None]
                    self.check_close(arr[i,x],d.contour(e,[u,w]*2))
        rows=d.truncations(c,[0,.5],[1e-11],[0,2,6],depth=0,distances=(1,))
        for row in rows:
            if row['ell']==6 or row['s']==0:
                self.assertLess(row['E'],4e-7)
        print('FFT/real-space maximum residual',max(self.results))


if __name__=='__main__':
    unittest.main()
