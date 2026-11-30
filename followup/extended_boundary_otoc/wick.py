"""Exact cyclic Wick contractions of centered number-conserving bilinears."""
import itertools
import numpy as np


def contour_blocks(occ, h, u_a, u_c, s, *, holes=None):
    """Precontract the quarter-contour lines for A(s), C, A(s), C.

    Each column of u_a, u_c is a local one-particle basis vector, expressed
    in the covariance eigenbasis. h=log((1-occ)/occ) is the modular energy.
    Supply holes separately to preserve probabilities below machine epsilon.
    Setting s=0 also permits an already-evolved u_a from another generator.
    """
    phase = np.exp(1j*s*h)
    return insertion_blocks(occ, holes, phase[:,None]*u_a, u_c)


def insertion_blocks(occ, holes, u_a, u_c):
    if holes is None:
        holes = 1-occ
    half = np.sqrt(occ)*np.sqrt(holes)
    w1 = occ**.25*holes**.75
    w3 = occ**.75*holes**.25
    # Only two diagonal-interval lines and two unequal-interval lines are needed.
    aa = u_a.conj().T @ (half[:,None]*u_a)
    cc = u_c.conj().T @ (half[:,None]*u_c)
    ac1 = u_a.conj().T @ (w1[:,None]*u_c)
    ac3 = u_a.conj().T @ (w3[:,None]*u_c)
    line = {}
    for i in range(4):
        for j in range(4):
            if i==j:
                continue
            if (j-i)%2 == 0:
                weight = aa if i%2==0 else cc
            elif i%2==0:
                weight = ac1 if (j-i)%4==1 else ac3
            else:
                weight = (ac1 if (j-i)%4==1 else ac3).conj().T
            # Fermionic time ordering after opening the trace just before insertion 0.
            line[i,j] = -weight if i<j else weight
    return line


def trace_product(a,b):
    return np.einsum("ij,ji->",a,b,optimize=False)


def four_point(b_a,b_c,blocks):
    """Exact centered quarter-regulated four point and its two cumulant orders.

    Input bilinears are implicitly centered by their own Gaussian expectations.
    No disconnected subtraction between order-one quantities is performed.
    """
    sources = (b_a,b_c,b_a,b_c)
    links = {(i,j):sources[i]@line for (i,j),line in blocks.items()}
    pairs = {(i,j):-trace_product(links[i,j],links[j,i])
             for i,j in itertools.combinations(range(4),2)}
    loops = []
    for i,j,k in itertools.permutations((1,2,3)):
        loops.append(-trace_product(links[0,i]@links[i,j],links[j,k]@links[k,0]))
    cumulant = sum(loops)
    background = pairs[0,2]*pairs[1,3]
    exchange = pairs[0,1]*pairs[2,3]+pairs[0,3]*pairs[1,2]
    return dict(cumulant=cumulant,exchange=exchange,background=background,
                connected=cumulant+exchange,total=background+exchange+cumulant,
                q_a=pairs[0,2],q_c=pairs[1,3])


def centered_norm(b, mean):
    """Many-body operator norm of dΓ(b)−mean, obtained from its Fock extrema."""
    eigenvalues = np.linalg.eigvalsh(b)
    upper = eigenvalues[eigenvalues>0].sum()
    lower = eigenvalues[eigenvalues<0].sum()
    return float(max(abs(upper-mean),abs(lower-mean)))


def kinetic_probe(ell, form="nearest", orbitals=2):
    """Bond-centered sin² envelope with first bond midpoint at u=1/ell.

    Site y lies at coordinate (y+1/2)/ell, so A has ell sites inside (0,1).
    For an infinite constant envelope the symbols are sin(p) and
    2 sin(p)−sin(2p)/2; their slopes agree at p=0.
    """
    terms = {"nearest":((1,1.),),"matched":((1,2.),(2,-.5))}
    b=np.zeros((ell,ell),complex)
    for hop,weight in terms[form]:
        y=np.arange(ell-hop)
        u=(y+.5+hop/2)/ell
        b[y+hop,y]=.5j*weight*np.sin(np.pi*u)**2
    return np.kron(b+b.conj().T,np.eye(orbitals))
