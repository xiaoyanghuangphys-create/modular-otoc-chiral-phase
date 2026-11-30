"""Uniform static G bound for a single-orbital parity and arbitrary even X.

Doubled Slater graph for the vectorizations of rho^(1/2) and rho^(1/4) B
rho^(1/4). An even Gaussian unitary acting inside the doubled core of B
maps the first vector near the second. All exterior contractions commute
with this core unitary, including number-nonconserving even contractions.
"""
import numpy as np
from scipy.linalg import expm


def rotation(occ, u):
    """Return Q(B), rotation angle, and orthonormal rotation plane in eigenmodes."""
    a,b=np.sqrt(occ),np.sqrt(1-occ)
    f=np.sqrt(a*b)*u
    norm2=np.vdot(f,f).real
    alpha=1-2*np.vdot(u,occ*u).real
    qb=alpha**2+4*norm2**2
    if norm2==0:
        return qb,0.,None
    f=f/np.sqrt(norm2)
    theta=np.arctan2(2*norm2,alpha)
    if theta>np.pi/2:
        theta-=np.pi
    plane=np.column_stack([np.r_[a*f,b*f],np.r_[b*f,-a*f]])
    return qb,theta,plane


def envelope(occ,u,doubled_core,inner_projection):
    """doubled_core projects a matrix of mode vectors onto the real-space core.

    inner_projection = U0^dag in spectral coordinates, applied to each column.
    The trace-norm tail bound is independent of the determinant evaluation.
    """
    qb,theta,plane=rotation(occ,u)
    if plane is None:
        return dict(Qb=qb,theta=0.,tail_a=0.,tail_b=0.,overlap=1.,chi_overlap=0.,chi_tails=0.,chi=0.)
    local=doubled_core(plane)
    tails=np.linalg.norm(plane-local,axis=0)
    # The reference rotation and the local rotation act trivially off a ≤4-dimensional space.
    all_vectors=np.column_stack([plane,local])
    z,sv,_=np.linalg.svd(all_vectors,full_matrices=False)
    z=z[:,sv>1.e-13]
    ab=z.conj().T@plane
    lm=z.conj().T@local
    skew=np.array([[0.,1.],[-1.,0.]])
    uex=expm(theta*ab@skew@ab.conj().T)
    uin=expm(theta*lm@skew@lm.conj().T)
    iu=inner_projection(z)
    p=iu.conj().T@iu
    ident=np.eye(len(p))
    overlap=abs(np.linalg.det(ident+(uex.conj().T@uin-ident)@p))
    # The added guard exceeds observed ED/SVD/FFT discrepancies. Trace-distance
    # certification is numerical; the norm-tail bound avoids subtracting close numbers.
    via_overlap=2*qb*np.sqrt(max(0.,1-overlap**2)+1e-12)
    via_tails=4*qb*abs(theta)*(sum(tails)+1e-12)
    return dict(Qb=qb,theta=theta,tail_a=tails[0],tail_b=tails[1],overlap=overlap,
                chi_overlap=via_overlap,chi_tails=via_tails,chi=min(2*qb,via_overlap,via_tails))


def cylinder_envelopes(cyl,depth,gs,probe='orb1'):
    e=cyl.e.ravel()
    src=cyl.source(depth,probe)
    if src.shape[2]!=1:
        raise ValueError('The single-rotation construction requires rank-one parity')
    u=src.reshape(-1)/np.sqrt(cyl.ny)
    def inner(z):
        za,zb=np.split(z,2)
        return np.sqrt(e)[:,None]*za+np.sqrt(1-e)[:,None]*zb
    dim=2*cyl.width
    dx=np.repeat(abs(np.arange(cyl.width)-depth),2)
    dy=np.minimum(np.arange(cyl.ny),cyl.ny-np.arange(cyl.ny))
    dist=dy[:,None]+dx[None,:]
    rows=[]
    for g in gs:
        def project(z):
            pieces=[]
            for w in np.split(z,2):
                p=cyl.v @ w.reshape(cyl.ny,dim,-1)
                p=np.fft.ifft(p,axis=0,norm='ortho')*(dist<g)[:,:,None]
                p=cyl.v.conj().swapaxes(1,2) @ np.fft.fft(p,axis=0,norm='ortho')
                pieces.append(p.reshape(len(e),-1))
            return np.vstack(pieces)
        rows.append(dict(g=g,**envelope(e,u,project,inner)))
    return rows
