"""Whole-exterior mutual information by compression, with two analytic bounds."""
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import xlogy

from chiral_modular.models import take_cov


def entropy(cov):
    if not cov.size:
        return 0.
    e = np.clip(eigvalsh(cov, check_finite=False), 0., 1.)
    return float(-np.sum(xlogy(e,e) + xlogy(1-e,1-e)))


def dofs(sites):
    return np.column_stack([2*sites,2*sites+1]).ravel()


def box_sites(width, ly):
    i,j = np.indices((width,ly))
    return np.column_stack([i.ravel(),j.ravel()])


def distances(coords,core,lx,ly,wrap_x=False):
    diff=abs(coords[:,None]-np.asarray(core)[None])
    diff[...,1]=np.minimum(diff[...,1],ly-diff[...,1])
    if wrap_x:
        diff[...,0]=np.minimum(diff[...,0],lx-diff[...,0])
    return diff.sum(axis=-1).min(axis=1)


def parts(kernel,coords,core,ell,wrap_x=False):
    d=distances(coords,core,*kernel.shape[:2],wrap_x)
    masks=dict(A=d==0,B=(d>0)&(d<=ell),AB=d<=ell,C=d>ell,BC=d>0,AC=(d>ell)|(d==0))
    return masks


def dense_profile(cov,masks,cache):
    def ent(mask):
        key=mask.tobytes()
        if key not in cache:
            ix=dofs(np.flatnonzero(mask))
            cache[key]=entropy(cov[np.ix_(ix,ix)])
        return cache[key]
    s={k:ent(m) for k,m in masks.items()}
    s['R']=ent(np.ones_like(masks['A']))
    return dict(mi=s['A']+s['C']-s['AC'],cmi=s['AB']-s['B']-s['R']+s['BC'],
                local_increment=s['AB']-s['B'],domain_increment=s['R']-s['BC'],
                **{'S_'+k:v for k,v in s.items()})


def mi_bracket(a, cross):
    """Bounds for the exact finite-state MI. cross=C_CA in orbital order."""
    gram=cross.conj().T@cross
    vals=np.maximum(eigvalsh(gram),0.)
    frob2=float(vals.sum()); op2=float(vals[-1]); r=len(a)
    if op2==0.:
        return 0.,0.,0.
    # Rank perturbation/spectral shift bound also covers singular onsite matrices.
    trnorm=np.sqrt(vals).sum()
    z=min(.5,trnorm/(2*r))
    h=-xlogy(z,z)-xlogy(1-z,1-z)
    upper=4*r*h
    a_eigs=eigvalsh(a)
    log_bound=0.
    for alpha in (a_eigs.min(),1-a_eigs.max()):
        if alpha<=0:
            log_bound=float('inf')
            break
        split=2*op2/alpha
        small=r*((1+split)*np.log1p(split)-xlogy(split,split))
        large=2*frob2/alpha*np.log1p(alpha/split)
        log_bound+=small+large
    return 4*frob2, min(upper,log_bound,2*entropy(a)), frob2


def exterior_vectors(kernel,core,ext):
    delta=ext[:,None]-np.asarray(core)[None]
    blocks=kernel[delta[...,0]%kernel.shape[0],delta[...,1]%kernel.shape[1]]
    return blocks.transpose(0,2,1,3).reshape(2*len(ext),2*len(core))


def mode_mi(a, eig, couplings, order=12):
    """Gaussian MI to Ritz modes. Evaluate -log det of the Schur ratio."""
    x,w=np.polynomial.legendre.leggauss(order)
    boundaries=np.arange(-36.,1.,4.)
    log_t=(x[:,None]+1)*np.diff(boundaries)/2+boundaries[:-1]
    t=np.exp(log_t).ravel()
    weights=(np.exp(log_t)*w[:,None]*np.diff(boundaries)/2).ravel()
    inv=(x+1)/2
    t=np.r_[t,1/inv]; weights=np.r_[weights,w/(2*inv**2)]
    ident=np.eye(len(a))
    total=0.; overshoot=0.
    for es,onsite in ((eig,a),(1-eig,ident-a)):
        # Direct 2 x 2 expressions retain the leading quadratic term at tiny MI.
        for ti,wi in zip(t,weights):
            a_t=ti*ident+onsite
            d=couplings.conj().T@(couplings/(ti+es[:,None]))
            rel=np.linalg.solve(a_t,d)
            if len(a)==2:
                change=float((-np.trace(rel)+np.linalg.det(rel)).real)
            else:
                vals=eigvalsh(d,a_t,check_finite=False)
                change=np.expm1(np.log1p(-np.minimum(vals,1-1e-15)).sum())
            if change<=-1:
                overshoot=max(overshoot,-1-change)
                # PSD implies det ratio >= [t/(1+t)]^r; unresolved endpoints
                # contribute only below the separately reported small-t allowance.
                val=len(a)*np.log1p(1/ti)
            else:
                val=-np.log1p(change)
            total+=wi*val
    return total,overshoot


def exterior_mi(pk,kernel,width,core,ell,steps=(8,20),parent=False):
    lx,ly=pk.shape[:2]
    coords=box_sites(width,ly)
    ext=coords[distances(coords,core,lx,ly,parent)>ell]
    a=take_cov(kernel,core)
    cross=exterior_vectors(kernel,core,ext)
    # A momentum-independent projector has exactly on-site real-space support.
    # FFT roundoff at an exactly empty orbital otherwise enters a singular resolvent.
    if np.all(pk == pk[0, 0]):
        cross.fill(0.)
    low,upper,frob2=mi_bracket(a,cross)
    entry=dict(lower=low,upper=upper,cross_frob_squared=frob2,
               n_exterior=len(ext),endpoint_guard=0.)
    if not frob2:
        return dict(**entry,mi_k1=0.,mi_k2=0.,quad_delta=0.,krylov_delta=0.)
    def apply(vec):
        columns=vec.shape[1]
        buf=np.zeros((lx,ly,2,columns),complex)
        buf[ext[:,0],ext[:,1]]=vec.reshape(len(ext),2,columns)
        evolved=np.fft.ifft2(pk@np.fft.fft2(buf,axes=(0,1)),axes=(0,1))
        return evolved[ext[:,0],ext[:,1]].reshape(len(vec),columns)
    u=np.linalg.svd(cross,full_matrices=False)[0]
    basis=np.empty((len(cross),max(steps)*u.shape[1]),complex)
    hbas=np.empty_like(basis)
    ncol=0; series=[]
    for k in range(1,max(steps)+1):
        b=len(u.T)
        basis[:,ncol:ncol+b]=u
        h=apply(u)
        hbas[:,ncol:ncol+b]=h
        ncol+=b
        q=basis[:,:ncol]
        if k in steps:
            t=q.conj().T@hbas[:,:ncol]
            eig,v=eigh((t+t.conj().T)/2,check_finite=False)
            eig=np.clip(eig,0,1)
            coeff=v.conj().T@(q.conj().T@cross)
            mi,over=mode_mi(a,eig,coeff)
            series.append(mi)
            entry['endpoint_guard']=max(over,entry['endpoint_guard'])
            if k==max(steps):
                alt,_=mode_mi(a,eig,coeff,8)
                entry['quad_delta']=abs(mi-alt)
        if k<max(steps):
            for _ in range(2):
                h-=q@(q.conj().T@h)
            u,r=np.linalg.qr(h,mode='reduced')
            keep=abs(r.diagonal())>2e-14
            if not np.any(keep):
                # Invariant subspace, e.g. exact compact support.
                t=q.conj().T@hbas[:,:ncol]; eig,v=eigh((t+t.conj().T)/2)
                mi,over=mode_mi(a,np.clip(eig,0,1),v.conj().T@(q.conj().T@cross))
                return dict(**{**entry,'endpoint_guard':max(over,entry['endpoint_guard'])},
                            mi_k1=series[0] if series else mi,mi_k2=mi,
                            quad_delta=0.,krylov_delta=abs(mi-series[0]) if series else 0.)
            u=u[:,keep]
    return dict(**entry,mi_k1=series[0],mi_k2=series[-1],krylov_delta=abs(series[-1]-series[0]))
