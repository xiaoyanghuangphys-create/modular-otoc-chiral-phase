"""Independent occupied/empty factor SVD at three late ridge points; direct contours."""
import argparse
from pathlib import Path
import sys

from dynamics_candidate import HERE, REPO, write_table
import numpy as np
from chiral_modular.models import bloch_field
sys.path.insert(0,str(REPO/'scripts'))
import check_depth_svd as legacy


def spectrum(lx,ly,width,m):
    dx,dy,dz=bloch_field(lx,ly,m)
    phase=np.exp(2j*np.pi*np.arange(width)[:,None]*np.arange(lx)/lx)/np.sqrt(lx)
    p=np.empty((ly,2*width)); h=np.empty_like(p)
    base=np.empty((ly,2*width,2*width),complex)
    unit_error=0.; completeness_error=0.
    for start in range(0,ly,64):
        ids=slice(start,min(start+64,ly))
        z=dz[:,ids].T; x=dx[:,ids].T; y=dy[:,ids].T
        ham=np.empty((*z.shape,2,2),complex)
        ham[...,0,0]=z; ham[...,1,1]=-z; ham[...,0,1]=x-1j*y;ham[...,1,0]=x+1j*y
        spin=np.linalg.eigh(ham)[1]
        factors=[]
        for j in (0,1):
            coeff=phase[None,:,:,None]*spin[...,j][:,None,:,:]
            factors.append(coeff.transpose(0,1,3,2).reshape(len(z),2*width,lx))
        a,b=factors
        cov=a@a.conj().swapaxes(1,2)
        e,mid=np.linalg.eigh(cov); low=e<.25; high=e>.75
        av,ap,_=np.linalg.svd(a,full_matrices=False)
        bv,bh,_=np.linalg.svd(b,full_matrices=False)
        ep,eh=ap[:,::-1]**2,bh**2
        v=np.where(low[:,None,:],av[:,:,::-1],np.where(high[:,None,:],bv,mid))
        base[ids]=v; p[ids]=np.where(low,ep,np.where(high,1-eh,e))
        h[ids]=np.where(low,1-ep,np.where(high,eh,1-e))
        unit_error=max(unit_error,abs(v.conj().swapaxes(1,2)@v-np.eye(2*width)).max())
        completeness_error=max(completeness_error,abs(cov+b@b.conj().swapaxes(1,2)-np.eye(2*width)).max())
    return p,h,base,unit_error,completeness_error


def run(dest):
    lx,ly,width,m=64,4096,10,-1.5
    if (ly,width,legacy.GAP)!=(legacy.LY,legacy.WIDTH,8):
        raise ValueError('The archived QR overlap expects W=10, Ly=4096, gap=8.')
    p,h,v,unit,comp=spectrum(lx,ly,width,m)
    source=v[:,0,:].conj()/np.sqrt(ly)
    k=2*np.pi*np.arange(ly)/ly
    q=legacy.contour(p,h,[source,source])
    qb,overlap,chi=legacy.local_overlap(p,h,source,v)
    if max(abs(q-qb),unit,comp)>1e-11:
        raise ArithmeticError('Independent bands, basis or purification normalization failed')
    weights=np.sqrt(p*h)*abs(source)**2; total=weights.sum()
    rows=[]
    for s,y,eps in [(128,-118,.001),(192,-176,.001),(768,-700,.00025)]:
        target=source*np.exp(-1j*k*y)[:,None]
        for cut in (1e-8,1e-11,1e-14,1e-22,1e-29):
            phase=np.exp(1j*s*(np.log(np.maximum(h,cut))-np.log(np.maximum(p,cut))))
            probe=source*phase
            g=legacy.contour(p,h,[probe,target,probe,target])-q*q
            lost=min(total,2*weights[np.minimum(p,h)<cut].sum())
            guard=2*np.sqrt(8*lost*(2*total-lost))
            margin=abs(g.real)-guard-chi-8*eps-1e-8
            rows.append(dict(m=m,Lx=lx,Ly=ly,W=width,time=s,y=y,cutoff=cut,G=g.real,
                      imag=g.imag,Q=q.real,phase_guard=guard,minimum_particle=p.min(),minimum_hole=h.min(),
                      basis_unitarity=unit,bands_completeness=comp,uniform_static_correction=chi,
                      purification_overlap=overlap,inner_gap=8,operator_norm_eps=eps,numerical_allowance=1e-8,
                      strict_margin=margin,range_one_depth_lower=abs(y)-8+1 if margin>0 else 0))
    write_table(dest,rows)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=HERE/'data/dynamics_phase_svd.csv')
    run(ap.parse_args().output)
