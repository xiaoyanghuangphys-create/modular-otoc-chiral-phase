"""Fixed-W marginal endpoint atlas, direct band-factor SVD and local spectral weights."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

import argparse
import csv
import hashlib
import json
import platform
import time
from pathlib import Path
import sys
import numpy as np
import scipy
from scipy.optimize import minimize_scalar

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'src'))
from strip_spectrum import strip_svd, special_momenta

MASS=(-1.8,-1.5,-1.2,-1.,-.5,-1.1,-1.02,-.98,-.90,2.2,2.5,2.8,3.)
ATLAS=(-1.5,-1.,-.5,2.5,3.)
WIDTH=(1,2,4,6,8,10,12,16,24,32,44,64)


def settings():
    return [(f'm{m:g}',m,1.,1,False) for m in MASS]+[
        (f'm{m:g}_ax{ax}',m,ax,1,False) for m in (-1.,-1.5) for ax in (.7,1.1)]+[
        (f'm{m:g}_reflect',m,1.,-1,False) for m in (-1.5,-1.,-.5)]+[('atomic',0,1.,1,True)]


def tabs(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def run(smoke=False):
    dat=HERE/'data'
    if smoke:dat=dat/'spectral_smoke'
    dat.mkdir(parents=True,exist_ok=True)
    scan=[];cumulative=[];detail={};start=time.time()
    for name,m,ax,tau,atomic in settings():
        if smoke and name not in ('m-1.5','m-1','m-0.5'):continue
        rich=(m in ATLAS and tau==1 and not atomic)
        ws=WIDTH if rich else (1,2,4,8,16)
        if atomic:ws=(1,2,8)
        if smoke:ws=(2,4)
        for W in ws:
            nx=max(144,4*W)
            if rich and W<=16:nk=96
            else:nk=48 if W<=24 else 32
            roots=special_momenta(m,ax,atomic)
            if (not rich) or W>24:nk=min(nk,48)
            if smoke:nk=24
            kgrid=2*np.pi*np.arange(nk)/nk-np.pi
            # Sample both signs. Exact endpoints are appended to the regular grid.
            extras=[v for k in roots for v in (-k,k) if not np.any(abs(kgrid-v)<1e-12)]
            ky=np.r_[kgrid,extras]
            depths=np.array([0,min(1,W-1),W//2,W-1])
            ps=[];weights=[]
            for k in ky:
                pr,vec=strip_svd(m,ax,tau,k,W,nx,atomic)
                ps.append(pr)
                weights.append((abs(vec.reshape(2,W,2,2*W)[:,depths])**2).sum(axis=2))
            ps=np.array(ps);weights=np.array(weights)
            # Calibrate a conservative small-singular-value resolution scale.
            sf=16*np.finfo(float).eps*np.sqrt(nx*2*W)
            prob_floor=sf**2
            exact=(atomic or bool(roots) and W>=2)
            low=ps[:,:,0]
            if exact:
                kbest=0. if atomic else roots[0]
            else:
                kbest=float(ky[np.argmin(low.min(axis=1))])
            minimum=low.min()
            coarse=low[:nk:2].min()
            if not exact and minimum>prob_floor:
                # Independently bracket all sampled local minima in the positive half mesh.
                positive=[i for i in range(nk) if kgrid[i]>=-1e-12]
                step=2*np.pi/nk
                for i in positive:
                    if low[i].min()>min(low[(i-1)%nk].min(),low[(i+1)%nk].min()):continue
                    obj=lambda k: float(np.log(strip_svd(m,ax,tau,k,W,nx)[0][:,0].min()))
                    opt=minimize_scalar(obj,bounds=(kgrid[i]-step,kgrid[i]+step),
                                        method='bounded',options=dict(xatol=1e-7))
                    if np.exp(opt.fun)<minimum:minimum=np.exp(opt.fun);kbest=abs(opt.x)
            check=strip_svd(m,ax,tau,kbest,W,2*nx,atomic)[0][:,0]
            medium=strip_svd(m,ax,tau,kbest,W,nx,atomic)[0][:,0]
            scan.append(dict(model=name,m=m,ax=ax,tau=tau,W=W,Nx=nx,Nky=nk,
                special_ky='|'.join(f'{k:.14g}' for k in roots),exact_multiplicity=W if atomic else W-1 if exact else 0,
                ky_min=kbest,coarse_raw_min=coarse,fine_raw_min=low.min(),raw_adaptive_min=minimum,
                particle_min_at_k=medium[0],hole_min_at_k=medium[1],particle_double_Nx=check[0],hole_double_Nx=check[1],
                prob_floor=prob_floor,status='exact zero' if exact else 'unresolved' if minimum<=prob_floor else 'resolved sample'))
            if (rich and W in (2,4,8,16,32,64)) or (not atomic and W in (4,16)):
                gid=f'{name}_W{W}'
                detail[gid+'_ky']=ky
                detail[gid+'_p']=ps
                detail[gid+'_weights']=weights.astype('float32')
                detail[gid+'_depths']=depths
                # Exclude extra exact design points from the measure integral. Store per-sector weights.
                for twist in (0,.5):
                    pp,ww=ps[:nk],weights[:nk]
                    if twist:
                        pp=[];ww=[]
                        for k in kgrid+np.pi/nk:
                            pr,vec=strip_svd(m,ax,tau,k,W,nx,atomic)
                            pp.append(pr);ww.append((abs(vec.reshape(2,W,2,2*W)[:,depths])**2).sum(axis=2))
                        pp=np.array(pp);ww=np.array(ww)
                    for level in (1e-3,1e-6,1e-9,1e-12,1e-18,1e-24):
                        for j,depth in enumerate(depths):
                            mm=((pp<=level)*ww[:,:,j,:]).sum(axis=(0,2))/nk
                            cumulative.append(dict(model=name,W=W,Nky=nk,twist=twist,depth=int(depth),threshold=level,
                                particle_weight=mm[0],hole_weight=mm[1]))
            print(name,W,'%.3g'%minimum,scan[-1]['status'],flush=True)
        # Write checkpoints at model boundaries.
        tabs(dat/'spectral_margins.csv',scan)
        if cumulative:tabs(dat/'spectral_core_cdf.csv',cumulative)
        np.savez_compressed(dat/'spectral_atlas.npz',**detail)
    meta=dict(runtime_seconds=round(time.time()-start,2),python=platform.python_version(),
              numpy=np.__version__,scipy=scipy.__version__,machine=platform.machine(),precision='double complex',
              weights='sum of squared spinor entries at site; float32 storage only, accumulation in float64',
              index='model_Wwidth_ky, _p[k, particle_or_hole, ascending_rank], _weights[k,p_or_h,depth_index,rank], _depths',
              quadrature='uniform transverse periodization, repeated at twice Nx at minimizing momentum',
              src_sha256={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in ['src/strip_spectrum.py','scripts/run_spectral.py']})
    (dat/'spectral_manifest.json').write_text(json.dumps(meta,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--smoke',action='store_true');run(p.parse_args().smoke)
