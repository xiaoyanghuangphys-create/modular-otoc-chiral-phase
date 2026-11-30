"""Reproduce the matched MI, geometry, multi-site and disk-boundary controls."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import sys
import argparse
import csv
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(HERE/'src'),str(HERE.parents[1]/'src')]
from chiral_modular.models import projector_k, real_kernel, take_cov, band_invariants
from exterior_information import parts,dense_profile,exterior_mi,box_sites,distances,entropy


OUTPUT=HERE/'data'


def table(name,rows):
    with (OUTPUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)


def models():
    labels=[(m,1.,False,False) for m in (-1.8,-1.5,-1.2,-1.,-.5,-1.1,-1.02,-.98,-.9,2.2,2.5,2.8,3.)]
    labels += [(m,ax,False,False) for m in (-1.,-1.5) for ax in (.7,1.1)]
    labels += [(m,1.,True,False) for m in (-1.,-1.5,-.5)]+[(0.,1.,False,True)]
    rows=[]
    for m,ax,rf,atomic in labels:
        c,sampled=band_invariants(100,100,m,anisotropy=ax,reflect=rf,atomic=atomic)
        # For fixed x, |d|² is affine in cos(ky); minimize on the two endpoints.
        # The remaining quadratic in cos(kx) has its stationary point in [-1,1]
        # only for a positive leading coefficient and on that interval.
        candidates=[]
        for y in (1.,-1.):
            vals=[-1.,1.]
            if ax<1:
                vals.append(np.clip(-(m+y)/(1-ax**2),-1.,1.))
            for x in vals:
                candidates.append(ax**2*(1-x*x)+(m+x+y)**2)
        gap=2. if atomic else 2*np.sqrt(min(candidates))
        rows.append(dict(m=m,ax=ax,tau=-1 if rf else 1,atomic=atomic,chern=c,gap=gap,
                         grid_gap=sampled,chern_mesh=100))
    table('models.csv',rows)


def dense(smoke=False):
    rows=[]
    for m in ((-1.5,) if smoke else (-1.8,-1.5,-1.2,-1.,-.5,-1.1,-1.02,-.98,-.9,2.2,2.5,2.8,3.)):
        lx,ly,w=24,36,9
        ker=real_kernel(projector_k(lx,ly,m)); co=box_sites(w,ly); cov=take_cov(ker,co)
        allsites=box_sites(lx,ly); cache={}; parentcache={}
        def parent_entropy(mask):
            if mask.sum()>len(mask)/2:mask=~mask
            k=mask.tobytes()
            if k not in parentcache:parentcache[k]=entropy(take_cov(ker,allsites[mask]))
            return parentcache[k]
        for lbl,depth in [('edge',0),('depth1',1),('interior',w//2),('pair',0),('bent',0)]:
            if lbl in ('pair','bent','depth1') and m not in (-1.5,-1.,-.5,2.5):continue
            core=[(depth,0)]
            if lbl in ('pair','bent'):core.append((depth,1))
            if lbl=='bent':core.append((depth+1,0))
            for ell in ([1,3] if smoke else [1,2,3,4,6,8,10]):
                masks=parts(ker,co,core,ell)
                res=dense_profile(cov,masks,cache)
                pm=parts(ker,allsites,core,ell,True)
                # Pure parent complement reduction, independent entropy checks in tests.
                h={k:parent_entropy(v) for k,v in pm.items()}
                parentmi=h['A']+h['C']-h['AC']
                parenteta=h['AB']+h['BC']-h['B']
                rows.append(dict(m=m,lx=lx,ly=ly,W=w,location=lbl,depth=depth,core=len(core),
                    ell=ell,complete_parent_buffer=pm['AB'].sum()==masks['AB'].sum(),
                    parent_MI=parentmi,parent_CMI=parenteta,**res))
        table('geometry_controls.csv',rows)
        print('dense',m,flush=True)


def large_mi(smoke=False):
    rows=[]
    masses=(-1.5,) if smoke else (-1.5,-1.,-.5,2.5,3.)
    for m in masses:
        for lx,ly,w,radii in ((96,144,44,[4,8,12,16,20,24,30,36,40]),
                              (96,144,8,[4,8,12,20,30,40,50,64]),
                              (64,96,24,[4,8,12,16,20])):
            pk=projector_k(lx,ly,m);ker=real_kernel(pk)
            for ell in ([4] if smoke else radii):
                a=exterior_mi(pk,ker,w,[(0,0)],ell)
                rows.append(dict(m=m,lx=lx,ly=ly,W=w,ell=ell,depth=0,core=1,
                    reaches_other_cut=ell>=w-1,**a))
            table('exterior_mi.csv',rows)
            print('MI',m,lx,ly,w,flush=True)



def matched_mi(smoke=False):
    rows=[]
    for m in ((-1.5,) if smoke else (-1.5,-1.,-.5,2.5,3.)):
        for lx,ly,w,whole in ((192,240,64,False),(96,144,96,True)):
            pk=projector_k(lx,ly,m)
            ker=real_kernel(pk)
            for ell in ([4] if smoke else [4,8,12,16,20,24,30,40]):
                result=exterior_mi(pk,ker,w,[(0,0)],ell,parent=whole)
                rows.append(dict(m=m,lx=lx,ly=ly,W=w,ell=ell,full_pure_parent=whole,**result))
            table('matched_mi.csv',rows)
            print('matched MI',m,lx,ly,flush=True)

def disk():
    rows=[]
    for m in (-1.5,-1.,-.5,2.5):
        lx=ly=48
        ker=real_kernel(projector_k(lx,ly,m))
        grid=box_sites(lx,ly)
        for radius in (5,8,10):
            center=np.array([24,24])
            co=grid[np.sum((grid-center)**2,axis=1)<=radius**2]
            # Rightmost lattice site is a tip. Freeze normal direction, use a
            # second point one layer inward to record lattice placement sensitivity.
            cov=take_cov(ker,co);cache={}
            for dep in (0,1):
                core=[(24+radius-dep,24)]
                for ell in (1,2,3,4,6):
                    res=dense_profile(cov,parts(ker,co,core,ell),cache)
                    rows.append(dict(m=m,lx=lx,radius=radius,depth=dep,ell=ell,n_sites=len(co),**res))
        table('disk_buffer.csv',rows)


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--only',choices=['models','dense','mi','matched-mi','disk','all'],default='all')
    a.add_argument('--smoke',action='store_true')
    a.add_argument('--output',type=Path,help='Directory for generated CSVs')
    opt=a.parse_args()
    OUTPUT=opt.output or (HERE/'data'/'controls_smoke' if opt.smoke else HERE/'data')
    OUTPUT.mkdir(parents=True,exist_ok=True)
    if opt.only in ('models','all'):models()
    if opt.only in ('dense','all'):dense(opt.smoke)
    if opt.only in ('mi','all'):large_mi(opt.smoke)
    if opt.only in ('matched-mi','all'):matched_mi(opt.smoke)
    if opt.only in ('disk','all'):disk()
