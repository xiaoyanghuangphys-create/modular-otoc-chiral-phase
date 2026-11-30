#!/usr/bin/env python3
"""Generate cylinder contours, spectrum, precision and measured-CMI locality data."""
import argparse
import csv
import json
import platform
from pathlib import Path
import sys
import time
import hashlib
import subprocess
import numpy as np
import scipy

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from chiral_modular.models import projector_k,band_invariants
from chiral_modular.dynamics import Cylinder,entanglement_energy,fixed_source_map,truncations,contour

MODELS={'m1':(-1,{}),'p1':(1,{}),'p3':(3,{}),'rev':(-1,{'reflect':True}),
        'aniso':(-1,{'anisotropy':.7}),'atomic':(3,{'atomic':True})}
PROBES=['orb1','onsite','plus_x','plus_y','minus_y']
NOISE=[.01,.05,.15,.3,.6,1.]
CUTOFF=1.e-11


def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def grid():
    """Tuple (model, parent Lx, cylinder W, Ly, times, (depth,probe) list, regularizer, noise, label)."""
    main=np.arange(-12,12.001,.125)
    coarse=np.arange(-8,8.01,.25)
    for name in MODELS:
        probes=[(0,p) for p in PROBES]+[(9,'orb1'),(1,'orb1'),(4,'orb1')]
        yield name,32,10,256,main,probes,CUTOFF,0.,'main'
    for width,n in [(6,256),(16,256),(10,32),(10,64),(10,128),(10,512),(10,1024)]:
        yield 'm1',max(32,2*width+4),width,n,coarse,[(0,'orb1')],CUTOFF,0.,'sizes'
    for name in ['m1','aniso','p3']:
        for cut in [1e-8,1e-14]:
            yield name,32,10,256,main[::4],[(0,'orb1'),(0,'plus_y'),(4,'orb1')],cut,0.,'precision'
    for n in (1024,2048,4096):
        yield 'm1',32,10,n,np.r_[np.arange(0,32.01,1.),np.arange(36,128.01,4.),160.,192.,224.,256.,320.,384.,448.,512.],[(0,'orb1')],CUTOFF,0.,'late'
    yield 'm1',32,10,8192,np.array([0.,64.,128.,256.,384.,448.,512.,640.,768.]),[(0,'orb1')],CUTOFF,0.,'late'
    yield 'm1',40,16,4096,np.array([0.,64.,128.,256.,384.,448.,512.]),[(0,'orb1')],CUTOFF,0.,'late_width'
    for cut in [1e-8,1e-14]:
        yield 'm1',32,10,4096,np.array([0.,64.,128.,256.,384.,448.,512.]),[(0,'orb1')],cut,0.,'late_precision'
    for width in (6,16):
        yield 'm1',max(32,2*width+4),width,2048,np.array([0.,16.,32.,64.,128.,256.]),[(0,'orb1')],CUTOFF,0.,'late_width'
    for p in NOISE:
        yield 'm1',32,10,256,coarse,[(0,'orb1')],CUTOFF,p,'noise'


def run(smoke=False):
    dat=ROOT/'data'
    maps=dat/'dynamics_maps'
    maps.mkdir(parents=True,exist_ok=True)
    manifest=[]
    conventions=[]
    nmap=0
    start=time.perf_counter()
    configs=grid() if not smoke else [('m1',12,4,16,np.arange(-1,1.01,.5),[(0,'orb1')],CUTOFF,0.,'smoke')]
    for name,lx,width,ny,times,measure,cut,noise,label in configs:
        mass,params=MODELS[name]
        pk=projector_k(lx,ny,mass,**params)
        c=Cylinder(pk,width,noise)
        chern,gap=band_invariants(lx,ny,mass,**params)
        if label in ('main','noise','smoke'):
            # In exact edge degeneracies polarization of eigensolver vectors is arbitrary.
            weights=np.abs(c.v.reshape(ny,width,2,2*width))**2
            np.savez_compressed(maps/f'spec_{name}_p{noise:g}.npz',ky=c.k,occ=c.e,
                h=entanglement_energy(c.e,cut),left=weights[:,0].sum(axis=1),
                right=weights[:,-1].sum(axis=1),
                center=(weights.sum(axis=2)*np.arange(width)[None,:,None]).sum(axis=1))
        for depth,probe in measure:
            f,q=fixed_source_map(c,depth,probe,times,cut)
            if label=='main' and depth==0 and probe=='orb1':
                # Independently evolve the probe initially at y, contracting it with
                # the static origin. Compare to the FFT fixed-source result at -y.
                v=c.source(0,probe).reshape(-1,1)/np.sqrt(ny)
                h=entanglement_energy(c.e,cut).ravel()
                for t in (-4.,-1.,0.,1.,4.):
                    it=np.flatnonzero(times==t)[0]
                    for y in (-9,-5,-1,0,1,5,9):
                        p=v*np.repeat(np.exp(-1j*c.k*y),2*width)[:,None]*np.exp(1j*t*h)[:,None]
                        moving=contour(c.e.ravel(),[p,v,p,v])
                        conventions.append(dict(model=name,W=width,Lx=lx,Ly=ny,depth=depth,probe=probe,
                            cutoff=cut,noise=noise,s=t,y=y,F_moving= float(moving.real),
                            F_fixed_at_y=f[it,y%ny].real,F_fixed_at_minus_y=f[it,(-y)%ny].real,
                            Fd=q.real**2,residual=abs(moving-f[it,(-y)%ny])))
            nmap+=1
            out=f'{label}_{name}_W{width}_Ly{ny}_{depth}_{probe}_e{cut:g}_p{noise:g}.npz'
            # Fourier layout gives both conventions without storing duplicate reflected arrays.
            np.savez_compressed(maps/out,F=f.real,s=times,Q=np.real(q),
                x=np.rint(np.fft.fftfreq(ny)*ny).astype(int))
            occupied_or_empty=np.minimum(c.e,1-c.e)
            resolved=occupied_or_empty[occupied_or_empty>1.e-14]
            manifest.append(dict(file=out,model=name,m=mass,reflect=params.get('reflect',False),
                anisotropy=params.get('anisotropy',1.),atomic=params.get('atomic',False),
                parent_chern=chern,parent_gap=gap,lx=lx,ny=ny,W=width,depth=depth,probe=probe,
                cutoff=cut,noise=noise,group=label,imag_resid=max(abs(f.imag).max(),abs(q.imag)),
                max_abs_F=np.max(abs(f)),smallest_resolved=float(resolved.min()) if resolved.size else None,
                n_endpoint_intol=int(np.sum(occupied_or_empty<=1.e-14)),Q=q.real))
        print('completed',label,name,width,ny,'maps',nmap,round(time.perf_counter()-start,1),flush=True)
    write_csv(dat/('dynamics_smoke.csv' if smoke else 'dynamics_manifest.csv'),manifest)
    if smoke:
        return
    write_csv(dat/'dynamics_conventions.csv',conventions)
    rows=[]
    for name in MODELS:
        m,params=MODELS[name]
        pk=projector_k(24,32,m,**params)
        for noise in ([0.]+NOISE if name=='m1' else [0.]):
            c=Cylinder(pk,6,noise)
            cutoffs=[1e-8,CUTOFF,1e-14] if name in ('m1','p3') and noise==0 else [CUTOFF]
            for z in truncations(c,[-1,0,.05,.25,.5,1,2,4],cutoffs,[0,1,2,3,4,5,6,7,8],
                                  probes=('orb1',),distances=(1,3,6,9,12,-1,-3,-6,-9,-12)):
                rows.append(dict(model=name,lx=24,ny=32,W=6,noise=noise,**z))
            print('completed truncation',name,noise,round(time.perf_counter()-start,1),flush=True)
    write_csv(dat/'dynamics_truncations.csv',rows)
    files=['src/chiral_modular/models.py','src/chiral_modular/dynamics.py','scripts/run_dynamics.py']
    meta=dict(seed='deterministic grids',versions=dict(python=platform.python_version(),
        numpy=np.__version__,scipy=scipy.__version__),files_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in files},
        revision=subprocess.run(['git','rev-parse','--verify','HEAD'],cwd=ROOT,capture_output=True,text=True).stdout.strip() or 'source hashes before initial commit',
        geometry='periodic parent, cylinder x=0,...,W-1 and y mod Ly, source (depth,0), target (depth,x); buffers use internal graph distance',
        convention='fixed source evolves with exp(+i s h); moving probe convention equals fixed-source F(s,-x)',
        contour='exact covariance weights; logarithm calculated using capped particle/hole probabilities only in time phases',
        thresholds=[.005,.01,.02,.04],elapsed_seconds=time.perf_counter()-start)
    (dat/'dynamics_run.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--smoke',action='store_true',help='write one quick, separately named diagnostic map')
    run(ap.parse_args().smoke)
