#!/usr/bin/env python3
"""Calculate a uniform regulated static correction and nearest-neighbor depth witnesses."""
import csv
import hashlib
import json
import platform
import scipy
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from chiral_modular.dynamics import Cylinder
from chiral_modular.models import projector_k
from chiral_modular.purification import cylinder_envelopes
from run_dynamics import MODELS,write_csv

def run():
    dat=ROOT/'data'
    manifest=list(csv.DictReader((dat/'dynamics_manifest.csv').open()))
    tails,certs=[],[]
    for row in manifest:
        if row['group'] not in ('main','noise','late') or row['probe']!='orb1' or row['depth']!='0':
            continue
        if row['group']=='late' and row['ny']!='4096':
            continue
        m,params=MODELS[row['model']]
        lx,ny,width=map(int,[row['lx'],row['ny'],row['W']])
        noise=float(row['noise'])
        cyl=Cylinder(projector_k(lx,ny,m,**params),width,noise)
        gs=range(1,27) if row['group']!='late' else (1,2,3,4,5,6,8,10,12,16,20,24)
        series=cylinder_envelopes(cyl,0,gs)
        ident=dict(model=row['model'],noise=noise,W=width,Lx=lx,Ly=ny,probe='orb1',cutoff=row['cutoff'])
        # Bound *arbitrary* exact phases in capped modes for both faithful and
        # support-log flow using a rank-one weighted Wick identity.
        e=cyl.e
        src=cyl.source(0,'orb1')[:,:,0]/np.sqrt(ny)
        weight=np.sqrt(e*(1-e))*abs(src)**2
        w=weight.sum()
        tail_weight=weight[np.minimum(e,1-e)<float(row['cutoff'])].sum()
        a=min(w,2*tail_weight)
        phase_guard=2*np.sqrt(8*a*(2*w-a))
        best=2.
        for item in series:
            best=min(best,item['chi'])
            tails.append(dict(**ident,**item,monotone_chi=best))
        with np.load(dat/'dynamics_maps'/row['file']) as a:
            x,s,q=a['x'],a['s'],a['Q']
            gfull=a['F']-q*q
        for it,t in enumerate(s):
            if t<=0:continue
            for eps in (.0001,.0005,.001,.005):
                result=(0,0,0,0.,0.)
                for y in x[(abs(x)>0)&(abs(x)<=ny//4)]:
                    delta=abs(gfull[it,y%ny])
                    # Deduct the analytic unresolved-phase bound before testing the strict inequality.
                    guard=phase_guard+1e-8
                    for item in series:
                        g=item['g']; chi=item['chi']
                        d=abs(y)-g+1
                        if d>result[0] and delta-guard>8*eps+chi:
                            result=(d,int(y),g,delta,chi)
                d,y,rad,delta,chi=result
                certs.append(dict(**ident,s=t,epsilon=eps,a=1,depth_at_least=d,y=y,g=rad,
                    observed_abs_G=delta,static_correction=chi,guard=guard,
                    phase_guard=phase_guard,target='exact modular flow incl. cutoff-phase guard'))
        print('purification',ident['model'],noise,ny,flush=True)
    # Same cylinders as the marginal-flow benchmark, for direct optimized 4E+chi.
    for name,(m,params) in MODELS.items():
        for noise in ([0.,.01,.05,.15,.3,.6,1.] if name=='m1' else [0.]):
            c=Cylinder(projector_k(24,32,m,**params),6,noise)
            ident=dict(model=name,noise=noise,W=6,Lx=24,Ly=32,probe='orb1',cutoff=1e-11)
            best=2.
            for item in cylinder_envelopes(c,0,range(1,17)):
                best=min(best,item['chi'])
                tails.append(dict(**ident,**item,monotone_chi=best))
    write_csv(dat/'dynamics_purification.csv',tails)
    write_csv(dat/'dynamics_depth.csv',certs)
    files=['src/chiral_modular/models.py','src/chiral_modular/dynamics.py',
           'src/chiral_modular/purification.py','scripts/run_purification.py']
    meta=dict(source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
              versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__),
              input_manifest_sha256=hashlib.sha256((dat/'dynamics_manifest.csv').read_bytes()).hexdigest(),
              statistical_seed='deterministic',distance='graph ball strictly <g; full 2D nearest-neighbor cylinder',
              contour='fixed orbital-1 source, targets on layer zero',
              numerical_allowance=dict(overlap_squared=1e-12,tail_norm=1e-12,signal=1e-8),
              operator_norm_tolerances=[.0001,.0005,.001,.005])
    (dat/'dynamics_purification_run.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    run()
