"""Run from the repository root with PYTHONPATH=src."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
import sys

import numpy as np
import scipy
from chiral_modular.models import band_invariants, projector_k, real_kernel, take_cov
from chiral_modular.commutator import disk_regions, entropy, evaluate, orbitals, restriction

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT/'configs/disk.json').read_text())
sys.path.insert(0, str(ROOT/'tests'))
from test_commutator import check_ed


def table(name, rows):
    with (ROOT/'data'/name).open('w', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def run_disk(noise=False):
    rows, responses = [], []
    for name, (mass, reflect, ax, atomic) in CONFIG['models'].items():
        if noise and name != 'm-1':
            continue
        opts = dict(reflect=reflect, anisotropy=ax, atomic=atomic)
        sizes = [CONFIG['primary_L']] + ([] if noise or name not in ('m-1','m+3') else CONFIG['other_L'])
        for L in sizes:
            ker = real_kernel(projector_k(L,L,mass,**opts))
            chern,gap=band_invariants(L,L,mass,**opts)
            radii = CONFIG['radii'] if L == CONFIG['primary_L'] else [3,6,8]
            if noise:
                radii = [4, 8]
            if name not in ('m-1','m+1','m+3','reflected','aniso','atomic'):
                radii = [4,8,12]
            for r in radii:
                masks=[('circle',(.5,.5),.163,1.)]
                if (not noise and r in (4,8) and L==CONFIG['primary_L']
                        and name in ('m-1','m+3','aniso')):
                    masks += [('ellipse',(.5,.5),.163,1.12),('shift',(.11,-.18),.163,1.),
                              ('rotate',(.5,.5),.57,1.),('translate',(1.5,1.5),.163,1.)]
                for shape,offset,angle,aspect in masks:
                    sites, tag=disk_regions(L,r,offset,angle,aspect)
                    ab,bc=(orbitals(np.flatnonzero(tag!=i)) for i in (2,0))
                    c=take_cov(ker,sites)
                    for p in CONFIG['noise_grid'] if noise else [0.]:
                        cp = (1-p)*c + p/2*np.eye(len(c))
                        cuts = CONFIG['cutoffs'] if (not noise and r in (6,10) and
                              name in ('m-1','aniso','m+3') and L==48) else [1e-11]
                        for cutoff in cuts:
                            do_fd = (r==4 and shape=='circle' and L==48 and cutoff==1e-11)
                            steps = CONFIG['derivative_steps'] if do_fd else []
                            j,deriv,diag=evaluate(cp,ab,bc,cutoff,steps)
                            reverse = evaluate(cp,bc,ab,cutoff)[0] if do_fd else ''
                            row=dict(model=name,m=mass,reflect=reflect,ax=ax,atomic=atomic,parent_chern=chern,
                                     parent_gap=gap,p=p,L=L,radius=r,mask=shape,offset_x=offset[0],
                                     offset_y=offset[1],angle=angle,aspect=aspect,n_sites=len(sites),
                                     order='clockwise',cutoff=cutoff,J=j,J_swapped=reverse,**diag)
                            rows.append(row)
                            responses.extend(dict(model=name,p=p,radius=r,dt=dt,J=j,dS_ds=d,error=abs(d-j)) for dt,d in deriv.items())
    prefix = 'disk_noise' if noise else 'disk'
    table(prefix+'.csv',rows)
    table(prefix+'_response.csv',responses)


def buffered():
    out = []
    Lx, Ly, W = 16, 24, 6
    sites = [(x,y) for x in range(W) for y in range(Ly)]
    for name in ('m-1','m+1','m+3','atomic','aniso','reflected'):
        m,rf,ax,at=CONFIG['models'][name]
        c = take_cov(real_kernel(projector_k(Lx,Ly,m,reflect=rf,anisotropy=ax,atomic=at)),sites)
        sR = entropy(c)
        for core in ('single','bent'):
            seeds=[(0,0)] if core=='single' else [(0,0),(1,0),(1,1)]
            dist=np.array([min(abs(x-u)+min(abs(y-v),Ly-abs(y-v)) for u,v in seeds) for x,y in sites])
            for ell in (1,2,3,4,5):
                ab, bc, b = [orbitals(np.flatnonzero(mask)) for mask in (dist<=ell,dist>0,(dist>0)&(dist<=ell))]
                eta=entropy(restriction(c,ab))+entropy(restriction(c,bc))-entropy(restriction(c,b))-sR
                dstar=4**min(len(seeds),int((dist>ell).sum()))
                raw=evaluate(c,ab,bc)[0]
                # Finite-grid numerical checks add an entropy error allowance to signed estimates.
                eta_hi=max(0.,eta)+5e-9
                bound=2*np.log(2*dstar**2+1)*np.sqrt(eta_hi)*(2+np.sqrt(2*np.log(4*dstar/eta_hi)))
                out.append(dict(model=name,Lx=Lx,Ly=Ly,W=W,core=core,ell=ell,J=raw,
                                cmi=eta,cmi_allowance=5e-9,dstar=dstar,T2_bound=bound))
    table('separated_J.csv',out)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--noise', action='store_true')
    args=parser.parse_args()
    if not args.noise:
        ed=check_ed()
        assert ed['trace_error']<1e-11 and ed['swap_residual']<1e-11
        (ROOT/'data/disk_ED.json').write_text(json.dumps(ed,indent=2)+'\n')
        buffered()
    run_disk(args.noise)
    files=['configs/disk.json','src/chiral_modular/models.py','src/chiral_modular/commutator.py',
           'scripts/run_commutator.py','tests/test_commutator.py']
    manifest=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                  source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in files},
                  basis='site-major, two orbitals',seed=21397,log='natural',evolution='rho^is')
    (ROOT/'data/disk_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
