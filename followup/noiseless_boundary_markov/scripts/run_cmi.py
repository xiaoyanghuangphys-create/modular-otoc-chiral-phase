"""Matched edge CMI grids. A finished row is a restartable checkpoint."""
import os
for key in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import argparse
import csv
import sys
import time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'src'))
from cmi_resolvent import symbol,strip_measure,local_measure,transform,difference,quadrature,singleton

KEY=[-1.5,-1.,-.5,2.5,3.]
R=[2,4,6,8,10,12,14,16,18,20,24,27,30,33,36,40]


def grids(stage):
    if stage=='main':
        for m in KEY:
            # At r<W the same local measure serves all W. Underlying parent identical.
            specs={w:R for w in [24,44,64,96]}
            for w in [4,8,12,20,32]:
                radii=sorted(set([2,4,6,8,12,16,20,24,30,40,50,64]))
                specs[w]=[r for r in radii if 2*sum(2*(r-x)+1 for x in range(min(w,r+1)))<=3550]
            yield m,1.,1,192,240,0.,specs
    elif stage=='size':
        for m in KEY:
            for lx,ly in [(96,240),(192,144),(256,336)]:
                yield m,1.,1,lx,ly,0.,{64:[8,12,16,20,24,30,40]}
    elif stage=='twist':
        for m in [-1.5,-1.,-.5]:
            for ly,twist in [(96,0.),(96,.5),(240,.5),(336,0.),(336,.5)]:
                yield m,1.,1,192,ly,twist,{4:[8,16,24,30,40],8:[8,16,24,30,40]}
    elif stage=='scan':
        for m in [-1.8,-1.2,-1.1,-1.02,-.98,-.9,2.2,2.8]:
            yield m,1.,1,192,240,0.,{8:[4,8,12,16,20,24],64:[4,8,12,16,20,24]}
        for m in [-1.5,-1.]:
            for ax in [.7,1.1]:
                yield m,ax,1,192,240,0.,{8:[4,8,12,16,20,24,30],64:[4,8,12,16,20,24,30]}
            yield m,1.,-1,192,240,0.,{8:[4,12,20],64:[4,12,20]}
    elif stage=='extended':
        for m in [-1.,-.5,-1.5]:
            yield m,1.,1,192,240,0.,{64:[44,48],96:[44,48]}
    elif stage=='sizefill':
        for m in KEY:
            specs={64:[2,4,6,10,14,18,27,33,36]}
            for w in [4,8,12,20,32]:
                specs[w]=[r for r in [2,4,6,8,12,16,20,24,30,40,50,64] if 2*sum(2*(r-x)+1 for x in range(min(w,r+1)))<=3550]
            yield m,1.,1,256,336,0.,specs
    elif stage=='margin':
        for m in [-.5,-1.,-1.5]:
            yield m,1.,1,256,336,0.,{64:[44,48] if m==-1.5 else [44]}
    elif stage=='frontier':
        for m in [-.5,-1.]:
            for lx,ly in [(192,240),(256,336)]:
                yield m,1.,1,lx,ly,0.,{80:[48,56,64],96:[48,56,64]}
    elif stage=='quick':
        yield -1.,1.,1,32,48,0.,{4:[2,4,8],12:[2,4,8]}
    else:
        raise ValueError(stage)


def points_for(tag):
    return {(int(row['W']),int(row['ell'])) for row in csv.DictReader(tag.open())} if tag.exists() else set()


def append(path,row):
    exists=path.exists()
    with path.open('a',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if not exists:w.writeheader()
        w.writerow(row)


def run(stage,out,raw):
    out.mkdir(exist_ok=True,parents=True)
    for m,ax,tau,lx,ly,twist,specs in grids(stage):
        tag=f'{stage}_m{m:+g}_a{ax:g}_r{tau}_x{lx}_y{ly}_t{twist:g}'
        file=out/(tag+'.csv')
        done=points_for(file)
        todo=sorted({(min(w,r+1),r,w) for w,rs in specs.items() for r in rs if (w,r) not in done},
                    key=lambda v:(v[1],v[0],v[2]))
        if not todo:continue
        print('grid',tag,len(todo),flush=True)
        pk=symbol(lx,ly,m,ax,tau,twist)
        kernel=np.fft.ifft2(pk,axes=(0,1)); fm={}; local_key=None
        for eff,r,w in todo:
            start=time.monotonic()
            if w not in fm:
                sm=strip_measure(pk,w)
                fm[w]={k:transform(sm,k) for k in [10,16]}
            if local_key!=(eff,r):
                loc,diag=local_measure(kernel,eff,r,twist)
                local_key=(eff,r)
                lm={k:transform(loc,k) for k in [10,16]}
                base,s_a=singleton(loc)
                base16=transform(base,16)
                if raw and w>r and r in [8,20,40] and stage=='main':
                    spec=out.parent/'cmi_local_measures';spec.mkdir(exist_ok=True)
                    np.savez_compressed(spec/f'{tag}_ell{r}.npz',occupations=loc[0],core_weights=loc[1])
            bins,td=difference(fm[w][16],lm[16],16)
            check=difference(fm[w][10],lm[10],10)[0].sum()
            eta=float(bins.sum()); err_quad=abs(eta-check)
            df=s_a-difference(fm[w][16],base16,16)[0].sum()
            dl=s_a-difference(lm[16],base16,16)[0].sum()
            t,weights,_,_,edges=quadrature(16)
            signed_panel=td*weights/t
            neg=float(np.minimum(signed_panel,0).sum())
            diagrow=dict(m=m,ax=ax,tau=tau,Lx=lx,Ly=ly,twist=twist,W=w,ell=r,sites_AB=len(loc[0])//2,
                         cmi=eta,particle=bins[0].sum(),hole=bins[1].sum(),conditional_R=df,conditional_AB=dl,
                         quad10=check,quad_discrepancy=err_quad,min_tD=float(td.min()),negative_mass=neg,
                         inc_check=float(dl-df-eta),**diag)
            for ip,name in enumerate(('p','h')):
                for i,b in enumerate(bins[ip]):
                    diagrow[f'{name}_bin{i:02d}']=float(b)
            diagrow['time_seconds']=time.monotonic()-start
            append(file,diagrow)
        print('done',tag,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage',choices=['quick','main','size','twist','scan','extended','frontier','sizefill','margin'],required=True)
    p.add_argument('--out',type=Path,default=HERE/'data'/'cmi_runs')
    p.add_argument('--save-marginals',action='store_true')
    args=p.parse_args();run(args.stage,args.out,args.save_marginals)
