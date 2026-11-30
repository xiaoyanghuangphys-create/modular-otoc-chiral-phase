"""Plot-ready signed tD curves and moments of their core spectral measures."""
import os
for key in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import csv
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE/'src'))
from cmi_resolvent import symbol,strip_measure,local_measure

def collect_width(width,masses,radii):
    rows=[];weights=[]
    for m in masses:
        pk=symbol(192,240,m);full=strip_measure(pk,width)
        for r in radii:
            path=HERE/'data/cmi_local_measures'/f'main_m{m:+g}_a1_r1_x192_y240_t0_ell{r}.npz'
            if width>=r+1 and path.exists():
                with np.load(path) as a:local=a['occupations'],a['core_weights']
            else:
                local,_=local_measure(np.fft.ifft2(pk,axes=(0,1)),width,r)
            logt=np.arange(-36.,.01,.125);t=np.exp(logt)
            parts=[]
            for sgn in ['particle','hole']:
                ft=[]
                for name,(ev,mw) in [('R',full),('AB',local)]:
                    v=ev if sgn=='particle' else 1-ev
                    traces=mw[:,0].real+mw[:,3].real
                    for cut in [1e-12,1e-10,1e-8,1e-6,1e-4,.01,.1]:
                        weights.append(dict(m=m,Lx=192,Ly=240,W=width,ell=r,region=name,sign=sgn,
                                            occupation_below=cut,core_trace_weight=traces[v<=cut].sum()))
                    mat=np.concatenate([((b[:,None]/(b[:,None]+v))@mw).reshape(-1,2,2) for b in np.array_split(t,12)])
                    ft.append(np.linalg.slogdet(mat)[1])
                parts.append(t*(ft[0]-ft[1]))
            rows.extend(dict(m=m,Lx=192,Ly=240,W=width,ell=r,log_t=l,tD_particle=x,tD_hole=y)
                        for l,x,y in zip(logt,*parts))
    return rows,weights

def run(width_comparison=False):
    if width_comparison:
        rows=[];weights=[]
        for width in (4,16):
            r,w=collect_width(width,[-1.5,-1.,-.5],[8,16,40])
            rows.extend(r);weights.extend(w)
        tag='_narrow'
    else:
        rows,weights=collect_width(64,[-1.5,-1.,-.5,2.5,3.],[4,8,12,16,20,30,40])
        tag=''
    for name,r in [('cmi_integrands'+tag,rows),('cmi_weight_comparison'+tag,weights)]:
        with (HERE/'data'/f'{name}.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(r[0]));writer.writeheader();writer.writerows(r)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--width-comparison',action='store_true')
    run(p.parse_args().width_comparison)
