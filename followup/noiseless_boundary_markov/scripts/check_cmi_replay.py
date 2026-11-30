"""Replay prior matched benchmarks and check new cases by real-axis interlacing."""
import os
for key in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]='1'
import argparse,csv,time,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'src'))
from cmi_resolvent import local_measure,symbol,strip_measure,transform,difference
from chiral_modular.models import take_cov
from chiral_modular.edge_resolvent import spectral_measure,integrated_cmi
sys.path.insert(0,str(HERE.parents[1]/'scripts'))
from check_static_interlacing import rank_two_increment

def old(path,ordering='radial',radii=(20,30,40)):
    p=symbol(96,144,-1.);k=np.fft.ifft2(p,axes=(0,1));full=strip_measure(p,44)
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['radius','cmi','elapsed_seconds'])
        for r in radii:
            start=time.monotonic();sites=[(x,y) for x in range(r+1) for y in range(x-r,r-x+1)]
            if ordering=='radial':
                sites.sort(key=lambda site:(abs(site[0])+abs(site[1]),site))
            else:
                i=sites.index((0,0))
                sites[0],sites[i]=sites[i],sites[0]
            local=spectral_measure(take_cov(k,sites),[0,1])
            w.writerow([r,integrated_cmi(full,local,16),time.monotonic()-start]);f.flush()

def interlace(path):
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['m','Lx','Ly','W','ell','resolvent','interlacing',
            'interlacing_minus_resolvent','truncation_bound','full_increment','local_increment'])
        for m,lx,ly,width,radii in [(-1.5,192,240,4,[8,16,20]),(-1.,192,240,4,[16,30,40]),
                                     (-.5,192,240,4,[16,30,40]),(2.5,192,240,4,[16,30]),
                                     (-1.,96,144,44,[40])]:
            p=symbol(lx,ly,m);k=np.fft.ifft2(p,axes=(0,1));full=strip_measure(p,width)
            df,ef=rank_two_increment(full)
            for r in radii:
                local,_=local_measure(k,width,r);dl,el=rank_two_increment(local)
                v=difference(transform(full,16),transform(local,16),16)[0].sum()
                w.writerow([m,lx,ly,width,r,v,dl-df,dl-df-v,ef+el,df,dl]);f.flush()
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['old','interlace'])
    p.add_argument('--out',type=Path)
    p.add_argument('--ordering',choices=['radial','swap'],default='radial')
    a=p.parse_args()
    if a.mode=='old':old(a.out or HERE/'data/cmi_old_replay.csv',a.ordering)
    else:interlace(a.out or HERE/'data/cmi_interlacing.csv')
