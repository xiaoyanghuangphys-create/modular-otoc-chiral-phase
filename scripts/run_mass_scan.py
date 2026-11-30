"""Additional six masses on the same cylinder and small truncation grid."""
from pathlib import Path
import csv
import numpy as np
from chiral_modular.dynamics import Cylinder, fixed_source_map, truncations
from chiral_modular.models import projector_k, band_invariants

ROOT=Path(__file__).resolve().parents[1]


def table(filename,rows):
    with (ROOT/'data'/filename).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def main():
    records,fronts,trunc=[],[],[]
    dest=ROOT/'data/mass_maps'
    dest.mkdir(exist_ok=True)
    for m in (-1.5,-.5,.5,1.5,2.5,4):
        name=f'm{m:+g}'
        ly,w=256,10
        t=np.arange(-12,12.01,.25)
        x=np.rint(np.fft.fftfreq(ly)*ly).astype(int)
        c=Cylinder(projector_k(32,ly,m),w)
        f,q=fixed_source_map(c,0,'orb1',t,1e-11)
        g=f.real-q.real**2
        change=f.real-f.real[t==0]
        fn=name+'.npz'
        np.savez_compressed(dest/fn,s=t,x=x,F=f.real,Q=q.real,h_occ=c.e)
        chern,gap=band_invariants(32,ly,m)
        records.append(dict(model=name,m=m,file=fn,lx=32,ny=ly,W=w,depth=0,probe='orb1',
                            noise=0,cutoff=1e-11,parent_chern=chern,parent_gap=gap,Q=q.real,
                            imag_resid=abs(f.imag).max(),max_abs_F=abs(f).max()))
        for i,s in enumerate(t):
            for measure,arr in (('abs_G',g),('abs_change',change)):
                for sign in (-1,1):
                    xx=sign*x
                    # Report the same local pre-wrap window for every model.
                    sel=(xx>0)&(xx<=64)
                    for delta in (.005,.01,.02,.04):
                        hits=xx[sel & (abs(arr[i])>=delta)]
                        fronts.append(dict(model=name,s=s,quantity=measure,direction=sign,delta=delta,
                                           farthest=int(hits.max()) if hits.size else ''))
        c=Cylinder(projector_k(24,32,m),6)
        for a in truncations(c,[.25,1,4],[1e-11],[2,4,6,8],distances=(-6,6)):
            trunc.append(dict(model=name,lx=24,ny=32,W=6,noise=0,**a))
    table('mass_maps.csv',records)
    table('mass_fronts.csv',fronts)
    table('mass_truncations.csv',trunc)


if __name__=='__main__':main()
