"""60-decimal cylinder benchmark with direct per-mode inversion of the reference contour."""
import csv
from pathlib import Path

import mpmath as mp
import numpy as np

from chiral_modular.models import projector_k
from chiral_modular.dynamics import Cylinder, fixed_source_map

ROOT = Path(__file__).resolve().parents[1]


def spectral_rows(lx, ly, w, mass):
    rows=[]
    for jy in range(ly):
        ky=2*mp.pi*jy/ly
        coefficients=[]
        for jx in range(lx):
            kx=2*mp.pi*jx/lx
            a,b,c=mp.sin(kx),mp.sin(ky),mass+mp.cos(kx)+mp.cos(ky)
            n=mp.sqrt(a*a+b*b+c*c)
            coefficients.append(mp.matrix([[(1-c/n)/2,(-a+1j*b)/(2*n)],
                                           [(-a-1j*b)/(2*n),(1+c/n)/2]]))
        kernel={d:sum((mp.expj(2*mp.pi*j*d/lx)*p for j,p in enumerate(coefficients)),
                      mp.zeros(2))/lx for d in range(1-w,w)}
        cov=mp.matrix(2*w)
        for i in range(2*w):
            for j in range(2*w):
                cov[i,j]=kernel[i//2-j//2][i%2,j%2]
        e,v=mp.eighe(cov)
        for j in range(2*w):
            n=e[j]
            # Exactly deterministic ky=0 modes on this parent have freely chosen phases.
            if min(n,1-n)<mp.mpf('1e-48'):
                n=mp.mpf(int(n>mp.mpf('.5')))
            h=mp.log((1-n)/n) if 0<n<1 else mp.mpf(0)
            weights=[abs(v[2*d,j])**2/ly for d in (0,2)]
            rows.append((n,h,ky,weights))
    return rows


def reference(rows,depth,s,x,q):
    update=mp.eye(q)
    for n,h,ky,weights in rows:
        l=(1-n)**(mp.mpf(1)/q)
        m=n**(mp.mpf(1)/q)
        matrix=mp.eye(q)*l
        signs=[-1]*(q-1)+[1]
        for j,sign in enumerate(signs):
            matrix[j,(j+1)%q]=sign*m
        inverse=matrix**-1
        phases=[mp.expj(s*h) if j%2==0 else mp.expj(-ky*x) for j in range(q)]
        if q==2:
            phases=[mp.mpf(1)]*2
        weight=weights[0 if depth==0 else 1]
        for i in range(q):
            for j in range(q):
                update[i,j]+=-2*signs[j]*m*inverse[(i+1)%q,j]*weight*mp.conj(phases[i])*phases[j]
    return mp.det(update)


def main():
    mp.mp.dps=60
    lx,ly,w,m=16,24,6,-1
    rows=spectral_rows(lx,ly,w,m)
    positive=min(min(n,1-n) for n,*_ in rows if 0<n<1)
    cyl=Cylinder(projector_k(lx,ly,m),w)
    records=[]
    for depth in (0,2):
        q=reference(rows,depth,0,0,2)
        for s,x in ((0,3),(2,-3),(12,-7),(32,5)):
            f=reference(rows,depth,s,x,4)
            for cut in (1e-8,1e-11,1e-14):
                ff,qq=fixed_source_map(cyl,depth,'orb1',[s],cut)
                g=float((ff[0,x]-qq*qq).real)
                ref=float((f-q*q).real)
                records.append(dict(lx=lx,ly=ly,W=w,m=m,probe='orb1',depth=depth,s=s,x=x,
                    reference_dps=mp.mp.dps,min_nontrivial_particle_hole_gap=mp.nstr(positive,22),
                    reference_G=mp.nstr((f-q*q).real,24),cutoff=cut,double_G=g,
                    absolute_error=abs(g-ref),reference_imag=float(abs(f.imag))))
    with (ROOT/'data/high_precision.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,list(records[0]))
        writer.writeheader(); writer.writerows(records)


if __name__=='__main__':
    main()
