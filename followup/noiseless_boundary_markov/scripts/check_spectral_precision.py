"""Independent high-precision Fourier compression; calculate particle and hole spectra separately."""
import csv
import sys
from pathlib import Path

import mpmath as mp

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'src'))
from strip_spectrum import strip_svd


def solve(m,ax,theta,w,nx,dps=85):
    with mp.workdps(dps):
        ky=theta(mp.mp)
        b=mp.sin(ky)
        m=mp.mpf(str(m)); ax=mp.mpf(str(ax))
        coeff=[mp.matrix(2) for i in range(w)]
        for j in range(nx):
            k=2*mp.pi*j/nx
            z=m+mp.cos(ky)+mp.cos(k); x=ax*mp.sin(k)
            e=mp.sqrt(z*z+x*x+b*b)
            proj=mp.matrix([[(1-z/e)/2,(-x+1j*b)/(2*e)],[(-x-1j*b)/(2*e),(1+z/e)/2]])/nx
            phase=mp.expj(k); power=1
            for r in range(w):
                coeff[r]+=power*proj; power*=phase
        c=mp.matrix(2*w)
        for i in range(2*w):
            for j in range(2*w):
                diff=i//2-j//2
                c[i,j]=coeff[diff][i%2,j%2] if diff>=0 else mp.conj(coeff[-diff][j%2,i%2])
        results=[]
        for cov in (c,mp.eye(2*w)-c):
            e,u=mp.eighe(cov)
            vals=[mp.nstr(e[j],25) for j in range(2*w)]
            weights=[mp.nstr(abs(u[0,j])**2+abs(u[1,j])**2,17) for j in range(2*w)]
            results.append((vals,weights))
        return results


def main():
    rows=[]
    # Fixed-momentum high-precision checks for tiny gaps, independent of a global minimization.
    jobs=[(m,1,w,float(0),lambda ctx: ctx.zero,'fixed',q) for m,w in
          [(-1.5,4),(-1.5,8),(-1.5,12),(-1.2,8),(-1.02,6),(2.5,8)] for q in (96,160)]
    for m in (-1,-.5):
        for w in (2,3,4,6):
            for q in ('.03','.01','.003'):
                theta=lambda ctx,q=q,m=m: ctx.acos(-m)+ctx.mpf(q)
                jobs.append((m,1,w,float(theta(mp.mp)),theta,q,96))
    for m in (-1,-1.5):
        for q in ('.01','.003'):
            def theta(ctx,m=m,q=q):
                ax=ctx.mpf('.7')
                cy=-ax**2*m-ctx.sqrt((1-ax**2)*(1+ax**2-ax**2*m*m))
                return ctx.acos(cy)+ctx.mpf(q)
            jobs.append((m,.7,2,float(theta(mp.mp)),theta,q,96))
    for m,ax,w,ky,theta,tag,nx in jobs:
        dps=85
        spec=solve(m,ax,theta,w,nx,dps)
        pr,_=strip_svd(m,ax,1,ky,w,nx)
        for band,(vals,weights) in enumerate(spec):
            for r in range(w):
                rows.append(dict(m=m,ax=ax,W=w,Nx=nx,k=ky,offset_or_tag=tag,dps=dps,band=['particle','hole'][band],
                                 rank=r,prob_mp=vals[r],core_weight_mp=weights[r],prob_double=pr[band,r]))
        print(m,ax,w,nx,tag,spec[0][0][0],flush=True)
    with (HERE/'data/spectral_precision.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)


if __name__=='__main__':main()
