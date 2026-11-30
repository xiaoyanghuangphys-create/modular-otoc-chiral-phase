"""Multiprecision smooth-fiber refinement and all-saddle check at m=-1.5."""
from pathlib import Path
import argparse
import csv
import sys
import time

import numpy as np
from scipy.fft import ifft
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from halfline_boost import connected,contour_budget
from regular_boost import panel_data,sampled
from run_direct import save

# nx, Chebyshev nodes per panel, panels per half-circle, ladder radius, dps, ny, twist
LEVELS=[(128,18,4,8,42,32768,.231),(256,26,4,10,62,65536,.419)]
SPEEDS=[-6,-5,-4,-3,3,4,5,6]
TIMES=[64,128,256,512,768,1024]


def cache_path(level):
    return ROOT/'data'/f'direct_regular_panels_L{level}.npz'


def build(level):
    nx,degree,nper,rad,dps,ny,tw=LEVELS[level]
    start=time.perf_counter()
    coeff=panel_data(nx,degree,nper,rad,dps,lambda n:print('L',level,'panel',n,flush=True))
    np.savez_compressed(cache_path(level),coeff=coeff,nx=nx,degree=degree,nper=nper,radius=rad,dps=dps,
                        seconds=time.perf_counter()-start)


def saddles(coeff,v):
    count,nj=coeff.shape[0],coeff.shape[2]
    edge=np.linspace(-np.pi,np.pi,count+1)
    step=edge[1]-edge[0]
    result=[]
    for i,cf in enumerate(coeff):
        for j in range(nj):
            energy=cf[:,j,0]
            deriv=np.polynomial.chebyshev.chebder(energy)*2/step
            curv=np.polynomial.chebyshev.chebder(deriv)*2/step
            def f(q):return v+np.polynomial.chebyshev.chebval(q,deriv)
            grid=np.linspace(-1,1,51)
            vals=f(grid)
            for ix in np.where(vals[:-1]*vals[1:]<0)[0]:
                z=brentq(f,grid[ix],grid[ix+1],xtol=2e-14)
                k=.5*(step*z+edge[i]+edge[i+1])
                e,r,p,h=sampled(coeff,np.array([k]))
                w=float(r[0,j]);pc=float(p[0,j]);hc=float(h[0,j]);en=float(e[0,j])
                result.append((j-nj//2,k,en,np.polynomial.chebyshev.chebval(z,curv),
                               2*w*pc**.25*hc**.75,2*w*pc**.75*hc**.25,w))
    return result


def compute(level):
    *_,ny,tw=LEVELS[level]
    cf=np.load(cache_path(level))['coeff']
    k=2*np.pi*(np.arange(ny)+tw)/ny-np.pi
    e,r,p,h=sampled(cf,k)
    a=1-2*np.sum(r*p)/ny;c=2*np.sum(r*np.sqrt(p*h))/ny
    w1=2*r*p**.25*h**.75
    w3=2*r*p**.75*h**.25
    spatial={v:saddles(cf,v) for v in SPEEDS}
    records=[];stationary=[]
    for v,items in spatial.items():
        for j,k0,en,dd,x,z,u in items:
            stationary.append(dict(m=-1.5,v=v,J=j,k=k0,energy=en,curvature=dd,X_weight=x,Z_weight=z,core_weight=u))
    save(f'direct_regular_saddles_L{level}.csv',stationary)
    for s in TIMES:
        ph=np.exp(1j*s*e)
        xx,zz,uu=ifft(np.stack([np.sum(ph*w,axis=1) for w in (w1,w3,r)]),axis=1)
        for v in SPEEDS:
            roots=spatial[v]
            y0=v*s
            ys=y0+np.arange(-int(np.sqrt(s)),int(np.sqrt(s))+1)
            iph=np.exp(2j*np.pi*tw*ys/ny)*np.where(ys%2,-1,1)
            x,z,u=[w[ys%ny]*iph for w in (xx,zz,uu)]
            g,g2,g4=connected(x,z,a,c)
            at=len(ys)//2
            stab=np.zeros(3,complex)
            for j,k0,en,dd,xw,zw,uw in roots:
                phase=np.exp(1j*s*(v*k0+en)+.25j*np.pi*np.sign(dd))/np.sqrt(2*np.pi*s*abs(dd))
                stab+=phase*np.array([xw,zw,uw])
            xst,zst,ust=stab
            gst=connected(xst,zst,a,c)[0]
            fields=dict(m=-1.5,s=s,v=v,y=y0,a=a,c=c,G=g[at],G2=g2[at],G4=g4[at],
                        G_fixedRMS=np.sqrt(np.mean(g[at-3:at+4]**2)),G_sqrtRMS=np.sqrt(np.mean(g*g)),
                        G_stationary=gst,stationary_roots=len(roots),X_re=x[at].real,X_im=x[at].imag,
                        Z_re=z[at].real,Z_im=z[at].imag,U_re=u[at].real,U_im=u[at].imag,
                        X_stationary_abs=abs(xst),Z_stationary_abs=abs(zst),
                        X_tube_max=np.max(abs(x)),Z_tube_max=np.max(abs(z)),U_tube_max=np.max(abs(u)),
                        max_weight_sum_defect=np.max(abs(r.sum(axis=1)-1)),min_omitted_boost_idx=cf.shape[2]//2+1)
            records.append(fields)
    save(f'direct_regular_late_L{level}.csv',records)


def branch_diagnostic():
    k=np.linspace(.0001,np.pi-.0001,4097)
    panels=[np.load(cache_path(i))['coeff'] for i in (0,1)]
    fields=[sampled(cf,k) for cf in panels]
    en,weight,pc,hc=fields[1]
    radius=panels[1].shape[2]//2
    rows=[]
    for j in range(-radius,radius+1):
        ix=j+radius
        speed=-np.gradient(en[:,ix],k,edge_order=2)
        v0=None
        if abs(j)<=panels[0].shape[2]//2:
            v0=-np.gradient(fields[0][0][:,j+panels[0].shape[2]//2],k,edge_order=2)
        for direction in (-1,1):
            it=np.argmax(direction*speed)
            rows.append(dict(J=j,extremum='maximum' if direction>0 else 'minimum',k=k[it],speed=speed[it],
                             same_k_coarser=v0[it] if v0 is not None else '',core=weight[it,ix],
                             quarter=2*weight[it,ix]*pc[it,ix]**.25*hc[it,ix]**.75))
    save('direct_regular_branches.csv',rows)
    rows=[]
    for it in (4,512,1024,2048,3584):
        offset=en[it,radius]
        delta=en[it,radius+1]-offset
        for j in range(-radius,radius+1):
            rows.append(dict(k=k[it],J=j,energy=en[it,j+radius],central_spacing=delta,
                             residual_from_affine=en[it,j+radius]-(offset+j*delta)))
    save('direct_regular_affine.csv',rows)


def compare():
    branch_diagnostic()
    def read(i):
        with (ROOT/'data'/f'direct_regular_late_L{i}.csv').open() as f:return list(csv.DictReader(f))
    out=[]
    for l,h in zip(read(0),read(1)):
        assert l['s']==h['s'] and l['v']==h['v']
        def get(r,n):return complex(float(r[n+'_re']),float(r[n+'_im']))
        x,z,u=[get(h,k) for k in 'XZU']
        # Empirical per-ray residual in the independently recomputed Fourier coefficients.
        dx,dz,du=[4*abs(get(l,k)-get(h,k))+3e-14 for k in 'XZU']
        a,c=float(h['a']),float(h['c'])
        budget=contour_budget(x,z,a,c,dx,dz,2e-13,2e-13)
        tube_budget=4*abs(float(l['G_sqrtRMS'])-float(h['G_sqrtRMS']))+contour_budget(
            float(h['X_tube_max']),float(h['Z_tube_max']),a,c,dx,dz,2e-13,2e-13)
        out.append(dict(m=-1.5,s=h['s'],v=h['v'],y=h['y'],G=h['G'],allowance=budget,
                        G_coarse_minus_fine=float(l['G'])-float(h['G']),resolved=abs(float(h['G']))>3*budget,
                        X_allowance=dx,Z_allowance=dz,U_allowance=du,G_stationary=h['G_stationary'],
                        G_sqrtRMS=h['G_sqrtRMS'],RMS_allowance=tube_budget,RMS_resolved=float(h['G_sqrtRMS'])>3*tube_budget))
    save('direct_regular_late.csv',out)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--level',type=int,nargs='+',default=[0,1])
    parser.add_argument('--reuse',action='store_true',help='Read the archived transverse coefficient tables')
    parser.add_argument('--combine-only',action='store_true')
    args=parser.parse_args()
    if args.combine_only:
        compare()
    else:
        for level in args.level:
            if not args.reuse:build(level)
            compute(level)
        if args.level==[0,1]:compare()
