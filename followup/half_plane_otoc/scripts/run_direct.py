"""Reproduce the independent semi-infinite boost-ladder solution on three meshes."""
import argparse
import csv
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from halfline_boost import ladder, halfline_rays, projected_jacobi

SETTINGS=[(4096,128,12,.239),(16384,192,16,.397),(32768,256,20,.171)]
MASSES=[-1.5,-1.,-.5]
TIMES=[0,1,4,8,16,32,64,128,256,512]
VELOCITIES=sorted(set([0]+[i*v for i in [-1,1] for v in [.5,1,2,2.5,3,4,5,6,8,12,16,24,32,48,64]]))


def save(name,rows):
    path=ROOT/'data'/name
    with path.open('w',newline='') as out:
        w=csv.DictWriter(out,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def calibrate():
    rows=[]
    for m in MASSES:
        for k in [.012,.12,.7,1.08,1.5,2.7,-1.08]:
            x,p,h=ladder([k],m,20,256)
            val,weight,particle,hole,res=projected_jacobi(k,m,80,384,12)
            for j in range(len(val)):
                i=np.argmin(abs(x[0]-val[j]))
                r=p[0,i]**2+h[0,i]**2
                if r<1e-12:continue
                e1=2*np.log(h[0,i]/p[0,i]) if min(p[0,i],h[0,i])>0 else np.nan
                e2=np.log(hole[j]/particle[j])
                rows.append(dict(m=m,k=k,J=i-20,boost=x[0,i],boost_jacobi=val[j],boost_residual=res[j],jacobi_resolved=bool(res[j]<1e-8 and abs(val[j]-x[0,i])<1e-8),
                                 weight=r,weight_jacobi=weight[j],energy=e1,energy_jacobi=e2,
                                 overlap_small=min(h[0,i],p[0,i]),particle=p[0,i]**2/r,
                                 jacobi_particle=particle[j],jacobi_hole=hole[j],depth=80,Nx=384))
    save('direct_jacobi.csv',rows)


def velocities():
    rows=[]
    n=2048
    # Stay on one spinor gauge (ky positive); reflection gives the other.
    k=(np.arange(n)+.33)*np.pi/n
    for m in MASSES:
        collect=[]
        for start in range(0,n,128):
            collect.append(ladder(k[start:start+128],m,12,256))
        x,p,h=[np.concatenate(a) for a in zip(*collect)]
        with np.errstate(divide='ignore',invalid='ignore'):
            e=2*(np.log(h)-np.log(p))
        vel=-(e[2:]-e[:-2])/(2*(k[1]-k[0]))
        for j in range(-8,9):
            i=j+12
            for floor in [1e-8,1e-11]:
                keep=np.minimum(p[:,i],h[:,i])>floor
                good=keep[2:] & keep[1:-1] & keep[:-2]
                if not good.any():continue
                inds=np.where(good)[0]
                loc=inds[np.argmax(abs(vel[inds,i]))]
                t=loc+1
                rows.append(dict(m=m,J=j,overlap_floor=floor,k=k[t],velocity=vel[loc,i],
                                 sampled_fraction=good.mean(),weight=p[t,i]**2+h[t,i]**2,
                                 X_weight=2*p[t,i]**.5*h[t,i]**1.5,Z_weight=2*p[t,i]**1.5*h[t,i]**.5,
                                 energy=e[t,i],spacing=(x[t,i+1]-x[t,i]),step=k[1]-k[0]))
    save('direct_velocities.csv',rows)


def compare():
    rows=[]
    for m in MASSES:
        levels=[]
        for lvl in range(3):
            with (ROOT/'data'/f'direct_rays_m{m:g}_L{lvl}.csv').open() as f:
                levels.append({(int(r['s']),int(r['y'])):r for r in csv.DictReader(f)})
        for key,hi in levels[-1].items():
            if key not in levels[1]: continue
            mid=levels[1][key]
            lo=levels[0].get(key)
            def z(row,n):return complex(float(row[n+'_re']),float(row[n+'_im']))
            dx=4*abs(z(hi,'X')-z(mid,'X'))+float(hi['dx'])
            dz=4*abs(z(hi,'Z')-z(mid,'Z'))+float(hi['dz'])
            du=4*abs(z(hi,'U')-z(mid,'U'))+float(hi['du'])
            from halfline_boost import contour_budget
            density_error=2*(float(hi['mean_missing_weight'])+2*float(hi['overlap_error'])*np.sqrt(2*int(hi['J'])+1))
            da=density_error+4*abs(float(hi['a'])-float(mid['a']))
            dc=density_error+4*abs(float(hi['c'])-float(mid['c']))
            bound=contour_budget(z(hi,'X'),z(hi,'Z'),float(hi['a']),float(hi['c']),dx,dz,da,dc)
            g=float(hi['G'])
            rows.append(dict(m=m,s=key[0],y=key[1],v=hi['v'],G=g,G0=hi['G0'],delta=hi['delta'],
                             G_allowance=bound,resolved=abs(g)>3*bound,
                             mid_minus_fine=float(mid['G'])-g,coarse_minus_mid=float(lo['G'])-float(mid['G']) if lo else '',
                             X_abs=abs(z(hi,'X')),Z_abs=abs(z(hi,'Z')),U_abs=abs(z(hi,'U')),
                             X_allowance=dx,Z_allowance=dz,U_allowance=du))
    save('direct_comparison.csv',rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--masses',nargs='+',type=float,default=MASSES)
    ap.add_argument('--levels',nargs='+',type=int,default=[0,1,2])
    ap.add_argument('--diagnostics-only',action='store_true')
    ap.add_argument('--combine-only',action='store_true')
    args=ap.parse_args()
    if args.combine_only:
        compare()
        return
    if args.diagnostics_only:
        calibrate();velocities()
        return
    for lev in args.levels:
        ny,nx,r,tw=SETTINGS[lev]
        for m in args.masses:
            start=time.perf_counter()
            rows=halfline_rays(m,ny,nx,r,tw,TIMES,VELOCITIES)
            save(f'direct_rays_m{m:g}_L{lev}.csv',rows)
            print(m,lev,len(rows),f'{time.perf_counter()-start:.1f}s',flush=True)
    if args.levels==[0,1,2] and args.masses==MASSES:
        calibrate();velocities();compare()


if __name__=='__main__':
    main()
