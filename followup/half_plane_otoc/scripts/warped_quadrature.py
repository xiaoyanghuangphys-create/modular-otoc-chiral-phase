"""Independent nonuniform tangential quadrature clustered around singular fibers."""
import argparse
import time
from pathlib import Path
from run_hankel import ROOT, connected, kernels, measures, np, write


SETTINGS={"a":(14,128,32768,.341),"b":(20,160,65536,.477),"c":(20,192,131072,.251),"d":(16,160,262144,.389)}
CASES=((8,16),(32,16),(64,16),(128,16),(256,16),(64,32),(128,32),(256,32),
       (512,16),(512,32),(1024,8),(1024,16),(128,64),(256,64))


def warped_mesh(mass,n,twist):
    bounds=np.array([-np.pi,0.,np.pi]) if mass==-1. else np.array([-np.pi,-np.pi/3,np.pi/3,np.pi])
    counts=np.floor(np.diff(bounds)/(2*np.pi)*n).astype(int)
    counts[-1]+=n-counts.sum()
    ks=[];weights=[]
    for a,b,num in zip(bounds,bounds[1:],counts):
        t=(np.arange(num)+twist)/num
        u=t-np.sin(2*np.pi*t)/(2*np.pi)
        ks.append(a+(b-a)*u)
        weights.append((b-a)/(2*np.pi*num)*(2*np.sin(np.pi*t)**2))
    return np.concatenate(ks),np.concatenate(weights)


def run(mass,level,out):
    start=time.monotonic()
    length,nx,n,twist=SETTINGS[level]
    k,dk=warped_mesh(mass,n,twist)
    cases=[(s,int(sign*s*v)) for s,v in CASES if n>=6*s*v for sign in (-1,1)]
    sums=np.zeros((len(cases),4),complex)
    a=c=0.
    for offset in range(0,n,256):
        sl=slice(offset,min(offset+256,n))
        spec=measures(k[sl],mass,length,nx)
        x0,z0,_,_=kernels(spec,0)
        a+=np.dot(dk[sl],spec.mean_spin)
        c+=2*np.dot(dk[sl],np.sum(spec.weight*spec.eta,axis=1))
        times={s:kernels(spec,s)[:2] for s in set(s for s,_ in cases)}
        for i,(s,y) in enumerate(cases):
            phase=dk[sl]*np.exp(1j*y*k[sl])
            x,z=times[s]
            sums[i]+=np.array([x,z,x0,z0])@phase
    rows=[]
    for (s,y),(x,z,x0,z0) in zip(cases,sums):
        g,g2,g4=connected(x,z,a,c)
        g0=connected(x0,z0,a,c)[0]
        rows.append(dict(m=mass,level=level,L=length,Nx=nx,Ny=n,twist=twist,s=s,y=y,v=y/s,
                         G=g,G2=g2,G4=g4,G0=g0,delta=g-g0,X_re=x.real,X_im=x.imag,
                         Z_re=z.real,Z_im=z.imag,a=a,c=c))
    write(out/f"{mass:g}_{level}.csv",rows)
    print(mass,level,round(time.monotonic()-start,2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--level",nargs="+",choices=SETTINGS,default=list(SETTINGS))
    p.add_argument("--mass",nargs="+",type=float,default=[-1.,-.5])
    p.add_argument("--out",type=Path,default=ROOT/"data/warped")
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for setting in args.level:
        for mass in args.mass:run(mass,setting,args.out)
