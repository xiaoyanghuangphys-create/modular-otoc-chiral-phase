"""Long-time one-cut rays with streamed tangential momenta and sublinear ray tubes."""
import argparse
import time
from pathlib import Path
from run_hankel import ROOT, at_positions, connected, kernels, measures, np, write

LEVELS = {
    "lateA": (14,128,65536,.327),
    "lateB": (18,160,131072,.469),
    "regularA": (32,256,32768,.364),
    "regularB": (40,384,65536,.481),
}
TIMES = (0,32,48,64,96,128,192,256,384,512,768,1024)
SPEED = (.5,1,2,3,4,5,6,8,16,32,64)


def run(mass,level,out):
    start=time.monotonic()
    length,nx,n,twist=LEVELS[level]
    # Retain only per-time, per-k scalar symbols. All eigenvectors are disposable.
    times=TIMES+(1536,2048,3072,4096) if level.startswith("regular") else TIMES
    symbols=np.empty((len(times),2,n),dtype=complex)
    a,c=0.,0.
    for offset in range(0,n,256):
        sl=slice(offset,min(n,offset+256))
        k=2*np.pi*(np.arange(n)[sl]+twist)/n
        spec=measures(k,mass,length,nx)
        for j,s in enumerate(times):
            symbols[j,0,sl],symbols[j,1,sl],aa,cc=kernels(spec,s)
        a+=aa*len(k)/n
        c+=cc*len(k)/n
    rows=[]
    for j,s in enumerate(times[1:],1):
        radius=int(np.sqrt(s))
        vel=np.array([sign*v for sign in (-1,1) for v in SPEED if v*s+radius<=n//4])
        ys=np.floor(vel*s).astype(int)
        grid=ys[:,None]+np.arange(-radius,radius+1)
        X,Z=[at_positions(field,twist,grid) for field in symbols[j]]
        X0,Z0=[at_positions(field,twist,grid) for field in symbols[0]]
        g,g2,g4=connected(X,Z,a,c)
        static=connected(X0,Z0,a,c)[0]
        for iv,v in enumerate(vel):
            ix=(iv,radius)
            rows.append(dict(m=mass,level=level,L=length,Nx=nx,Ny=n,twist=twist,s=s,v=v,y=ys[iv],
                G=g[ix],G2=g2[ix],G4=g4[ix],G0=static[ix],delta=g[ix]-static[ix],
                X_re=X[ix].real,X_im=X[ix].imag,Z_re=Z[ix].real,Z_im=Z[ix].imag,
                G_tube_rms=np.sqrt(np.mean(g[iv]**2)),tube_radius=radius,a=a,c=c))
    write(out/f"{mass:g}_{level}.csv",rows)
    print(f"m={mass:g} {level} seconds={time.monotonic()-start:.2f}",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level",nargs="+",choices=LEVELS,default=list(LEVELS))
    parser.add_argument("--mass",nargs="+",type=float,default=[-1.5,-1,-.5])
    parser.add_argument("--out",type=Path,default=ROOT/"data/late")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for level in args.level:
        for mass in args.mass:
            if not level.startswith("regular") or mass==-1.5:
                run(mass,level,args.out)
