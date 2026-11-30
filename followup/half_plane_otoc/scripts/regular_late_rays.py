"""Long-time regular-mass width checks on the directed outer rays."""
import argparse
from pathlib import Path

from run_width_rays import np, spectrum, kernels, moments, connected, kernel_allowance, write, ROOT

TIMES=(8,12,16,24,32,40,48,56,64,80,96,112,128,160,192,224,256,320,384,448,512,640,768,896,1024)
VELOCITIES=(-8,-6,-5,-4,-3,-2,2,3,4,5,6,8)
MESHES=((4096,88,.271),(8192,104,.423),(16384,128,.327))


def evaluate(w,ny,nx,tw,out):
    done=out/f"regular_late_w{w}_n{ny}.csv"
    if done.exists() and ",nan" not in done.read_text():return
    sig,wp,wh=spectrum(-1.5,w,nx,ny,tw);a,c=moments(sig,wp,wh)
    if not np.isfinite(a+c): raise ArithmeticError("Nonfinite local moment")
    rows=[]
    for s in TIMES:
        x,z,u,ex,ez,eu=kernels(sig,wp,wh,s,tw)
        g=connected(x,z,a,c)[0]
        err=kernel_allowance(x,z,ex,ez,a,c)
        for v in VELOCITIES:
            y=v*s
            win=y+np.arange(-int(np.sqrt(s)),int(np.sqrt(s))+1)
            if abs(win).max()>ny*.32:continue
            rms=lambda v:np.sqrt(np.mean(abs(v[win])**2))
            rows.append(dict(W=w,Nx=nx,Ny=ny,twist=tw,s=s,v=v,y=y,G=g[y],rms=rms(g),
                             rms_phase=rms(err),G_phase=err[y],a=a,c=c,xr=x[y].real,xi=x[y].imag,
                             zr=z[y].real,zi=z[y].imag,x_phase=ex,z_phase=ez))
    write(done,rows)
    print(done.name,flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parts",type=Path,required=True)
    args=ap.parse_args()
    args.parts.mkdir(exist_ok=True,parents=True)
    for ny,nx,tw in MESHES:
        for w in (16,24,32):
            evaluate(w,ny,nx,tw,args.parts)


if __name__=="__main__":main()
