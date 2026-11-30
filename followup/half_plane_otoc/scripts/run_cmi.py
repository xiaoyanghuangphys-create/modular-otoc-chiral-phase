"""Half-line CMI lower/upper finite sections; outputs are signed numerical estimates."""
import os
for k in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k] = "1"
import argparse
import csv
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/"src"))
from cmi_halfline import symbol, local_measure, halfline_bounds, profile, PREVIOUS

MESHES = {"base":(128,192,.5,(12,24,48)), "fine":(192,240,0.,(12,24,48,64)),
          "refined":(224,336,.5,(48,64))}
RADII = (2,4,8,12,16,20,24,32,40)


def local_spectrum(kernel, m, nx, ny, twist, radius):
    archived = PREVIOUS/"data/cmi_local_measures"/f"main_m{m:+g}_a1_r1_x192_y240_t0_ell{radius}.npz"
    if (nx,ny,twist)==(192,240,0.) and archived.is_file():
        with np.load(archived) as ref:
            return (ref["occupations"],ref["core_weights"]), "stored identical ball"
    return local_measure(kernel,radius+1,radius,twist)[0], "recomputed"


def run(m, label, out, widths=None, radii=RADII):
    nx,ny,twist,defaults = MESHES[label]
    widths = widths or defaults
    pk = symbol(nx,ny,m,twist=twist)
    kernel = np.fft.ifft2(pk,axes=(0,1))
    cache = {}
    for w in widths:
        dest = out/f"cmi_{label}_m{m:g}_W{w}.csv"
        if dest.exists():
            continue
        started=time.monotonic()
        brackets=halfline_bounds(pk,w)
        spectral_time=time.monotonic()-started
        rows=[]
        for ell in radii:
            if ell not in cache:
                cache[ell]=local_spectrum(kernel,m,nx,ny,twist,ell)
            spec,source=cache[ell]
            low, high=profile(brackets,spec,16)
            low10, high10=profile(brackets,spec,10)
            rows.append(dict(mesh=label,m=m,W=w,Nx=nx,Ny=ny,twist=twist,ell=ell,sites=(ell+1)**2,
                             lower=low,upper=high,width_spread=high-low,lower_order10=low10,upper_order10=high10,
                             min_node_loewner_gap=brackets[16][2],local_measure=source,
                             spectral_wall_seconds=round(spectral_time,3)))
        out.mkdir(parents=True,exist_ok=True)
        with dest.open("w",newline="") as stream:
            writer=csv.DictWriter(stream,list(rows[0]));writer.writeheader();writer.writerows(rows)
        print(m,label,w,round(time.monotonic()-started,2), rows[5 if len(rows)>5 else -1]["width_spread"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass",nargs="+",type=float,default=[-1.5,-1.,-.5])
    parser.add_argument("--mesh",nargs="+",choices=MESHES,default=list(MESHES))
    parser.add_argument("--width",nargs="+",type=int)
    parser.add_argument("--radii",nargs="+",type=int,default=RADII)
    parser.add_argument("--out",type=Path,default=HERE/"data/cmi")
    args=parser.parse_args()
    for mass in args.mass:
        for mesh in args.mesh:
            run(mass,mesh,args.out,args.width,args.radii)
