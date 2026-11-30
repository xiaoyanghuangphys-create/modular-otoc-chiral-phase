"""Generate complete-exterior information profiles and asymmetric-buffer bounds."""
import os
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import argparse
import csv
import itertools
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from chiral_modular.models import band_invariants, projector_k, real_kernel
from chiral_modular.static import RegionEntropies, neighborhood_distances

MODELS = {"m-1":(-1,{}), "m+1":(1,{}), "m+3":(3,{}), "reflected":(-1,{"reflect":True}),
          "aniso":(-1,{"anisotropy":.7}), "atomic":(3,{"atomic":True})}
SMALL=(16,24,6)
MID=(24,36,8)
LARGE=(32,48,10)
XL=(36,56,12)


def writerow(handle, row, writers, name):
    if name not in writers:
        writers[name] = csv.DictWriter(handle, fieldnames=list(row))
        writers[name].writeheader()
    writers[name].writerow(row)


def asym_bound(eta1, eta2, mi):
    return 96*(eta1+eta2)**.125 + 4*(2*mi)**.125 + 6*(eta1**.25 + eta2**.25)


def run(out, smoke, extra=False):
    out.mkdir(exist_ok=True, parents=True)
    import contextlib
    writers = {}
    with contextlib.ExitStack() as stack:
        profiles, asym = [stack.enter_context((out/f"static_{key}.csv").open("w")) for key in ("profiles","asymmetric")]
        models = {f"m{m:+g}":(m,{}) for m in (-1.5,-.5,.5,1.5,2.5,4.)} if extra else MODELS
        for label,(mass,params) in models.items():
            sizes = [SMALL,MID]
            if label in ("m-1","m+3","aniso"):
                sizes.append(LARGE)
            if label=="m-1":
                sizes.append(XL)
            if extra:
                sizes=[MID]
            if label=="atomic" or smoke:
                sizes = [SMALL]
            for Lx,Ly,W in sizes:
                print(label,Lx,Ly,W,flush=True)
                chern,gap=band_invariants(Lx,Ly,mass,**params)
                kernel=real_kernel(projector_k(Lx,Ly,mass,**params))
                base=dict(model=label,m=mass,reflect=params.get("reflect",False),
                          anisotropy=params.get("anisotropy",1.),atomic=params.get("atomic",False),
                          Lx=Lx,Ly=Ly,W=W,chern=chern,gap=gap)
                for parent in (True,False):
                    w = Lx if parent else W
                    region = RegionEntropies(kernel,w,pure_parent=parent)
                    probes = [("parent",0)] if parent else [("edge",0),("interior",(W-1)//2)]
                    if not parent and label in ("m-1","m+3","aniso"):
                        probes.append(("depth1",1))
                    for location,depth in probes:
                        for core in ([1,2] if label=="m-1" and (Lx,Ly,W) in (SMALL,MID) and location in ("parent","edge") else [1]):
                            d = neighborhood_distances(region.coords,[(depth,j) for j in range(core)],Lx,Ly,parent)
                            cutoff=min(11,Ly//2-2,(Lx//2-1 if parent else W+1))
                            if smoke:
                                cutoff=3
                            # Include distant buffers beyond fit region to expose the noise floor.
                            if (Lx,Ly,W)==MID and (location=="edge" or parent) and core==1:
                                cutoff = min(14,Ly//2-1,(Lx//2-1 if parent else Ly//2-1)) if not smoke else cutoff
                            # Conservative operational floor for differences of entropy sums;
                            # masks and raw signed output are retained below it.
                            floor = 128*2*w*Ly*np.finfo(float).eps*abs(np.log(np.finfo(float).eps))
                            for ell in range(cutoff+1):
                                row=region.profile(d,0,ell)
                                writerow(profiles,dict(**base,location=location,depth=depth,core=core,ell=ell,
                                         full_buffer=parent or ell<=min(depth,W-1-depth),
                                         floor=floor,**row),writers,"profiles")
                            if parent or not(location=="edge" and core==1 and (Lx,Ly,W) in (MID,LARGE)) or smoke:
                                continue
                            # Strict integer radii. h<g, so each row applies from g=h+1 on.
                            maxh=8 if (Lx,Ly,W)==LARGE else 9
                            cached={}
                            def info(rad,outer):
                                if (rad,outer) not in cached:
                                    cached[rad,outer]=region.profile(d,rad,outer-rad)
                                return cached[rad,outer]
                            for b,c,h in itertools.combinations(range(1,maxh+1),3):
                                q1,q2,bridge = info(c,h), info(0,b), info(b,c)
                                values=[q1["cmi"],q2["cmi"],bridge["mi"]]
                                inflated=[max(0.,v)+floor for v in values]
                                uncapped=asym_bound(*inflated)
                                writerow(asym,dict(**base,b=b,c=c,h=h,min_g=h+1,A_b=bridge["A"],A_c=q1["A"],
                                         eta1=values[0],eta2=values[1],bridge_mi=values[2],floor=floor,
                                         uncapped=uncapped,capped=min(2.,uncapped)),writers,"asymmetric")
                profiles.flush()
                asym.flush()


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=ROOT/"data")
    ap.add_argument("--smoke",action="store_true")
    ap.add_argument("--extra",action="store_true",help="Six additional masses on the middle grid")
    args=ap.parse_args()
    run(args.out, args.smoke,args.extra)
