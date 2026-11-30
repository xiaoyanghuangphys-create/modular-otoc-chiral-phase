"""Numerically cross-check long tail CMI via particle-hole symmetry and entropy sums."""
import os
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import sys
import csv
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from chiral_modular.models import projector_k,real_kernel,take_cov
from chiral_modular.edge_resolvent import integrated_cmi,spectral_measure,strip_measure
from chiral_modular.static import RegionEntropies,neighborhood_distances


def main():
    with (ROOT/"data"/"static_tail_checks.csv").open("w") as f:
        wr=csv.writer(f)
        wr.writerow(["Lx","Ly","W","ell","particle_contribution","hole_contribution","cmi","ph_mismatch","ordinary_entropy_sum","abs_difference"])
        for lx,ly,w,radii in [(32,48,10,(2,8,16,20)),(64,96,10,(30,40)),(96,144,44,(20,40))]:
            pk=projector_k(lx,ly,-1)
            kernel=real_kernel(pk)
            full=strip_measure(pk,w)
            sites=np.array([(x,y) for x in range(w) for y in range(ly)])
            d=neighborhood_distances(sites,[(0,0)],lx,ly)
            direct=RegionEntropies(kernel,w,False) if w==10 else None
            for ell in radii:
                local=spectral_measure(take_cov(kernel,sites[d<=ell]),[0,1])
                e1,e2=integrated_cmi(full,local,16,return_parts=True)
                val=e1+e2
                direct_cmi=direct.profile(d,0,ell)["cmi"] if direct else np.nan
                wr.writerow([lx,ly,w,ell,e1,e2,val,abs(e1-e2),direct_cmi,abs(direct_cmi-val)])
                f.flush()


if __name__=="__main__":main()
