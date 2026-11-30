"""Static noise controls and an independent operator-norm depth witness."""
import csv
import json
from pathlib import Path

import numpy as np
from chiral_modular.dynamics import Cylinder, entanglement_energy, fixed_source_map
from chiral_modular.models import projector_k, real_kernel
from chiral_modular.static import RegionEntropies, neighborhood_distances

ROOT = Path(__file__).resolve().parents[1]
P = json.loads((ROOT/'configs/disk.json').read_text())['noise_grid']


def write(name, rows):
    with (ROOT/'data'/name).open('w', newline='') as out:
        writer = csv.DictWriter(out,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run():
    Lx,Ly,W=16,24,6
    kernel=real_kernel(projector_k(Lx,Ly,-1))
    rows=[]
    for p in P:
        noisy=(1-p)*kernel
        noisy[0,0]+=p/2*np.eye(2)
        region=RegionEntropies(noisy,W,False)
        d=neighborhood_distances(region.coords,[(0,0)],Lx,Ly)
        for ell in range(1,9):
            vals=region.profile(d,0,ell)
            rows.append(dict(Lx=Lx,Ly=Ly,W=W,m=-1,p=p,depth=0,ell=ell,**vals))
    write('noise_entropies.csv',rows)

    # With 0<p<=1 the state is strictly faithful and no kernel extension enters.
    witnesses=[]
    for p in P[1:]:
        for Lx,Ly,W in ((16,64,6),(24,128,10)):
            cylinder=Cylinder(projector_k(Lx,Ly,-1),W,noise=p)
            h=entanglement_energy(cylinder.e,1e-14)
            v=cylinder.source(0,'orb1')[:,:,0]
            times=[0,.5,1,2,4,8,16,32]
            f,q=fixed_source_map(cylinder,0,'orb1',times,1e-14)
            for i,s in enumerate(times):
                # <probe_y|exp(+is h)|probe_0> with C(x,y;0) using +iky.
                overlap=np.fft.ifft(np.sum(abs(v)**2*np.exp(1j*s*h),axis=1))
                for direction in (-1,1):
                    for r in range(1,Ly//2):
                        x=direction*r
                        z=min(abs(overlap[x]),1.)
                        comm=4*z*np.sqrt(1-z*z)
                        witnesses.append(dict(Lx=Lx,Ly=Ly,W=W,m=-1,p=p,depth=0,probe='orb1',
                            s=s,x=x,z=z,commutator_lower=comm,
                            G=(f[i,x]-q*q).real,absolute_epsilon=0.01,
                            nearest_neighbor_depth_at_least=r if comm>4*.01 else 0))
    write('noise_depth.csv',witnesses)


if __name__=='__main__':
    run()
