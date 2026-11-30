"""Calibrate the velocity, the one-edge matrix element, and finite-width mixing gaps."""
import csv
from pathlib import Path
import numpy as np

from strip import edge_modes, real_occupied_factor

HERE=Path(__file__).resolve().parent


def write(name, rows):
    with (HERE/"data"/name).open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main():
    matches=[]
    p=np.array([.2,.1,.05,.025,.01,.001])
    for width in (2,4,8):
        h,edge=edge_modes(p,-1.,width,96)
        for ix,k in enumerate(p):
            pair=np.argsort(abs(h[ix]))[:2]
            projection=np.sum(edge[ix][:,pair]**2,axis=0)
            mode=pair[np.argmax(projection)]
            w=projection.max()
            matches.append(dict(W=width,p=k,edge_weight=w,h=h[ix,mode],
                         nearest_over_h=w*np.sin(k)/h[ix,mode],
                         matched_over_h=w*(2*np.sin(k)-.5*np.sin(2*k))/h[ix,mode]))
    write("stress_projection.csv",matches)
    gaps=[]
    for mass in (-1.5,-1.,2.5):
        for width in (2,4,8):
            parts=[]
            for ks in np.array_split(np.linspace(0,np.pi,1025),17):
                a=real_occupied_factor(ks,width,96,mass)
                occ=np.linalg.eigvalsh(a@a.transpose(0,2,1))
                near=np.take_along_axis(occ,abs(occ-.5).argmin(axis=1)[:,None],axis=1)[:,0]
                parts.extend(zip(ks,abs(np.log1p(-near)-np.log(near))))
            k,g=min(parts,key=lambda t:t[1])
            gaps.append(dict(mass=mass,width=width,p_min_sample=k,min_abs_energy=g,
                             abs_energy_at_zero=parts[0][1],mesh_intervals=1024))
    write("strip_gaps.csv",gaps)


if __name__=="__main__":
    main()
