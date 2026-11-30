"""Compare the open-rectangle modular flows, norm bounds, meshes and ray amplitudes."""
import csv
from pathlib import Path
import numpy as np
from theorem_checks import ceiling

HERE=Path(__file__).resolve().parent
DATA=HERE/"data"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with (DATA/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def coords(r):
    return (int(r["ell"]),r["form"],r["time"])


def main():
    primary=[]
    for stem in ("primary","long","deep"):
        primary.extend(read(DATA/f"open_{stem}.csv"))
    cmis={(int(r["ell"]),int(r["k"])):float(r["cmi"]) for r in read(HERE.parent/
          "growing_interval_cmi/data/precision_fine_m-1_growing.csv")}
    dyn=[]
    for r in primary +read(DATA/"open_k2.csv"):
        l,k,w,s=int(r["ell"]),int(r["k"]),int(r["W"]),float(r["s"])
        mu=cmis[l,k]
        q_a,q_c,na,nc=(float(r[x]) for x in ("q_a","q_c","norm_a","norm_c"))
        e=float(r["sandwich_error"])
        err=abs(float(r["F_flow_difference"]))
        radius=ceiling(s,min(2*np.log(2),mu),np.log(2))
        observed_coef=nc**2/q_c*(1+np.sqrt(float(r["local_background"])))/np.sqrt(q_a)
        dyn.append(dict(ell=l,k=k,form=r["form"],time=r["time"],s=s,eta=mu,
                 E_over_norm=e/na,source_E_ceiling=ceiling(s,mu,2*w*l*np.log(2)),
                 qubit_E_ceiling=radius,abs_delta_F_over_Fd=err,
                 above_background_roundoff=int(err>64*np.finfo(float).eps),
                 telescope_using_measured_E=e*observed_coef,
                 telescope_using_qubit_ceiling=radius*na*observed_coef,
                 quarter_connected_contraction_G=float(r["G"])*q_a*q_c/(na*nc)**2))
    write("open_bounds.csv",dyn)
    data={coords(r):r for r in primary}
    checks=[]
    for stem in ("eigh","long_check","reflect"):
        for r in read(DATA/f"open_{stem}.csv"):
            l,form,t=coords(r)
            if stem=="reflect":
                if t not in ("ray-1","ray1","static"): continue
                t={"ray-1":"ray1","ray1":"ray-1","static":"static"}[t]
            ref=data[l,form,t]
            row=dict(check=stem,ell=l,form=form,primary_time=t)
            for label in ("G","exchange","K4","sandwich_error","F_flow_difference"):
                diff=abs(float(r[label])-float(ref[label]))
                row[f"absolute_change_{label}"]=diff
            checks.append(row)
    write("open_convergence.csv",checks)


if __name__=="__main__": main()
