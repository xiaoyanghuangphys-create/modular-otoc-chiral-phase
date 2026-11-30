"""Signed width-independent contribution per entanglement cut, and measured width drift."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
EPS = np.finfo(float).eps


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def raw_estimates():
    estimates=defaultdict(list)
    for path in sorted(DATA.glob("finite_*_cmi.csv")):
        for r in read(path):
            if float(r["ax"]) != 1: continue
            key=(float(r["m"]),int(r["ell"]),int(r["k"]),int(r["W"]))
            estimates[key].append((float(r["cmi_nats"]),float(r["allowance"]),"rectangle"))
    signed={}
    for path in sorted(DATA.glob("excess_*_m*.csv")):
        for r in read(path):
            key=(float(r["m"]),int(r["W"]),int(r["n"]))
            value=float(r["S"])
            if key in signed and value != signed[key]:
                raise ValueError(f"Inconsistent entropy for rectangle {key}")
            signed[key]=value
    for m,w in sorted({(m,w) for m,w,n in signed}):
        for ell in (1,2,3,4,6,8,12,16,24,32,48,64):
            for k in (1,2,4):
                sizes=[ell*j for j in (k,k+1,k+2)]
                if any((m,w,n) not in signed for n in sizes): continue
                s=[signed[m,w,n] for n in sizes]
                # The scale counts potentially rounded near-pure modes in
                # each of the three entropies and the logarithmic sensitivity
                # of h near machine precision. Cross-code differences provide
                # an additional measured allowance wherever they overlap.
                allowance=EPS*abs(np.log(EPS))*w*(sizes[0]+2*sizes[1]+sizes[2])
                estimates[m,ell,k,w].append((2*s[1]-s[0]-s[2],allowance,"signed_QD"))
    return estimates


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk",type=Path,default=DATA/"bulk_density.csv")
    parser.add_argument("--output",type=Path,default=DATA)
    args=parser.parse_args()
    bulk={(float(r["mass"]),int(r["ell"]),int(r["k"])):r for r in read(args.bulk) if float(r.get("ax",1.))==1.}
    widths=[]
    for (m,l,k,w),methods in sorted(raw_estimates().items()):
        band=bulk.get((m,l,k))
        if band is None: continue
        q=float(band["density"])
        qe=float(band["allowance"])
        cmi,err,source=min(methods,key=lambda x:x[1])
        spread=max(abs(cmi-z[0]) for z in methods)
        err=max(err,4*spread)
        edge=(cmi-w*q)/2
        widths.append(dict(mass=m,ell=l,k=k,W=w,cmi=cmi,bulk_density=q,
                           edge_excess=edge,allowance=(err+w*qe)/2,source=source,
                           raw_allowance=err,bulk_allowance=qe,raw_method_spread=spread))
    groups=defaultdict(list)
    for r in widths:
        groups[r["mass"],r["ell"],r["k"]].append(r)
    summary=[]
    for (m,l,k),rows in sorted(groups.items()):
        if len(rows)<3: continue
        before,prev,last=rows[-3:]
        e,p,t=last["edge_excess"],prev["edge_excess"],before["edge_excess"]
        change=abs(e-p)
        last_three=max(abs(e-t),abs(p-t),change)
        err=last["allowance"]+2*last_three
        resolved=(abs(e)>3*err and last_three<=.1*abs(e))
        summary.append(dict(mass=m,ell=l,k=k,W_prev=prev["W"],W_max=last["W"],
                            bulk_density=last["bulk_density"],edge_excess=e,
                            previous_excess=p,width_change=change,allowance=err,
                            resolved=int(resolved),third_W=before["W"],spread_last_three=last_three,
                            raw_bulk_allowance=last["allowance"]))
    args.output.mkdir(parents=True,exist_ok=True)
    write(args.output/"excess_widths.csv",widths)
    write(args.output/"excess_summary.csv",summary)


if __name__=="__main__":
    main()
