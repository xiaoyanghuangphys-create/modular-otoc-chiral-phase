"""Compare measured width slopes, bulk density and signed surface excess."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
MASSES = (-1.5,-1.,-.5)
COLORS = ("#295b8f","#7651a2","#007c70")
MARKERS = ("o","s","^")


def read(name):
    with (DATA / name).open() as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with (DATA/name).open("w",newline="") as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def key(row, field="mass"):
    return (float(row[field]),float(row.get("ax",1)),int(row["ell"]),int(row["k"]))


def first_and_last(rows):
    return np.array([(int(r["W"]),float(r["cmi_nats"])) for r in sorted(rows,key=lambda r:int(r["W"]))]).T


def main():
    bulk = {key(r):r for r in read("bulk_density.csv")}
    surface = {key(r):r for r in read("excess_summary.csv")}
    rectangles = {}
    for path in sorted(DATA.glob("finite_*_cmi.csv")):
        for r in read(path.name):
            rectangles.setdefault(key(r,"m"),[]).append(r)
    checks = []
    for r in read("finite_slopes.csv"):
        coord = key(r,"m")
        if coord not in bulk: continue
        target = bulk[coord]
        rate, slope = float(target["density"]), float(r["slope"])
        both = int(target["resolved"]) and int(r["resolved"]) and rate>0
        checks.append(dict(m=coord[0],ax=coord[1],ell=coord[2],k=coord[3],
                           W_lo=r["W_lo"],W_hi=r["W_hi"],slope=slope,
                           slope_allowance=r["allowance"],density=rate,
                           density_allowance=target["allowance"],
                           both_resolved=int(both),
                           relative_difference=(slope-rate)/rate if both else ""))
    write("width_slope_checks.csv",checks)

    cross = []
    for (m,ax,l,k),r in sorted(surface.items()):
        if (m,ax,l,k) not in bulk: continue
        source = bulk[m,ax,l,k]
        q = float(source["density"])
        beta = 2*float(r["edge_excess"])
        ok = int(r["resolved"]) and int(source["resolved"]) and q>0
        cross.append(dict(m=m,ax=ax,ell=l,k=k,W_measured=r["W_max"],bulk_density=q,
                          two_boundary_excess=beta,resolved=int(ok),
                          equality_width=abs(beta)/q if ok else ""))
    write("crossover_widths.csv",cross)

    rates = []
    for m,ax in sorted({(m,ax) for m,ax,l,k in bulk}):
        for k in (1,2,4):
            for lo,hi in ((4,8),(8,12),(12,16),(16,24),(24,32),(32,48)):
                a,b = bulk.get((m,ax,lo,k)),bulk.get((m,ax,hi,k))
                if a is None or b is None or not int(a["resolved"]) or not int(b["resolved"]):
                    continue
                x,y = float(a["density"]),float(b["density"])
                rate = (np.log(x)-np.log(y))/(k*(hi-lo))
                with np.errstate(divide="ignore"):
                    scale = 2*min(abs(np.log(abs(m+1))),abs(np.log(abs(m-1)))) if ax==1 else ""
                rates.append(dict(m=m,ax=ax,k=k,ell_lo=lo,ell_hi=hi,
                                  buffer_lo=lo*k,buffer_hi=hi*k,rate=rate,
                                  twice_projector_inverse_length=scale))
    write("density_rates.csv",rates)

    fig, grid=plt.subplots(2,2,figsize=(9.5,7.4),layout="constrained")
    raw, plateau, density, edge=grid.flat
    for m,col,marker in zip(MASSES,COLORS,MARKERS):
        l,k=4,1
        w,i=first_and_last(rectangles[m,1,l,k])
        q=float(bulk[m,1,l,k]["density"])
        e=float(surface[m,1,l,k]["edge_excess"])
        raw.plot(w,2*e+w*q,color=col,lw=1.3)
        raw.scatter(w,i,color=col,marker=marker,s=22,label=f"m = {m:g}")
        vals=sorted((l,float(r["density"])) for (mm,ax,l,k),r in bulk.items()
                    if (mm,ax,k)==(m,1,1) and int(r["resolved"]))
        density.semilogy(*zip(*vals),color=col,marker=marker,ms=3,lw=1.4)
        points=sorted((l,float(r["edge_excess"])) for (mm,ax,l,k),r in surface.items()
                      if (mm,ax,k)==(m,1,1) and int(r["resolved"]))
        if points:
            lengths,values=np.array(points).T
            edge.loglog(lengths,abs(values),color=col,lw=1,alpha=.7)
            for sign in (-1,1):
                mask=values*sign>0
                edge.scatter(lengths[mask],abs(values[mask]),marker=marker,s=26,
                             edgecolor=col,facecolor=col if sign>0 else "white",zorder=3)
    w,i=first_and_last(rectangles[-1,1,12,1])
    q=float(bulk[-1,1,12,1]["density"]); e=float(surface[-1,1,12,1]["edge_excess"])
    plateau.plot(w,(q*w+2*e)*1e6,color="#444444",ls="--",label=r"$W\gamma+\beta$")
    plateau.scatter(w,i*1e6,s=26,color=COLORS[1],marker="s",label="Finite rectangles",zorder=3)
    raw.set(title=r"Width scan at $\ell=4$",xlabel=r"Strip width $W$",ylabel="CMI (nats)")
    plateau.set(title=r"Apparent plateau at $m=-1$, $\ell=12$",xlabel=r"Strip width $W$",ylabel=r"CMI ($10^{-6}$ nats)")
    density.set(title="CMI per transverse row",xlabel=r"End length $\ell$",ylabel=r"$\gamma$ (nats per row)")
    edge.set(title="Bulk-subtracted boundary excess",xlabel=r"End length $\ell$",ylabel=r"$|\beta|/2$ (nats)")
    edge.legend(handles=[Line2D([],[],marker="o",mfc="0.3",color="0.3",ls="",label="Positive"),
                         Line2D([],[],marker="o",mfc="white",color="0.3",ls="",label="Negative")],
                frameon=False,fontsize=9)
    for a in (raw,plateau): a.legend(frameon=False,fontsize=9)
    ticks=[2,4,8,16,32,64]
    xmax=edge.get_xlim()[1]
    edge.set_xticks([n for n in ticks if n<=xmax],labels=[str(n) for n in ticks if n<=xmax])
    edge.xaxis.set_minor_formatter(NullFormatter())
    for a in grid.flat:
        a.grid(alpha=.2)
        for side in ("top","right"):a.spines[side].set_visible(False)
    fig.savefig(HERE/"width_scaling.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
