"""Compare the two extended-probe calibrations with the QWZ contours."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
DATA=HERE/"data"
FORMS=("nearest","matched")
COLORS=("#286b77","#9c5c20")


def read(stem):
    with (DATA/(stem+".csv")).open() as f:
        return list(csv.DictReader(f))


def write(stem,rows):
    with (DATA/(stem+".csv")).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def identity(row):
    return (float(row["r"]),int(row["ell"]),row["form"],row["ray"])


def main():
    base={}
    for name in ("physical","cooling","cooling_short","long","cooling_long"):
        for row in read("strip_"+name):
            base[identity(row)]=row
    checks=[]
    for name in ("mesh_check","long_check","cooling_check"):
        for row in read("strip_"+name):
            coord=identity(row)
            if coord not in base:continue
            first=base[coord]
            checks.append(dict(r=coord[0],ell=coord[1],form=coord[2],ray=coord[3],
                               mesh1=first["ny"],mesh2=row["ny"],
                               scaled_change=float(row["scaled_cumulant"])-float(first["scaled_cumulant"]),
                               G_change=float(row["G_over_Q2"])-float(first["G_over_Q2"])))
    write("strip_convergence",checks)
    ward=next(float(r["ell_kappa4"]) for r in read("cft_ward")
              if float(r["displacement_over_ell"])==0 and float(r["ell_over_thermal_length"])==4)
    calibrated=[]
    for r in (1,2,4,8,16,32,64):
        for form in FORMS:
            z=base[r,8*r,form,"aligned"]
            meas=float(z["scaled_cumulant"])
            calibrated.append(dict(r=r,ell=8*r,ell_over_lambda=4,form=form,
                                   measured=meas,CFT_for_c1=ward,
                                   apparent_c=ward/meas if meas>0 else "",
                                   normalized_exchange=z["exchange_over_Q2"]))
    write("cooling_calibration",calibrated)

    fig,grid=plt.subplots(2,2,figsize=(10.5,7.6),layout="constrained")
    times,thermal,packets,stacks=grid.flat
    sweep=read("strip_sweep")
    for form,color in zip(FORMS,COLORS):
        lab="First neighbor" if form=="nearest" else "Two ranges"
        for power,style in ((1,"-"),(32,"--")):
            data=sorted((float(row["ray"].split("_")[1]),float(row["G_over_Q2"])) for row in sweep
                        if int(row["ell"])==128 and float(row["r"])==power and row["form"]==form)
            t,g=np.array(data).T
            times.plot(t,g/max(g),style,color=color,lw=1.8,label=f"{lab}, r={power}")
        curve=[row for row in calibrated if row["form"]==form]
        thermal.semilogx([x["r"] for x in curve],[x["measured"] for x in curve],marker="o",
                         color=color,label=lab,lw=1.6,ms=4)
    times.axvline(1,color="0.5",lw=.8,alpha=.6)
    times.set(title=r"Time of the OTOC peak, $\ell=128$",xlabel=r"$s/s_{\rm arrival}$",ylabel="G / peak G")
    times.legend(frameon=False,fontsize=8)
    thermal.axhline(ward,color="0.27",ls=":",lw=1.6,label="Single chiral CFT")
    thermal.set(title=r"Stress calibration at $\ell/\lambda=4$",xlabel=r"Ensemble power $r$",ylabel=r"$\ell K_4/\lambda$")
    thermal.set_xticks([1,2,4,8,16,32,64],labels=["1","2","4","8","16","32","64"])
    thermal.legend(frameon=False,fontsize=8)
    rows=read("packet_fine")
    for m,ray,color,lab in [(-1,1,COLORS[0],"Crossing, arrival"),(-1,-1,"#a89a88","Crossing, reverse"),
                            (-1.5,1,"#705397","Hybridized, same ray")]:
        values=sorted((int(x["ell"]),-float(x["K_over_Q2"])) for x in rows if
                      (float(x["mass"]),int(x["W"]),int(x["reflect"]),int(x["k"]),int(x["ray"]))==(m,2,0,1,ray))
        packets.semilogx(*zip(*values),color=color,label=lab,lw=1.8)
    op=sorted((int(x["ell"]),-float(x["K4"])) for x in read("open_packet") if abs(float(x["ray"])+1)<1e-12)
    packets.scatter(*zip(*op),s=23,marker="o",facecolor="none",edgecolor=COLORS[0],label="Finite ABC, arrival")
    packets.set(title="Two low-momentum packets, physical state",xlabel=r"End length $\ell$",ylabel=r"$-K_4$")
    packets.legend(frameon=False,fontsize=8)
    rows=read("packet_stacks")
    names=("one","reflected","two","opposite pair","two plus one minus","unequal two",
           "hidden counterpropagating partner")
    order={name:i for i,name in enumerate(names)}
    points=sorted([x for x in rows if x["stack"] in names and int(x["ell"])==512],key=lambda r:order[r["stack"]])
    x=np.arange(len(points))
    stacks.scatter(x-.09,[float(q["target_chern"]) for q in points],s=54,marker="o",facecolor="none",edgecolor="0.35",label="Bulk charge")
    stacks.scatter(x+.09,[float(q["c_inferred"]) for q in points],s=36,marker="x",color="#955312",label="Packet estimate")
    stacks.axhline(0,color="0.6",lw=.6)
    stacks.set_xticks(x,["R","L","2R","R+L","2R+L","2R\nunequal","R+L\nL hidden"])
    stacks.set(title=r"Charge from two rays, $\ell=512$",ylabel=r"Signed $c_-$",ylim=(-1.35,2.45))
    stacks.legend(frameon=False,fontsize=8,ncol=2)
    for a in grid.flat:
        a.grid(alpha=.18)
        for side in ("top","right"): a.spines[side].set_visible(False)
    fig.savefig(HERE/"extended_otoc.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
