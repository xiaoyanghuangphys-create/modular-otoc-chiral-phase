"""Fit resolved entropy profiles and plot data, without diagonalizations."""
from pathlib import Path
import argparse
import csv
from collections import defaultdict
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.size":9,"axes.spines.right":False,"axes.spines.top":False,
                     "savefig.bbox":"tight","svg.fonttype":"none"})


def csv_write(path, data):
    if not data:
        return
    with path.open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def readrows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def model_fit(x, logy, kind):
    parameter=np.nan
    if kind=="stretched":
        def loss(p):
            design=np.column_stack([np.ones(len(x)),x**p])
            return np.linalg.norm(logy-design@np.linalg.lstsq(design,logy,rcond=None)[0])
        parameter=minimize_scalar(loss,method="bounded",bounds=(.02,2.0)).x
    design={"exp":lambda z: [z*0+1,z], "power":lambda z: [z*0+1,np.log(z)],
            "exp_power":lambda z: [z*0+1,z,np.log(z)],
            "stretched":lambda z: [z*0+1,z**parameter]}[kind]
    predict=lambda z: np.column_stack(design(z))
    coeff=np.linalg.lstsq(predict(x),logy,rcond=None)[0]
    resid=logy-predict(x)@coeff
    return coeff,parameter,resid,lambda z: predict(z)@coeff


def analyze(data,figs):
    rows=readrows(data/"static_profiles.csv")
    groups=defaultdict(list)
    for row in rows:
        key=(row["model"],int(row["Lx"]),int(row["Ly"]),int(row["W"]),row["location"],int(row["core"]))
        groups[key].append(row)
    profiles={}
    fits=[]
    resids=[]
    local=[]
    main=[]
    for (label,lx,ly,w,loc,core), group in groups.items():
        cols={k:np.asarray([float(r[k]) for r in group]) for k in ("ell","mi","cmi","floor")}
        profiles[label,lx,loc,core]=cols
        for quantity in ("mi","cmi"):
            x=cols["ell"]
            series=cols[quantity]
            mask=series>cols["floor"]
            base=dict(model=label,Lx=lx,Ly=ly,W=w,location=loc,core=core,quantity=quantity)
            for j in range(1,len(x)):
                if mask[j] and mask[j-1] and series[j]<series[j-1]:
                    local.append(dict(**base,ell=x[j],local_xi=(x[j]-x[j-1])/np.log(series[j-1]/series[j])))
            if loc=="parent":
                maxr=min(10,lx//2-1,ly//2-1)
            elif loc=="interior":
                maxr=min(10,int(group[0]["depth"]),w-1-int(group[0]["depth"]))
            else:
                maxr=min(10,w-2-int(group[0]["depth"]),ly//2-2)
            windows={(a,b) for a in (2,3,4) for b in range(5,maxr+1) if b-a>=3}
            # Designated equal-weight log-linear window, capped by geometric clearance.
            designated=(2,min(8,maxr))
            if designated[1]-designated[0]>=3:
                windows.add(designated)
            xi_samples=[]
            best=None
            for a,b in sorted(windows):
                sel=(x>=a)&(x<=b)&mask
                xx=x[sel]; yy=np.log(series[sel])
                if len(xx)!=b-a+1:
                    continue
                for kind in ("exp","power","exp_power","stretched"):
                    coeff,p,residual,predict=model_fit(xx,yy,kind)
                    xi=-1/coeff[1] if kind in ("exp","exp_power") and coeff[1]<0 else np.nan
                    nexts=x[(x>b)&mask]
                    holdout=np.nan if len(nexts)==0 else float(np.log(series[x==nexts[0]][0])-predict(nexts[:1])[0])
                    fitdict=dict(**base,fit=kind,ell_min=a,ell_max=b,log_rms=float(np.sqrt(np.mean(residual**2))),
                                 log_maxabs=float(max(abs(residual))),next_log_residual=holdout,
                                 intercept=coeff[0],slope=coeff[1],power_exponent=(coeff[2] if kind=="exp_power" else p),
                                 xi=xi,designated=(a,b)==designated)
                    fits.append(fitdict)
                    if (a,b)==designated:
                        for ell,err in zip(xx,residual):
                            resids.append(dict(**base,fit=kind,ell=ell,log_residual=err))
                        if kind=="exp":
                            best=fitdict
                    if kind=="exp":
                        xi_samples.append(xi)
            if best:
                main.append(dict(**base,ell_min=best["ell_min"],ell_max=best["ell_max"],xi=best["xi"],
                                 min_window_xi=min(xi_samples),max_window_xi=max(xi_samples),
                                 log_rms=best["log_rms"],windows=len(xi_samples)))
    csv_write(data/"static_fits.csv",fits)
    csv_write(data/"static_fit_residuals.csv",resids)
    csv_write(data/"static_effective_lengths.csv",local)
    csv_write(data/"static_lengths.csv",main)
    by_model=defaultdict(list)
    for (model,lx,loc,core),p in profiles.items():
        if loc!="edge" or core!=1: continue
        for ell,y,floor in zip(p["ell"],p["cmi"],p["floor"]):
            if y>floor and ell>0: by_model[model].append((ell,y,floor))
    tailpaths=([data.parent/"static_tail_extra.csv"] if data.name=="additional_static" else
               [data/"static_tail.csv",data/"static_tail_wide.csv"])
    tails=[r for path in tailpaths if path.exists() for r in readrows(path)]
    for r in tails:
        ell,y,floor=[float(r[k]) for k in ("ell","cmi","floor")]
        if y>floor and ell>0: by_model[r["model"]].append((ell,y,floor))
    envrows=[]
    for model,triples in sorted(by_model.items()):
        # Fix the intercept from the one-site CMI bound, before using any fit.
        C=2*np.log(4)
        xi=max(x/np.log(C/(v+f)) for x,v,f in triples)
        envrows.append(dict(model=model,xi=xi,C=C,nominal_slope=2*np.pi*xi,
                            largest_ell=int(max(x for x,_,_ in triples)),points=len(triples)))
    csv_write(data/"static_envelopes.csv",envrows)
    figs.mkdir(exist_ok=True,parents=True)

    def save(fig,stem):
        for ext in ("png","svg"):
            fig.savefig(figs/f"{stem}.{ext}",dpi=170)
        plt.close(fig)

    from matplotlib.colors import ListedColormap
    fig,axs=plt.subplots(1,4,figsize=(10,3.5),layout="constrained")
    xx,yy=np.meshgrid(np.arange(16),np.arange(24),indexing="ij")
    for ax,mode in zip(axs,("Torus","Cut","Interior","Nested edge balls")):
        if mode=="Torus":
            d=np.minimum(abs(xx-4),16-abs(xx-4))+np.minimum(abs(yy-12),24-abs(yy-12))
        else:
            d=abs(xx-(3 if mode=="Interior" else 0))+np.minimum(abs(yy-12),24-abs(yy-12))
        vals=np.select([d==0,d<=3],[3,2],default=1)
        if mode=="Nested edge balls":
            vals=np.select([d==0,d<=2,d<=4,d<=7],[5,4,3,2],default=1)
        if mode!="Torus":
            vals[xx>=8]=0
            ax.axvline(-.5,color="k",lw=2)
        cmap=ListedColormap(["#f5f3ed","#b9c8d0","#ecbc73","#9a4837"] if mode!="Nested edge balls"
                            else ["#f5f3ed","#b9c8d0","#e9d9b8","#e7b66c","#c7794c","#842f2c"])
        ax.imshow(vals.T,origin="lower",cmap=cmap,vmin=0,vmax=len(cmap.colors)-1,interpolation="nearest")
        ax.set(xlabel="Normal x",title=mode,xticks=[0,7,15],yticks=[0,12,23])
    axs[0].set_ylabel("Periodic tangent y")
    save(fig,"static_masks")
    colors={"edge":"#a64239","parent":"#234d6e","interior":"#4b8368","depth1":"#ba8127"}
    if ("m-1",32,"edge",1) not in profiles:
        return
    fig,axs=plt.subplots(2,2,figsize=(9,6.1),layout="constrained")
    for i,q in enumerate(("cmi","mi")):
        for j,log in enumerate((False,True)):
            ax=axs[i,j]
            for loc in colors:
                p=profiles["m-1",32,loc,1]
                sel=p[q]>p["floor"] if log else np.ones(len(p[q]),bool)
                ax.plot(p["ell"][sel],p[q][sel],".-",label=loc,color=colors[loc])
            if log:
                ax.set_yscale("log")
                ax.axhline(float(profiles["m-1",32,"edge",1]["floor"][0]),color="0.55",ls=":",label="strip floor")
            ax.set(xlabel="Buffer width ℓ (sites)",ylabel="CMI (nats)" if i==0 else "MI (nats)",
                   title=("Linear" if not log else "Logarithmic")+" scale")
            ax.grid(alpha=.2)
    axs[0,0].legend(ncols=2)
    fig.suptitle("Whole-exterior information, m = −1, parent 32 × 48, strip width 10")
    save(fig,"static_profiles")
    fig,axs=plt.subplots(2,2,figsize=(9.4,6.5),layout="constrained")
    ax=axs[0,0]
    for s in (16,24,32,36):
        if ("m-1",s,"edge",1) in profiles:
            p=profiles["m-1",s,"edge",1]
            ax.semilogy(p["ell"],p["cmi"],".-",label=f"{s}×{next(k[2] for k in groups if k[1]==s)}, W={next(k[3] for k in groups if k[1]==s)}")
    ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",title="Size and cut separation"); ax.legend(fontsize=8)
    ax=axs[0,1]
    for label in ("m-1","m+1","m+3","aniso","reflected"):
        p=profiles[label,24,"edge",1]
        ax.plot(p["ell"][p["cmi"]>p["floor"]],p["cmi"][p["cmi"]>p["floor"]],".-",label=label)
    ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",yscale="log",title="Matching 24 × 36 parents, W = 8"); ax.legend(fontsize=8)
    ax=axs[1,0]
    for kind in ("exp","power","exp_power","stretched"):
        vals=[q for q in resids if q["model"]=="m-1" and q["location"]=="edge" and q["core"]==1 and q["Lx"]==36 and q["quantity"]=="cmi" and q["fit"]==kind]
        ax.plot([q["ell"] for q in vals],[q["log_residual"] for q in vals],".-",label=kind)
    ax.axhline(0,color="0.6",lw=.8); ax.legend(fontsize=8); ax.set(xlabel="Buffer width ℓ",ylabel="Data − fit (log nats)",title="Fit residuals on the widest strip")
    ax=axs[1,1]
    for label in ("m-1","m+3","aniso"):
        vals=[q for q in local if q["model"]==label and q["location"]=="edge" and q["core"]==1 and q["Lx"]==32 and q["quantity"]=="cmi"]
        ax.plot([q["ell"]-.5 for q in vals],[q["local_xi"] for q in vals],".-",label=label)
    ax.set(xlabel="Midpoint buffer width",ylabel="Local inverse log slope (sites)",title="Running edge CMI length"); ax.legend(fontsize=8)
    for ax in axs.ravel(): ax.grid(alpha=.2)
    save(fig,"static_scaling")

    ec=next(q for q in envrows if q["model"]=="m-1")
    fig,axs=plt.subplots(1,2,figsize=(9,3.4),layout="constrained")
    ax=axs[0]
    for s in (16,24,32,36):
        p=profiles["m-1",s,"edge",1]
        ax.semilogy(p["ell"],p["cmi"],".",label=f"Lx={s}")
    if tails:
        raw=[q for q in tails if q["model"]=="m-1" and q["W"]=="44"]
        ax.semilogy([float(q["ell"]) for q in raw],[float(q["cmi"]) for q in raw],"x",label="W=44 resolvent")
    xx=np.arange(ec["largest_ell"]+1)
    ax.plot(xx,ec["C"]*np.exp(-xx/ec["xi"]),"k--",label="Grid envelope")
    ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",title="Finite-grid envelope, m = −1"); ax.legend(fontsize=8)
    ax=axs[1]
    aa=readrows(data/"static_asymmetric.csv")
    for label in ("m-1","m+3","aniso"):
        selected=[q for q in aa if q["model"]==label and int(q["Lx"])==24]
        gg=np.array(sorted({int(q["min_g"]) for q in selected}))
        minima=[min(float(q["uncapped"]) for q in selected if int(q["min_g"])<=g) for g in gg]
        ax.plot(gg,minima,".-",label=label)
    ax.axhline(2,color="k",ls="--",label="Trivial bound 2")
    ax.set(xlabel="Support separation g",ylabel="Optimized uncapped estimate",title="Uniform static correction, width 8")
    ax.legend(fontsize=8)
    save(fig,"static_bounds")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=ROOT/"data")
    p.add_argument("--figures",type=Path,default=ROOT/"figures")
    args=p.parse_args()
    analyze(args.data,args.figures)
