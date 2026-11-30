"""Compare CMI-tail hypotheses and finite geometries using the saved resolvent data."""
from pathlib import Path
import argparse
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from plot_static import ROOT, csv_write, readrows, model_fit, plt


def plot(data,figs):
    rows=[r for n in ("static_tail","static_tail_wide","static_tail_extra") if (data/f"{n}.csv").exists()
          for r in readrows(data/f"{n}.csv")]
    groups={}
    for r in rows:
        key=(r["model"],int(r["Lx"]),int(r["Ly"]),int(r["W"]))
        groups.setdefault(key,[]).append(r)
    def extract(key):
        rr=groups[key]
        x,y,f=(np.array([float(r[k]) for r in rr]) for k in ("ell","cmi","floor"))
        ok=y>f
        return x[ok],y[ok],f[ok]
    fits=[]; slopes=[]
    for key in groups:
        x,y,f=extract(key)
        for x1,x2,v1,v2 in zip(x[:-1],x[1:],y[:-1],y[1:]):
            slopes.append(dict(model=key[0],Lx=key[1],Ly=key[2],W=key[3],ell1=x1,ell2=x2,
                               local_xi=(x2-x1)/np.log(v1/v2),local_power=np.log(v1/v2)/np.log(x2/x1)))
        for a,b in ((8,18),(10,20),(14,30),(18,36),(20,40)):
            sel=(x>=a)&(x<=b)
            xx=x[sel]; yy=np.log(y[sel])
            if len(xx)<4: continue
            for kind in ("exp","power","exp_power","stretched"):
                c,p,residual,predict=model_fit(xx,yy,kind)
                nexts=x[x>xx[-1]]
                h=np.nan if len(nexts)==0 else float(np.log(y[x==nexts[0]][0])-predict(nexts[:1])[0])
                fits.append(dict(model=key[0],Lx=key[1],Ly=key[2],W=key[3],ell_min=xx[0],ell_max=xx[-1],
                                 points=len(xx),fit=kind,intercept=c[0],slope=c[1],power=(c[2] if kind=="exp_power" else p),
                                 log_rms=np.sqrt(np.mean(residual**2)),max_log_residual=max(abs(residual)),
                                 next_log_residual=h))
    csv_write(data/"static_tail_fits.csv",fits)
    csv_write(data/"static_tail_slopes.csv",slopes)
    x,y,f=extract(("m-1",96,144,44))
    use=(x>=20)&(x<=40)
    x,y,f=x[use],y[use],f[use]
    lo,hi=np.log(y-f),np.log(y+f)
    sensitivity=[]
    for kind in ("exp","power","exp_power","stretched"):
        def min_extra_log_slack(p):
            columns={"exp":[x],"power":[np.log(x)],"exp_power":[x,np.log(x)],"stretched":[x**p]}[kind]
            design=np.column_stack([np.ones_like(x)]+columns)
            n=design.shape[1]
            a=np.column_stack((np.vstack((design,-design)),-np.ones(2*len(x))))
            result=linprog([0]*n+[1],A_ub=a,b_ub=np.r_[hi,-lo],bounds=[(None,None)]*n+[(0,None)])
            if not result.success: raise RuntimeError(result.message)
            return result.fun
        p=minimize_scalar(min_extra_log_slack,method="bounded",bounds=(.02,2.)).x if kind=="stretched" else 1.
        # Withhold ell=36 and 40, then evaluate the prediction at 40.
        predict=model_fit(x[:-2],np.log(y[:-2]),kind)[3]
        rel=float(np.exp(predict(x[-1:]))[0]/y[-1]-1)
        sensitivity.append(dict(fit=kind,ell_min=20,ell_max=40,points=len(x),
                                extra_log_slack=min_extra_log_slack(p),fit_through=33,
                                heldout_ell=40,predicted_relative_error=rel))
    csv_write(data/"static_tail_sensitivity.csv",sensitivity)
    fig,axs=plt.subplots(2,2,figsize=(9.5,7.2),layout="constrained")
    ax=axs[0,0]
    for key,marker in [(("m-1",32,48,10),"o"),(("m-1",48,72,16),"x"),(("m-1",64,96,20),"+"),(("m-1",96,144,44),"1"),(("m+3",48,72,16),"s")]:
        x,y,_=extract(key)
        ax.semilogy(x,y,marker=marker,ms=6,lw=1,label=f"{key[0]}, W={key[3]}, Ly={key[2]}")
    ax.axhline(1e-11,color=".55",ls=":"); ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",title="Long buffers, complete exterior"); ax.legend(fontsize=7)
    ax=axs[0,1]
    key=("m-1",96,144,44)
    x,y,_=extract(key)
    ax.loglog(x,y,"o",ms=4,color="k",label="W=44")
    sel=(x>=20)&(x<=40)
    for kind,ls in (("exp","-"),("power","--"),("exp_power",":"),("stretched","-.")):
        _,_,_,pred=model_fit(x[sel],np.log(y[sel]),kind)
        xx=np.linspace(14,40,150)
        ax.loglog(xx,np.exp(pred(xx)),ls,label={"exp":"Exponential","power":"Power","exp_power":"Power × exp.","stretched":"Stretched exp."}[kind],lw=1.5)
    ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",title="W=44 fits over 20–40, extended to 14"); ax.legend(fontsize=8)
    ax=axs[1,0]
    for key in (("m-1",64,96,20),("m-1",96,144,44),("m+3",48,72,16),("aniso",80,120,36)):
        vals=[s for s in slopes if (s["model"],s["Lx"],s["Ly"],s["W"])==key]
        ax.plot([(s["ell2"]+s["ell1"])/2 for s in vals],[s["local_xi"] for s in vals],".-",label=f"{key[0]}, W={key[3]}")
    ax.set(xlabel="Midpoint buffer width",ylabel="Local inverse log slope (sites)",title="Growth of apparent edge CMI length"); ax.legend(fontsize=8)
    ax=axs[1,1]
    for key in (("m-1.5",36,56,12),("m-0.5",36,56,12),("m+2.5",36,56,12),("m+4",36,56,12),("aniso",80,120,36)):
        if key not in groups: continue
        x,y,_=extract(key)
        ax.semilogy(x,y,".-",label=f"{key[0]}, W={key[3]}")
    ax.axhline(1e-11,color=".55",ls=":"); ax.set(xlabel="Buffer width ℓ",ylabel="Edge CMI (nats)",title="Mass and anisotropy dependence"); ax.legend(fontsize=8)
    for ax in axs.ravel(): ax.grid(alpha=.2)
    for ext in ("png","svg"):
        fig.savefig(figs/f"static_tail.{ext}",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=ROOT/"data"); p.add_argument("--figures",type=Path,default=ROOT/"figures")
    args=p.parse_args(); plot(args.data,args.figures)
