"""Summarize the checked strip CMIs, finite-k shape and doubling slopes."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CASES = ((-1., .7, 2), (-.5, 1., 4), (-1., 1., 8))
COLORS = ("#8b520f", "#00726e", "#5a4498")
LABELS = (r"$m=-1,\ a_x=0.7$", r"$m=-0.5$", r"$m=-1$")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (DATA / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def shape(k, p):
    return k**(-p) + (k+2)**(-p) - 2*(k+1)**(-p)


def precision_file(m, kind):
    return DATA / f"precision_fine_m{m:g}_{kind}.csv"


def exceptional(m, ax, checked):
    if ax == 1:
        intervals = read(precision_file(m, "growing"))
        cells = read(precision_file(m, "curvature"))
        d = np.array([float(r["cmi"]) for r in cells])
    else:
        intervals = [r for r in checked if float(r["mass"])==m and
                     int(r["width"])==2 and float(r["ax"])==ax and int(r["resolved"])]
        cells = read(DATA / "positive_curvatures.csv")
        ds = {int(r["n"]):float(r["cmi"]) for r in cells if float(r["mass"])==m
              and int(r["width"])==2 and float(r["ax"])==ax and int(r["resolved"])}
        d = np.full(max(ds)+1, np.nan)
        for n, value in ds.items():
            d[n] = value
    return {(int(r["ell"]),int(r["k"])):float(r["cmi"]) for r in intervals}, d


def shifted_fit(intervals, lengths, shift):
    # One common amplitude and power across k. A shared extrapolation length
    # parametrizes a possible first subleading term of the interval entropy.
    geometry = np.array([(l,k) for l in lengths for k in (1,2,4) if (l,k) in intervals])
    l, k = geometry.T
    log_i = np.log([intervals[tuple(row)] for row in geometry])

    def residual(params):
        log_d, power = params[:2]
        s = params[2] if shift else 0.
        val = (k*l+s)**(-power) + ((k+2)*l+s)**(-power) - 2*((k+1)*l+s)**(-power)
        return log_d+np.log(val)-log_i

    x = [0., 4., 0.] if shift else [0., 4.]
    lower = [-100., .1, -min(l)/2] if shift else [-100., .1]
    upper = [100., 16., min(l)] if shift else [100., 16.]
    result = least_squares(residual, x, bounds=(lower,upper), xtol=1e-13, gtol=1e-13)
    return result.x, np.sqrt(np.mean(residual(result.x)**2)), len(geometry)


def main():
    checked = read(DATA / "positive_growing.csv")
    fig, axes = plt.subplots(2,2,figsize=(9.6,7.4),layout="constrained")
    decay, slopes, ratios, regular = axes.flat
    dyadic, shapes, large_k, fits, curvatures = [], [], [], [], []
    for j, (m,ax,p) in enumerate(CASES):
        vals, d = exceptional(m,ax,checked)
        fields = dict(m=m, ax=ax, W=2, contact_order=p)
        color = COLORS[j]
        lengths = sorted(l for l,k in vals if k==1 and l>=4)
        y = [vals[l,1] for l in lengths]
        decay.loglog(lengths,y,color=color,label=LABELS[j],lw=1.8)
        for k in (1,2,4):
            for l in sorted(l for l,k0 in vals if k0==k and l%2==0 and (l//2,k) in vals):
                eff = np.log2(vals[l//2,k]/vals[l,k])
                dyadic.append(dict(**fields,k=k,ell=l,cmi=vals[l,k],doubling_exponent=eff))
            if k==1:
                subset = [r for r in dyadic if r["m"]==m and r["ax"]==ax and r["k"]==1 and r["ell"]>=8]
                slopes.semilogx([r["ell"] for r in subset],[r["doubling_exponent"] for r in subset],
                                color=color,lw=1.8)
                slopes.axhline(p,color=color,lw=.7,alpha=.6,ls="--")
        for k in (2,4):
            rows = []
            for l in lengths:
                if (l,k) not in vals: continue
                ratio = vals[l,k]/vals[l,1]
                asymptote = shape(k,p)/shape(1,p)
                rows.append(dict(**fields,k=k,ell=l,ratio=ratio,shape_ratio=asymptote,
                                 ratio_over_prediction=ratio/asymptote))
            shapes.extend(rows)
            visible = [r for r in rows if r["ell"] >= 16]
            ratios.loglog([r["ell"] for r in visible],[r["ratio_over_prediction"] for r in visible],
                            color=color,ls="-" if k==2 else "--",lw=1.6)
        for b in (96,192):
            if (b,1) not in vals: continue
            for k in (1,2,4,8,16):
                l = b//k
                seq = d[b:b+2*l-1]
                if len(seq)!=2*l-1 or not np.isfinite(seq).all(): continue
                tri = np.convolve(np.ones(l),np.ones(l))
                measured = k*k*(tri@seq)/vals[b,1]
                expected = k**(p+2)*shape(k,p)/shape(1,p)
                large_k.append(dict(**fields,b=b,k=k,ell=l,
                                    scaled_ratio=measured,predicted=expected,
                                    ratio_over_prediction=measured/expected))
        for n in (32,64,128,256):
            # Average over a fixed fractional window to limit interference of the two contacts.
            a, b = d[n:n+n//8], d[2*n:2*n+n//4]
            if len(b)!=n//4 or not np.isfinite(np.r_[a,b]).all(): continue
            curvatures.append(dict(**fields,n=n,two_n=2*n,
                                   mean_d_n=a.mean(),mean_d_2n=b.mean(),
                                   doubling_exponent=np.log2(a.mean()/b.mean())))
        for low in (16,32,64):
            ls = [l for l in (16,24,32,48,64,96,128,192,256) if l>=low]
            for shifted in (False,True):
                par,rms,num = shifted_fit(vals,ls,shifted)
                fits.append(dict(**fields,min_ell=low,num=num,shifted=int(shifted),
                            power=par[1],shift=par[2] if shifted else 0.,
                            amplitude=np.exp(par[0]),rms_log=rms))

    for w, m, name, color in [(2,-1.5,r"$W=2,\ m=-1.5$","#226299"),
                               (1,-1., r"$W=1,\ m=-1$","#5a4498"),
                               (1,-.5,r"$W=1,\ m=-0.5$","#00726e")]:
        points=sorted((int(r["ell"]),float(r["cmi"])) for r in checked
                      if float(r["mass"])==m and int(r["width"])==w and float(r["ax"])==1
                      and int(r["k"])==1 and int(r["resolved"]) and int(r["ell"])<=64)
        if points: regular.semilogy(*zip(*points),color=color,label=name,lw=1.8)
    decay.set(title="Growing intervals at width two",xlabel=r"End length $\ell$",ylabel="CMI (nats),  k = 1")
    slopes.set(title="Power measured by doubling",xlabel=r"End length $\ell$",ylabel=r"$\log_2[I(\ell/2)/I(\ell)]$")
    ratios.set(title="Finite aspect-ratio test",xlabel=r"End length $\ell$",ylabel="Measured / predicted CMI ratio",ylim=(.85,5.3))
    for axis, ticks in ((decay,[4,8,16,32,64,128,256]), (slopes,[8,16,32,64,128,256]),
                        (ratios,[16,32,64,128,192])):
        axis.set_xticks(ticks, labels=[str(n) for n in ticks])
        axis.xaxis.set_minor_formatter(NullFormatter())
    ratios.yaxis.set_minor_formatter(NullFormatter())
    ratios.set_yticks([1,1.5,2,3,5], labels=["1","1.5","2","3","5"])
    ratios.axhline(1,color="0.55",lw=.8)
    ratios.plot([],[],color="0.3",label="k = 2")
    ratios.plot([],[],color="0.3",ls="--",label="k = 4")
    regular.set(title="Regular strips on a semilog scale",xlabel=r"End length $\ell$",ylabel="CMI (nats),  k = 1")
    for a in axes.flat:
        a.grid(True,which="major",alpha=.2)
        for side in ("top","right"): a.spines[side].set_visible(False)
    for a in (decay,regular,ratios): a.legend(frameon=False,fontsize=9)
    fig.savefig(HERE/"scaling.png",dpi=190)
    plt.close(fig)
    for file,rows in (("doubling.csv",dyadic),("aspect_ratios.csv",shapes),
                      ("matched_buffer.csv",large_k),("power_fits.csv",fits),
                      ("curvature_exponents.csv",curvatures)):
        save(file,rows)


if __name__ == "__main__":
    main()
