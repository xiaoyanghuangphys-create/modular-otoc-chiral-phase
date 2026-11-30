"""Join direct entropy and complementary-region calculations with numerical checks."""
import csv
import numpy as np
from bulk import DATA, MASSES, write


def load(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


def groups(rows):
    return {(int(r["ell"]),int(r["k"])):r for r in rows}


def matching(rows,m,ax):
    return groups(r for r in rows if float(r["mass"])==m and float(r.get("ax",1.))==ax)


def table():
    direct=load("bulk_direct.csv")
    hankel=load("bulk_hankel.csv")
    floors=load("bulk_floor.csv")
    output=[]
    for m,ax in [(m,1.) for m in MASSES]+[(-1.,.7)]:
        suffix=f"_m{m:g}" + ("" if ax==1 else f"_ax{ax:g}") + ".csv"
        hvals=matching(hankel,m,ax)
        ds=matching(direct,m,ax)
        ex=groups(load("bulk_fine"+suffix))
        short=groups(load("bulk_short"+suffix))
        if m==-.5:
            mid=groups(load("bulk_mid"+suffix))
            short.update({key:r for key,r in mid.items() if key in ex})
            deep=groups(load("bulk_deep"+suffix))
            ex.update(deep)
            short.update({key:mid[key] for key in deep})
        for l,k in sorted(set(hvals)|set(ex)):
            key=l,k
            r=dict(mass=m,ax=ax,ell=l,k=k,b=l*k)
            candidates=[]
            hv=hs=None
            if key in hvals:
                hv=float(hvals[key]["density"])
                hs=float(hvals[key]["coarse"])
                # Use a non-cancelling Hankel spectrum at each length. CMI
                # still subtracts order-one interval entropies.
                herr=4*abs(hv-hs)+3e-15
                candidates.append(("interval_hankel",hv,hs,herr))
            ev=es=err=quiet=None
            if key in ex:
                er=ex[key]
                ev=float(er["density"])
                es=float(short[key]["density"])
                h=30 if (m==-.5 and l==64) else 24
                cut=76 if h==30 else 72
                t0=np.exp(-cut)
                # Four absolute coefficients in M(b)-2M(b+l)+M(b+2l).
                omission=16*h*((1+t0)*np.log1p(t0)-t0*np.log(t0))
                far=max(float(fr["remote_mutual"]) for fr in floors if float(fr["mass"])==m
                        and float(fr["ax"])==ax and int(fr["h"])==h)
                quiet=max(16*(2*h*np.finfo(float).eps)**2,8*far)
                err=(4*abs(ev-es)+float(er["quadrature_remainder"])+omission+quiet)
                candidates.append(("exterior_mi",ev,es,err))
            method,val,coarse,allow=min(candidates,key=lambda c:c[3])
            original=float(ds[key]["density"]) if key in ds else None
            r.update(density=val,coarse=coarse,allowance=allow,resolved=int(val>5*allow),
                     method=method,interval=hv,interval_coarse=hs,direct=original,
                     exterior=ev,exterior_coarse=es,exterior_allowance=err,
                     exterior_arithmetic_floor=quiet)
            output.append(r)
    write("bulk_density.csv",output)


if __name__ == "__main__":
    table()
