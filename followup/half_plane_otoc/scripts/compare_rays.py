"""Consolidate numerical checks. Resolution is an empirical, observable-specific test."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from hp_contour import kernel_allowance

DATA=ROOT/"data"


def indexed(path,cap=None):
    frame=pd.read_csv(path,float_precision="round_trip")
    if cap is not None:
        frame=frame[frame.cutoff==cap]
    return frame.set_index(["s","y"])


def table(mass):
    name=f"{mass:g}"
    ha=DATA/"hankel"
    grids={label:indexed(ha/f"{name}_{label}.csv",1e-14) for label in
           ("normal20","normal32","ky8192","ky16384","fine")}
    grids["cap"]=indexed(ha/f"{name}_fine.csv",1e-12)
    for label in ("lateA","lateB","regularA","regularB"):
        file=DATA/"late"/f"{name}_{label}.csv"
        if file.exists():grids[label]=indexed(file)
    for label in "abcd":
        file=DATA/"warped"/f"{name}_{label}.csv"
        if file.exists():grids["warp"+label]=indexed(file)
    grids["boost"]=indexed(DATA/f"direct_rays_m{name}_L2.csv")
    boost_status=indexed(DATA/"direct_comparison.csv")
    boost_status=boost_status[boost_status.m==mass]
    if mass==-1.5 and (DATA/"direct_regular_late.csv").exists():
        grids["hpboost"]=indexed(DATA/"direct_regular_late_L1.csv")
        hp_status=indexed(DATA/"direct_regular_late.csv")
    keys=sorted(set().union(*(set(f.index) for f in grids.values())))
    records=[]
    for key in keys:
        s,y=key
        rows={label:f.loc[key] for label,f in grids.items() if key in f.index}
        # Multiple velocities share a rounded center at early times. Keep the first;
        # all raw kernels, means and tube radii are identical for that center.
        rows={k:(row.iloc[0] if isinstance(row,pd.DataFrame) else row) for k,row in rows.items()}
        ranked=["warpd","warpc","warpb","warpa","regularB","regularA","lateB","lateA","fine","ky16384","ky8192"]
        refkey=next((k for k in ranked if k in rows),None)
        if not refkey:continue
        ref=rows[refkey]
        peers=[]
        if refkey.startswith("warp"):
            peers += [k for k in ["warpc","warpb","warpa"] if k in rows and k!=refkey][:1]
            if "lateB" in rows:peers.append("lateB")
        elif refkey.startswith("regular"):
            peers += [k for k in ["regularA","fine"] if k in rows and k!=refkey]
        elif refkey.startswith("late"):
            peers += [k for k in ["lateA","fine"] if k in rows and k!=refkey]
        else:
            peers += [k for k in ["ky16384","ky8192"] if k in rows and k!=refkey][:1]
        # Preserve the independent boost comparison and its own mask. A censored
        # low-resolution method does not set the resolution of a finer warped integral.
        reliable_boost=("boost" in rows and key in boost_status.index and bool(boost_status.loc[key,"resolved"]))
        reliable_hp=("hpboost" in rows and bool(hp_status.loc[key,"resolved"]))
        if reliable_hp:peers.append("hpboost")
        elif reliable_boost:peers.append("boost")
        X=complex(ref.X_re,ref.X_im)
        Z=complex(ref.Z_re,ref.Z_im)
        peers=list(dict.fromkeys(peers))
        def spread(channel):
            if channel=="G":return max((abs(ref.G-rows[k].G) for k in peers),default=0.)
            return max((abs(complex(ref[channel+"_re"]-rows[k][channel+"_re"],
                                    ref[channel+"_im"]-rows[k][channel+"_im"])) for k in peers),default=0.)
        # Extra fixed-ky normal refinement and phase cutoff sensitivity where available.
        def extra(ch):
            return sum(abs(complex(rows[a][ch+"_re"]-rows[b][ch+"_re"],rows[a][ch+"_im"]-rows[b][ch+"_im"]))
                       for a,b in (("normal20","normal32"),("fine","cap")) if a in rows and b in rows)
        floor=32*np.finfo(float).eps*(1+s/12)
        dx=3*(spread("X")+extra("X"))+floor
        dz=3*(spread("Z")+extra("Z"))+floor
        allow=max(3*spread("G"),float(kernel_allowance(X,Z,dx,dz,ref.a,ref.c)))
        if reliable_hp:allow=max(allow,hp_status.loc[key,"allowance"])
        elif reliable_boost:allow=max(allow,rows["boost"].G_spectral_allowance)
        # Keep the RMS of the finest available physical grid and compare a second mesh.
        tube=next((k for k in ("regularB","regularA","lateB","lateA","fine","ky16384","ky8192")
                   if k in rows),None)
        tr=rows[tube].G_tube_rms if tube else np.nan
        alt=next((k for k in {"regularB":["regularA","fine"],"regularA":["fine","lateB"],
                    "lateB":["lateA","fine"],"lateA":["fine"],"fine":["ky16384","ky8192"],
                    "ky16384":["ky8192"],"ky8192":["normal32"]}.get(tube,[]) if k in rows),None)
        # Tube statistic uses changes in the whole window; pointwise radii do not bound its RMS.
        terr=3*abs(tr-rows[alt].G_tube_rms)+floor**2 if alt else np.nan
        static_variation=max((abs(ref.G0-rows[k].G0) for k in peers if "G0" in rows[k]),default=np.nan)
        rec=dict(m=mass,s=s,y=y,v=y/s if s else np.nan,reference=refkey,checks=" ".join(peers),
                 static_refinement_spread=static_variation,
                 G=ref.G,G0=ref.G0,delta=ref.delta,X_re=X.real,X_im=X.imag,Z_re=Z.real,Z_im=Z.imag,
                 G_allowance=allow,resolved=bool(peers and abs(ref.G)>3*allow),X_allowance=dx,Z_allowance=dz,
                 tube_reference=tube,tube_check=alt,G_tube_rms=tr,tube_grid_allowance=terr,
                 tube_grid_resolved=bool(alt and tr>3*terr))
        records.append(rec)
    return pd.DataFrame(records)


def fits(frame):
    results=[]
    for (m,v),g in frame.query("s>=32 and tube_grid_resolved").groupby(["m","v"]):
        for start in (32,64,128):
            sub=g[g.s>=start].sort_values("s")
            if len(sub)<6:continue
            s=sub.s.to_numpy(); y=np.log(sub.G_tube_rms.to_numpy())
            hold=max(2,len(s)//4)
            for name,col in (("power",np.log(s)),("exponential",s)):
                design=np.column_stack([np.ones_like(s),-col])
                par=np.linalg.lstsq(design[:-hold],y[:-hold],rcond=None)[0]
                residual=design@par-y
                results.append(dict(m=m,v=v,model=name,start=s[0],end=s[-1],last_train=s[-hold-1],
                            n=len(s),held=hold,decay=par[1],train_log_rms=np.sqrt(np.mean(residual[:-hold]**2)),
                            held_log_rms=np.sqrt(np.mean(residual[-hold:]**2))))
    return pd.DataFrame(results)


if __name__=="__main__":
    frames=pd.concat([table(m) for m in (-1.5,-1,-.5)],ignore_index=True)
    frames.to_csv(DATA/"ray_checks.csv",index=False)
    fits(frames).to_csv(DATA/"ray_fits.csv",index=False)
