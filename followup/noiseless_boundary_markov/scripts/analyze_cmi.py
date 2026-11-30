"""Deterministic CMI resolution flags, local slopes, window fits, and source tables."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parents[1]
DATA=HERE/'data'
FLOOR=1e-11
KEY=[-1.5,-1.,-.5,2.5,3.]

def load():
    rows=[pd.read_csv(f).assign(stage=f.stem.split('_')[0])
          for f in sorted((DATA/'cmi_runs').glob('*.csv'))]
    return pd.concat(rows,ignore_index=True)

def error_and_size(d):
    d=d.copy()
    d['numeric_allowance']=np.maximum.reduce([np.full(len(d),FLOOR),8*d.quad_discrepancy,
                               2*abs(d.particle-d.hole),2*abs(d.negative_mass)])
    rows=[]
    for r in d.query('stage in ["main","extended","frontier"]').itertuples():
        if r.stage=='frontier' and (r.Lx!=192 or r.W!=96 or r.ell<=48):continue
        v=d[(d.m==r.m)&(d.ax==1)&(d.tau==1)&(d.ell==r.ell)]
        wide=r.W in [64,96] and r.W>r.ell+8
        base_checks=v[(v.W==r.W)&(v.Lx==r.Lx)&(v.Ly==r.Ly)&(v.twist==0)]
        alt_width=v[(v.Lx==r.Lx)&(v.Ly==r.Ly)&(v.twist==0)&
                    (v.W>=min(64,r.W))&(v.W>=r.ell+9)&(v.W!=r.W)] if wide else base_checks
        alt_size=v[(v.W>=64 if wide else v.W==r.W)&(v.twist==0)&
                   ((v.Lx!=r.Lx)|(v.Ly!=r.Ly))&(v.W>=r.ell+9 if wide else True)]
        alt_twist=v[(v.W==r.W)&(v.twist!=0)&(v.Ly>=r.Ly)]
        def spread(other):
            return max(abs(other.cmi-r.cmi),default=np.nan)
        dw,ds,dt=spread(alt_width),spread(alt_size),spread(alt_twist)
        # Smaller circumferences are recorded as diagnostics even when converged
        # base/large-parent comparison is available.
        small=alt_size[(alt_size.Lx<r.Lx)|(alt_size.Ly<r.Ly)]
        large=alt_size[(alt_size.Lx>=r.Lx)&(alt_size.Ly>=r.Ly)]
        spread_large=spread(large)
        allowance=r.numeric_allowance+max([0]+[x for x in [dw,ds,dt] if np.isfinite(x)])
        label='below numerical allowance' if r.cmi<=r.numeric_allowance else (
              'size spread >10%' if allowance-r.numeric_allowance>.1*r.cmi else
              'mesh checked' if len(large) else 'base mesh only')
        rows.append(dict(m=r.m,W=r.W,ell=r.ell,Lx=r.Lx,Ly=r.Ly,stage=r.stage,
            cmi=r.cmi,numeric_allowance=r.numeric_allowance,width_change=dw,
            smaller_mesh_change=spread(small),larger_mesh_change=spread_large,twist_change=dt,
            n_size_meshes=len(alt_size),size_spread=ds,diagnostic_allowance=allowance,
            lower_diagnostic=max(0.,r.cmi-allowance),upper_diagnostic=max(0.,r.cmi)+allowance,flag=label))
    out=pd.DataFrame(rows)
    out.to_csv(DATA/'cmi_resolution.csv',index=False)
    return out

def half(g):
    return pd.concat([g[(g.W==64)&(g.ell<=48)],g[(g.W==96)&(g.ell>48)]]).sort_values(['m','ell'])

def local_and_envelope(g):
    result=[];envelopes=[]
    for geometry,z in [('half_plane',half(g))]+[(f'W{w}',g[g.W==w]) for w in (4,8,12,20,32)]:
        for m,q in z.groupby('m'):
            q=q.sort_values('ell')
            for pref in [2*np.log(4),4*np.log(4)]:
                for maximum in sorted(set(q.ell).intersection([8,12,16,20,24,30,40,48,50,56,64])):
                    subset=q[(q.ell<=maximum)&(q.cmi>q.numeric_allowance)&(q.upper_diagnostic<pref)]
                    if len(subset):
                        vals=subset.ell/np.log(pref/subset.upper_diagnostic); i=vals.idxmax()
                        envelopes.append(dict(m=m,geometry=geometry,max_ell=maximum,
                            prefactor=pref,xi_grid=float(vals.loc[i]),controlling_ell=int(subset.loc[i,'ell']),
                            last_resolved=int(subset.ell.max()),points=len(subset),
                            n_uninformative=int(sum(q[q.ell<=maximum].upper_diagnostic>=pref)),
                            n_censored=int(sum(q[q.ell<=maximum].cmi<=q[q.ell<=maximum].numeric_allowance))))
            for a,b in zip(q.itertuples(),list(q.itertuples())[1:]):
                if min(a.lower_diagnostic,b.lower_diagnostic)<=0:continue
                dr=b.ell-a.ell;lr=np.log(b.ell/a.ell)
                ds=np.log(a.cmi/b.cmi)
                dlo=np.log(a.lower_diagnostic/b.upper_diagnostic)
                dhi=np.log(a.upper_diagnostic/b.lower_diagnostic)
                result.append(dict(geometry=geometry,m=m,ell1=a.ell,ell2=b.ell,xi=dr/ds if ds>0 else np.inf,
                    xi_low=dr/dhi if dhi>0 else np.inf,xi_high=dr/dlo if dlo>0 else np.inf,
                    alpha=ds/lr,alpha_low=dlo/lr,alpha_high=dhi/lr))
    pd.DataFrame(result).to_csv(DATA/'cmi_local_slopes.csv',index=False)
    pd.DataFrame(envelopes).to_csv(DATA/'cmi_grid_envelopes.csv',index=False)
    bracket=pd.concat([pd.read_csv(f) for f in (DATA/'cmi_brackets').glob('*.csv')],ignore_index=True)
    checked=pd.read_csv(DATA/'cmi_bracket_checks.csv')
    bracket['largest_upper']=bracket[['upper','upper_order8']].max(axis=1)
    vals=pd.concat([bracket[['m','W','ell','largest_upper']],checked[['m','W','ell','upper']].rename(
        columns={'upper':'largest_upper'})]).groupby(['m','W','ell']).largest_upper.max()
    envelopes=[]
    for name,q in [('half_plane',half(g))]+[(f'W{w}',g[g.W==w]) for w in (4,8,12,20,32)]:
        for m,s in q.groupby('m'):
            lim=s.upper_diagnostic.copy()
            used=set()
            for row in s.itertuples():
                ix=(m,row.W,row.ell)
                if row.cmi<=row.numeric_allowance and ix in vals:
                    ub=1.2*vals.loc[ix]
                    if ub<lim.at[row.Index]:lim.at[row.Index]=ub;used.add(row.Index)
            for pref in [2*np.log(4),4*np.log(4)]:
                for maximum in sorted(set(s.ell).intersection([8,12,16,20,24,30,40,48,50,56,64])):
                    ss=s[(s.ell<=maximum)&(lim<pref)];ratio=ss.ell/np.log(pref/lim.loc[ss.index])
                    im=ratio.idxmax()
                    envelopes.append(dict(m=m,geometry=name,prefactor=pref,max_ell=maximum,
                        xi_grid=ratio[im],controlling_ell=int(s.at[im,'ell']),
                        censored_points=int((ss.cmi<=ss.numeric_allowance).sum()),used_svd_points=len(used.intersection(ss.index)),
                        n_uninformative=int(((s.ell<=maximum)&(lim>=pref)).sum())))
    pd.DataFrame(envelopes).to_csv(DATA/'cmi_grid_envelopes_with_limits.csv',index=False)

def fit_model(x,y,kind):
    def design(x,beta):
        if kind=='power':return np.c_[x*0+1,-np.log(x)]
        if kind=='exponential':return np.c_[x*0+1,-x]
        if kind=='exponential_power':return np.c_[x*0+1,-x,-np.log(x)]
        return np.c_[x*0+1,-x**beta]
    def solve(b):return np.linalg.lstsq(design(x,b),y,rcond=None)[0]
    def loss(b):return np.mean((design(x,b)@solve(b)-y)**2)
    b=minimize_scalar(loss,bounds=(.05,2.),method='bounded',options={'xatol':1e-9}).x if kind=='stretched' else 1.
    coef=solve(b)
    return (lambda x:design(x,b)@coef),coef,b

def fits(g):
    records=[]
    for geometry,z in [('half_plane',half(g)),('W4',g[g.W==4]),('W8',g[g.W==8])]:
        for m,s in z.groupby('m'):
            for multiplier in [.3,1.,3.]:
                q=s[(s.cmi>multiplier*s.numeric_allowance)&
                    ((s.diagnostic_allowance-s.numeric_allowance)<.1*s.cmi)].sort_values('ell')
                for start in [4,8,12,16,20]:
                    sub=q[q.ell>=start]
                    if len(sub)<6:continue
                    x=sub.ell.to_numpy(dtype=float);y=np.log(sub.cmi.to_numpy())
                    train=slice(None,-2);test=slice(-2,None)
                    for kind in ('exponential','power','exponential_power','stretched'):
                        pred,c,b=fit_model(x[train],y[train],kind)
                        resid=pred(x[train])-y[train];held=pred(x[test])-y[test]
                        records.append(dict(geometry=geometry,m=m,floor_multiplier=multiplier,
                            first_ell=int(x[0]),last_train=int(x[-3]),n_train=len(resid),
                            first_held=int(x[-2]),last_held=int(x[-1]),model=kind,
                            log_prefactor=c[0],coefficient1=c[1],coefficient2=c[2] if len(c)>2 else np.nan,
                            stretch_beta=b if kind=='stretched' else np.nan,train_log_rms=np.sqrt(np.mean(resid**2)),
                            held_log_rms=np.sqrt(np.mean(held**2)),held_log_error1=held[0],held_log_error2=held[1]))
    pd.DataFrame(records).to_csv(DATA/'cmi_fit_windows.csv',index=False)

def quantiles(d):
    out=[]
    sel=d.query('stage in ["main","extended","frontier"] and Lx==192 and Ly==240 and W in [4,8,16,64,96] and cmi>1e-11')
    for r in sel.itertuples():
        for sign in ('p','h','sum'):
            bins=np.array([getattr(r,f'p_bin{i:02d}') if sign=='p' else getattr(r,f'h_bin{i:02d}') if sign=='h'
                else getattr(r,f'p_bin{i:02d}')+getattr(r,f'h_bin{i:02d}') for i in range(17)])
            positive=np.cumsum(bins)/np.sum(bins)
            record=dict(m=r.m,W=r.W,ell=r.ell,sign=sign,integral=bins.sum())
            for p in [.1,.5,.9]:
                i=np.flatnonzero(positive>=p)[0]; lo=-48+3*i;hi=lo+3 if i<16 else np.inf
                record[f'q{int(100*p)}_log_t_lower']=lo;record[f'q{int(100*p)}_log_t_upper']=hi
            for threshold in [-24,-18,-12,-6,0]:record[f'fraction_logt_below_{threshold}']=positive[(threshold+48)//3-1]
            out.append(record)
    pd.DataFrame(out).to_csv(DATA/'cmi_t_quantiles.csv',index=False)

def fine_quantiles(d):
    from scipy.integrate import cumulative_trapezoid, trapezoid
    z=pd.read_csv(DATA/'cmi_integrands.csv')
    records=[]
    for (m,r),q in z.groupby(['m','ell']):
        row=d.query('stage=="main" and W==64 and m==@m and ell==@r').iloc[0]
        if row.cmi<=FLOOR:continue
        l=q.log_t.to_numpy()
        y=q.tD_particle.to_numpy()+q.tD_hole.to_numpy()
        a=cumulative_trapezoid(y,l,initial=0)/row.cmi
        rec=dict(m=m,W=64,ell=r,negative_fraction=trapezoid(np.minimum(y,0),l)/row.cmi,
                 reproduced_fraction=a[-1]+(row.p_bin16+row.h_bin16)/row.cmi)
        for f in (.1,.5,.9):
            hits=np.flatnonzero(a>=f)
            value=np.nan
            if hits.size and hits[0]>0:
                i=hits[0];value=l[i-1]+(l[i]-l[i-1])*(f-a[i-1])/(a[i]-a[i-1])
            rec[f'logt_q{int(100*f)}']=value
        records.append(rec)
    pd.DataFrame(records).to_csv(DATA/'cmi_t_quantiles_fine.csv',index=False)

def run():
    d=load();g=error_and_size(d);local_and_envelope(g);fits(g);quantiles(d);fine_quantiles(d)

if __name__=='__main__':run()
