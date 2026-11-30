"""Draw single-site CMI, convergence and resolvent figures from saved measurements."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/chiral-mpl')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze_cmi import DATA,HERE,load,half,KEY
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'figure.dpi':110,
                     'savefig.dpi':180,'legend.frameon':False,'axes.grid':True,'grid.alpha':.17})
COL=dict(zip(KEY,['#14816e','#4a438d','#bd481d','#337bae','#6c675a']))
def save(fig,name):
    fig.savefig(HERE/'figures'/f'{name}.png',bbox_inches='tight')
    fig.savefig(HERE/'figures'/f'{name}.pdf',bbox_inches='tight')
    plt.close(fig)
def curves(ax,q):
    for m,rows in q.groupby('m'):
        s=rows[rows.cmi>rows.numeric_allowance].sort_values('ell')
        ax.plot(s.ell,s.cmi,'o-',ms=3,lw=1.4,c=COL[m],label=f'{m:g}')
        ax.fill_between(s.ell.to_numpy(),s.lower_diagnostic.clip(lower=1e-13).to_numpy(),s.upper_diagnostic.to_numpy(),color=COL[m],alpha=.13)
    ax.set(yscale='log',xlabel='buffer radius ℓ',ylabel='CMI (nats)',ylim=(1.2e-12,.13))
    ax.axhline(1e-11,color='#333',ls=':',lw=.8)
def run():
    g=pd.read_csv(DATA/'cmi_resolution.csv');h=half(g)
    fig,axs=plt.subplots(2,2,figsize=(9.2,6.4),layout='constrained')
    curves(axs[0,0],g[g.W==4]);axs[0,0].set_title('(a) Fixed W = 4',loc='left')
    curves(axs[0,1],g[g.W==20]);axs[0,1].set_title('(b) Fixed W = 20',loc='left')
    for ax in axs[1]:curves(ax,h)
    axs[1,0].set_title('(c) Wide strip, linear radius',loc='left')
    axs[1,1].set_title('(d) Wide strip, logarithmic radius',loc='left');axs[1,1].set_xscale('log')
    axs[0,0].legend(title='mass m',ncol=2,fontsize=8)
    save(fig,'cmi_matched')
    fig,axs=plt.subplots(2,2,figsize=(9.2,6.1),layout='constrained')
    sl=pd.read_csv(DATA/'cmi_local_slopes.csv').query('geometry=="half_plane"')
    for m,s in sl.groupby('m'):
        mid=(s.ell1+s.ell2)/2
        for ax,col in zip(axs[0],['xi','alpha']):
            ax.plot(mid,s[col],'o-',ms=3,lw=1.3,c=COL[m],label=f'{m:g}')
            lo=s[col+'_low'].clip(lower=0);hi=s[col+'_high'].clip(upper=18)
            ax.fill_between(mid.to_numpy(),lo.to_numpy(),hi.to_numpy(),color=COL[m],alpha=.1)
    axs[0,0].set(title='(a) Local inverse slope',ylabel='ξ effective (sites)',ylim=(0,18))
    axs[0,1].set(title='(b) Local power',ylabel='α effective',ylim=(0,18))
    for a in axs[0]:a.set_xlabel('midpoint of adjacent radii')
    axs[0,0].legend(ncol=2,fontsize=8,title='mass m')
    env=pd.read_csv(DATA/'cmi_grid_envelopes.csv').query('geometry=="half_plane" and prefactor<3')
    for m,s in env.groupby('m'):
        axs[1,0].plot(s.max_ell,s.xi_grid,'o-',ms=3,c=COL[m]);
    axs[1,0].set(title='(c) Resolved-grid envelope',xlabel='maximum radius included',ylabel='ξ grid (sites)')
    t=load().query('W==4 and ell==40 and m==-0.5 and Lx==192 and stage in ["main","twist"]')
    for tw,s in t.groupby('twist'):
        s=s.sort_values('Ly');axs[1,1].plot(s.Ly,s.cmi*1e8,'o-',label=f'twist {tw:g}')
    axs[1,1].set(title='(d) Tangential mesh, W = 4, m = −0.5',xlabel='circumference',ylabel='CMI at ℓ = 40 (10⁻⁸ nats)');axs[1,1].legend(fontsize=8)
    save(fig,'cmi_scales')
    fig,axs=plt.subplots(2,3,figsize=(11.3,6.3),layout='constrained')
    z=pd.read_csv(DATA/'cmi_integrands.csv')
    colors=plt.cm.viridis(np.linspace(.08,.88,6))
    for ax,m in zip(axs.ravel()[:5],KEY):
        sub=z[z.m==m]
        for c,ell in zip(colors,[4,8,12,16,20,40]):
            v=sub[sub.ell==ell]; row=h[(h.m==m)&(h.ell==ell)].iloc[0]
            if row.cmi<=row.numeric_allowance:continue
            ax.plot(v.log_t,v.tD_particle/row.cmi,color=c,lw=1.2,label=str(ell))
            ax.plot(v.log_t,v.tD_hole/row.cmi,color=c,ls='--',lw=.8)
        ax.set(title=f'm = {m:g}',xlabel='ln t',ylabel='tD± / CMI',xlim=(-31,0),ylim=(-.005,.16))
    axs[0,0].legend(title='ℓ',ncol=2,fontsize=8)
    q=pd.read_csv(DATA/'cmi_t_quantiles.csv').query('W==64 and sign=="sum"')
    for m,v in q.groupby('m'):
        v=v.sort_values('ell')
        axs[1,2].plot(v.ell,v['fraction_logt_below_-12'],'o-',ms=2.5,c=COL[m],label=f'{m:g}')
    axs[1,2].set(title='Small-t contribution',xlabel='buffer radius ℓ',ylabel='fraction from ln t < −12',ylim=(-.03,1.05))
    axs[1,2].legend(title='m',ncol=2,fontsize=7)
    save(fig,'cmi_t_integrands')
    narrow=pd.read_csv(DATA/'cmi_integrands_narrow.csv')
    widths=pd.concat([z,narrow],ignore_index=True)
    fig,axs=plt.subplots(1,3,figsize=(11,3.4),layout='constrained')
    for ax,m,r in zip(axs,[-1.5,-1.,-.5],[8,16,16]):
        for w,sty in zip([4,16,64],[':','--','-']):
            s=widths[(widths.m==m)&(widths.ell==r)&(widths.W==w)]
            ax.plot(s.log_t,s.tD_particle+s.tD_hole,sty,lw=1.8,label=f'W = {w}')
        ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
        ax.set(xlim=(-30,0),xlabel='ln t',ylabel='t(D⁺ + D⁻) (nats)',title=f'm = {m:g}, ℓ = {r}')
    axs[0].legend()
    save(fig,'cmi_width_integrands')
    b=pd.concat([pd.read_csv(p) for p in sorted((DATA/'cmi_brackets').glob('*'))])
    fig,axs=plt.subplots(1,2,figsize=(9.2,3.6),layout='constrained')
    for ax,w in zip(axs,[4,64]):
        for m in [-1.5,-1.,-.5]:
            s=b[(b.W==w)&(b.m==m)]
            ax.plot(s.ell,s.lower,'--',lw=1,c=COL[m])
            ax.plot(s.ell,s.upper,'-',lw=1.4,c=COL[m],label=f'{m:g}')
            ax.fill_between(s.ell.to_numpy(),s.lower.to_numpy(),s.upper.to_numpy(),color=COL[m],alpha=.07)
        ax.set(yscale='log',ylim=(1e-15,1),xlabel='buffer radius ℓ',ylabel='CMI bounds (nats)',title=f'W = {w}, 192 × 240 parent')
    axs[1].legend(title='mass m')
    save(fig,'cmi_enclosures')
if __name__=='__main__':run()
