#!/usr/bin/env python3
"""Analyze and plot saved contours independently of diagonalization."""
import csv
import gzip
import os
from pathlib import Path
import tempfile
import numpy as np
os.environ.setdefault('MPLCONFIGDIR',os.path.join(tempfile.gettempdir(),'chiral-mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
FIG=ROOT/'figures'
MODELS={'m1':'$m=-1$','rev':'$m=-1$, reflected','p1':'$m=+1$','aniso':'$m=-1$, $a_x=0.7$','p3':'$m=+3$','atomic':'atomic'}
DELTAS=(.005,.01,.02,.04)


def records(file):
    with (DATA/file).open() as f:
        return list(csv.DictReader(f))


def read(row):
    with np.load(DATA/'dynamics_maps'/row['file']) as f:
        return tuple(f[k] for k in ['s','x','F','Q'])


def save(fig,name):
    fig.savefig(FIG/f'dynamics_{name}.pdf',bbox_inches='tight',dpi=150)
    fig.savefig(FIG/f'dynamics_{name}.png',bbox_inches='tight',dpi=140)
    plt.close(fig)


def out_csv(name,rows):
    with (DATA/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def select(manifest, **kwargs):
    return [a for a in manifest if all(a[k]==str(v) for k,v in kwargs.items())]


def analyze(manifest):
    frontcols=['file','s','observable','direction','peak_r','peak','static_max','r_0.005','r_0.01','r_0.02','r_0.04']
    summary=[]
    with gzip.open(DATA/'dynamics_fronts.csv.gz','wt',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(frontcols)
        for row in manifest:
            s,x,f,q=read(row)
            g=f-q*q
            dy=f-f[s==0][0]
            for name,z in [('connected',g),('change',dy)]:
                for direct in [-1,1]:
                    ind=(direct*x>0)&(direct*x<=len(x)//4)
                    r=direct*x[ind]
                    vals=abs(z[:,ind])
                    imax=np.argmax(vals,axis=1)
                    peak=vals[np.arange(len(s)),imax]
                    p=np.where(peak>1e-12,r[imax],-1)
                    fstat=np.max(abs(g[s==0][:,ind]))
                    radii=[np.max(np.where(vals>=delta,r[None,:],-1),axis=1) for delta in DELTAS]
                    for i,t in enumerate(s):
                        writer.writerow([row['file'],t,name,direct,p[i] if p[i]>=0 else '',peak[i],fstat]+
                                        [rr[i] if rr[i]>=0 else '' for rr in radii])
                    if row['group'] not in ('main','noise','late') or name!='connected':
                        continue
                    for win in ((2,8),(4,12),(8,32),(32,128),(64,512)):
                        choose=(s>=win[0])&(s<=win[1])
                        if not (win[0] in s and win[1] in s and choose.sum()>=3):
                            continue
                        for kind,pts in [('ridge',p)]+[(str(d),rr) for d,rr in zip(DELTAS,radii)]:
                            valid=choose&(pts>=0)
                            frac=valid.sum()/choose.sum()
                            slope=np.polyfit(s[valid],pts[valid],1)[0] if valid.sum()>2 and frac==1 else ''
                            summary.append(dict(file=row['file'],direction=direct,threshold_or_ridge=kind,
                                start_s=win[0],end_s=win[1],valid_fraction=frac,
                                finite_window_slope=slope,threshold_above_static='' if kind=='ridge' else float(kind)>fstat))
    out_csv('dynamics_window_slopes.csv',summary)


def atlas(rows,labels,name):
    fig,ax=plt.subplots(len(rows),5,figsize=(14,2.0*len(rows)+1.5),sharex=True,sharey=True,
                        constrained_layout=True,squeeze=False)
    titles=['raw $F$','$F_d$','signed $G$','$|G|$','$F(s)-F(0)$']
    for i,(row,label) in enumerate(zip(rows,labels)):
        s,x,f,q=read(row)
        dist=np.arange(-30,31)
        fi=f[:,dist%len(x)]
        g=fi-q*q
        for j,data in enumerate([fi,np.full_like(fi,q*q),g,abs(g),fi-fi[s==0][0]]):
            if j in (0,1):
                cmap='viridis'
                # One common absolute scale, with zero shown for rotated controls.
                lim=(-.04,1.)
            elif j==3:
                cmap='magma'; lim=(0,.07)
            else:
                cmap='RdBu_r'; lim=(-.07,.07)
            im=ax[i,j].pcolormesh(dist,s,data,shading='nearest',cmap=cmap,vmin=lim[0],vmax=lim[1],
                                 rasterized=True)
            if i==0: ax[i,j].set_title(titles[j])
            if i==len(rows)-1:
                ax[i,j].set_xlabel('tangential $y$')
                fig.colorbar(im,ax=ax[:,j],location='bottom',shrink=.86,aspect=18)
        ax[i,0].set_ylabel(label+'\nmodular $s$')
    fig.suptitle('Fixed source at left cut, orbital 1 parity · positive $y$ to the right',fontsize=14)
    save(fig,name)


def plot_probes(manifest):
    fig,axes=plt.subplots(2,4,sharex=True,sharey=True,figsize=(12.5,5.9),constrained_layout=True)
    rows=select(manifest,group='main',model='m1')
    for row,ax in zip(rows,axes.flat):
        s,x,f,q=read(row); d=np.arange(-25,26)
        im=ax.pcolormesh(d,s,(f-q*q)[:,d%len(x)],vmin=-.072,vmax=.072,cmap='RdBu_r',rasterized=True)
        ax.set_title(f"{row['probe'].replace('_',' ')} · layer {row['depth']}"+f"\n$F_d={float(q*q):.3g}$")
        ax.set_xlabel('tangential $y$')
    for ax in axes[:,0]:ax.set_ylabel('modular $s$')
    fig.colorbar(im,ax=axes,label='signed connected OTOC')
    fig.suptitle('$m=-1$ · fixed source · layer 0 is the left cut, layer 9 the right cut')
    save(fig,'probes')


def plot_spectra():
    fig,axes=plt.subplots(2,3,sharex=True,sharey=True,figsize=(11,6),constrained_layout=True)
    for (name,label),ax in zip(MODELS.items(),axes.flat):
        a=np.load(DATA/'dynamics_maps'/f'spec_{name}_p0.npz')
        h=a['h']; k=(a['ky']+np.pi)%(2*np.pi)-np.pi
        ky=np.broadcast_to(k[:,None],h.shape)
        total=a['left']+a['right']
        valid=(abs(h)<=7)&(total>.2)
        p=(a['right']-a['left'])/np.maximum(total,1e-30)
        ax.scatter(ky[~valid],h[~valid],s=1,color='#bbbbbb',rasterized=True)
        im=ax.scatter(ky[valid],h[valid],c=p[valid],s=3,vmin=-1,vmax=1,cmap='coolwarm',rasterized=True)
        ax.axhline(0,c='gray',lw=.6)
        ax.set_title(label);ax.set_xlabel('$k_y$');ax.set_ylim(-7,7)
        if name=='atomic':ax.text(0,1,'all modes deterministic',ha='center',fontsize=9)
    for ax in axes[:,0]:ax.set_ylabel('modular energy $h$')
    fig.colorbar(im,ax=axes,label='outer-layer polarization (+ right, − left)')
    fig.suptitle('Cylinder spectrum · $W=10$, $L_y=256$')
    save(fig,'spectrum')


def plot_front(manifest):
    fig,ax=plt.subplots(1,3,figsize=(13,4.2),constrained_layout=True)
    row=select(manifest,group='late',ny='4096')[0]
    s,x,f,q=read(row); g=abs(f-q*q)
    side=(x<0)&(-x<len(x)//4); r=-x[side]
    z=g[:,side]; peak=np.argmax(z,axis=1)
    for d in DELTAS:
        rad=np.max(np.where(z>=d,r,-1),axis=1)
        ax[0].plot(s,np.where(rad>=0,rad,np.nan),'.-',label=f'{d:g}')
    ax[0].plot(s,r[peak],lw=.9,c='k',ls='--',label='ridge')
    ax[0].legend(title='absolute threshold',fontsize=8,ncol=2)
    ax[0].set(xlabel='modular $s$',ylabel='distance along $-y$',title='Fixed-source crossings')
    for n in (1024,2048,4096,8192):
        row=select(manifest,group='late',ny=n)[0]
        ts,xx,fs,qs=read(row)
        ind=(xx<0)&(xx>=-n//4)
        zz=abs(fs[:,ind]-qs*qs).max(axis=1)
        ok=(ts>0)&(ts*1.15<n//4)
        ax[1].loglog(ts[ok],zz[ok],'.-',ms=3,label=f'$L_y={n}$')
    for d in DELTAS:ax[1].axhline(d,color='gray',lw=.6,ls=':')
    ax[1].legend(fontsize=8)
    ax[1].set(xlabel='modular $s$',ylabel='peak $|G|$ on $-y$',title='Loss of fixed-threshold crossings')
    for t in (16,32,64,128,256,512):
        i=np.flatnonzero(s==t)[0]
        ax[2].plot(r/t,z[i],lw=.8,label=f'{t}')
    ax[2].set(xlim=(.75,1.65),xlabel='$r/s$ along $-y$',ylabel='$|G|$',title='Packet shape and amplitude')
    ax[2].legend(title='modular $s$',fontsize=8,ncol=2)
    fig.suptitle('$m=-1$ · orbital 1 · left cut · source fixed at $y=0$, $s>0$')
    save(fig,'fronts')


def plot_trunc():
    rows=[a for a in records('dynamics_truncations.csv') if a['model']=='m1' and a['noise']=='0.0'
          and a['cutoff']=='1e-11' and a['distance']=='-3']
    fig,ax=plt.subplots(1,3,figsize=(12,4),constrained_layout=True)
    for t in (.05,.25,1.,4.):
        sub=[a for a in rows if float(a['s'])==t]
        col=plt.get_cmap('viridis')(np.log1p(t)/np.log(5)*.85)
        ell=[int(a['ell']) for a in sub]
        E=np.array([float(a['E']) for a in sub])
        bound=np.array([float(a['bound']) for a in sub])
        fd=np.array([abs(float(a['F'])-float(a['F_loc'])) for a in sub])
        ax[0].semilogy(ell,E,'o-',c=col,ms=3,label=str(t))
        ax[0].semilogy(ell,bound,'--',c=col)
        ax[1].semilogy(ell,E/bound,'o-',c=col,ms=3)
        ax[2].semilogy(ell,fd/(2*E),'o-',c=col,ms=3)
    for a in ax:
        a.grid(alpha=.2);a.set_xlabel('graph buffer width $\\ell$')
    ax[0].legend(title='modular $s$',fontsize=8)
    ax[0].set(ylabel='weighted error / upper bound',title='Measured $E$ (solid), bound (dashed)')
    ax[1].set(ylabel='$E$/Theorem 3 bound',title='Direct measured-CMI comparison')
    ax[2].set(ylabel='$|F-F_{loc}|/(2E)$',title='Fixed-source target at $y=-3$')
    fig.suptitle('Left-cut orbital 1 · $m=-1$ · $W=6$, $L_y=32$')
    save(fig,'truncation')


def plot_depth():
    envs=records('dynamics_purification.csv')
    depth=records('dynamics_depth.csv')
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for name,p,n,label in [('m1',0.,4096,'$m=-1$, pure parent'),
                           ('m1',.01,256,'$m=-1$, $p=0.01$'),
                           ('p3',0.,256,'$m=+3$, pure parent')]:
        sub=[v for v in envs if v['model']==name and float(v['noise'])==p and int(v['Ly'])==n]
        g=[int(v['g']) for v in sub]
        axes[0].semilogy(g,[float(v['monotone_chi']) for v in sub],'.-',label=label)
    axes[0].set(xlabel='minimum distance $g$',ylabel='uniform static upper bound',
                title='Orbital 1 parity target')
    axes[0].legend(fontsize=8)
    for ep in (.0001,.0005,.001,.005):
        sub=[v for v in depth if v['model']=='m1' and int(v['Ly'])==4096 and float(v['epsilon'])==ep]
        axes[1].plot([float(v['s']) for v in sub],[int(v['depth_at_least']) for v in sub],
                     '.-',label=f'{ep:g}',ms=3)
    axes[1].set(xlabel='positive modular time $s$',ylabel='certified minimum depth',
                title='Nearest-neighbor circuits, $m=-1$')
    axes[1].legend(title='operator-norm tolerance',fontsize=8)
    fig.suptitle('Static correction and finite-cylinder regulated depth witness')
    save(fig,'depth')


def main():
    FIG.mkdir(exist_ok=True)
    if (DATA/'dynamics_depth.csv').exists():
        plot_depth()
    manifest=records('dynamics_manifest.csv')
    analyze(manifest)
    atlas([select(manifest,group='main',model=k,depth=0,probe='orb1')[0] for k in MODELS],
          list(MODELS.values()),'contours')
    noise=select(manifest,group='noise')
    atlas(noise,[f"$p={float(a['noise']):g}$" for a in noise],'noise')
    plot_probes(manifest);plot_spectra();plot_front(manifest);plot_trunc()


if __name__=='__main__':
    main()
