"""Rebuild strip-spectrum figures from the archived probability factors and overlaps."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
FIG = ROOT / 'figures'
MODELS = ['m-1.5', 'm-1', 'm-0.5', 'm2.5', 'm3', 'm-1.5_ax0.7', 'm-1.5_ax1.1']
COLOR = ['#17678a','#c64d32','#4f8e51','#8e64a5','#ae8231','#00898d','#9b466d']
LABELS = [r'$-1.5$',r'$-1$',r'$-0.5$',r'$2.5$',r'$3$',r'$-1.5,\ a_x=0.7$',r'$-1.5,\ a_x=1.1$']


def load_csv(name):
    with (DATA / name).open() as input_file:
        return list(csv.DictReader(input_file))


def save(fig, stem):
    fig.savefig(FIG / (stem + '.png'), dpi=180, bbox_inches='tight')
    plt.close(fig)


def main():
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':9, 'axes.spines.top':False, 'axes.spines.right':False})
    margins = load_csv('spectral_margins.csv')
    atlas = np.load(DATA / 'spectral_atlas.npz')
    cdf = load_csv('spectral_core_cdf.csv')
    fig = plt.figure(figsize=(10.5,6.1),layout='constrained')
    grid = fig.add_gridspec(2,2,height_ratios=[2.5,1.4])
    axs = [fig.add_subplot(grid[0,j]) for j in range(2)]
    for ax, field in zip(axs, ['particle_double_Nx','hole_double_Nx']):
        for name, color, label in zip(MODELS,COLOR,LABELS):
            rows = [r for r in margins if r['model']==name and r['status']=='resolved sample']
            ax.plot([int(r['W']) for r in rows],[float(r[field]) for r in rows],
                    marker='o', ms=3, color=color, label=label)
        ax.set(yscale='log',xlabel='Strip width W',xticks=[1,2,4,6,8,10,12],xlim=(.6,12.4))
        ax.grid(alpha=.2,which='major')
    axs[0].set(ylabel='Minimum probability',title='Occupied factor')
    axs[1].set(title='Empty factor')
    axs[1].legend(ncol=2,title='Mass, deformation',fontsize=8)
    status_ax = fig.add_subplot(grid[1,:])
    sw=[1,2,4,6,8,10,12,16,24,32,44,64]
    symbols={'resolved sample':('o','#366d81'),'exact zero':('x','#b0422f'),'unresolved':('s','#999999')}
    for status,(mark,cl) in symbols.items():
        xx=[];yy=[]
        for j,name in enumerate(MODELS):
            for r in margins:
                if r['model']==name and r['status']==status:
                    xx.append(sw.index(int(r['W'])));yy.append(j)
        status_ax.scatter(xx,yy,label=status,marker=mark,color=cl,s=16)
    status_ax.set(xlim=(-.5,len(sw)+2),xticks=range(len(sw)),xticklabels=sw,yticks=range(len(MODELS)),yticklabels=LABELS,
                  xlabel='Strip width W (all scans)',ylim=(len(MODELS)-.45,-.55))
    status_ax.tick_params(axis='both',labelsize=8)
    status_ax.legend(loc='center right',fontsize=7)
    save(fig,'spectral_margins')
    chosen = ['m-1.5','m-1','m-0.5','m2.5','m-1.5_ax0.7','m-1.5_ax1.1']
    fig, axs = plt.subplots(2,3,figsize=(11.2,6.1),sharex=True,sharey=True,layout='constrained')
    for ax, name in zip(axs.flat,chosen):
        gid = name + '_W4'
        ky = atlas[gid+'_ky']; p=atlas[gid+'_p']
        row=next(r for r in margins if r['model']==name and r['W']=='4')
        roots=[float(k) for k in row['special_ky'].split('|') if k]
        special=np.zeros(len(ky),dtype=bool)
        for k in roots:
            special |= np.isclose(abs(ky),k,atol=1e-10)
            for node in sorted(set([k,-k])): ax.axvline(node/np.pi,lw=.8,ls='--',c='#b84c3d')
        for j,cl in enumerate(['#007486','#c6771e','#7b5aa1']):
            for s,marker in enumerate(['o','+']):
                mask=(~special)&(p[:,s,j]>float(row['prob_floor']))
                ax.scatter(ky[mask]/np.pi,p[mask,s,j],c=cl,s=8 if s==0 else 19,marker=marker,
                           linewidths=.65,facecolors='none' if s==0 else None)
        ax.set(title=LABELS[MODELS.index(name)],yscale='log',ylim=(1e-26,1),xticks=[-1,0,1])
        ax.grid(alpha=.15)
    for ax in axs[-1]: ax.set_xlabel(r'$k_y/\pi$')
    for ax in axs[:,0]: ax.set_ylabel('Probability')
    fig.suptitle('W = 4    •    first three ranks (teal, ochre, purple)    •    ○ particle / + hole    •    dashed lines are exact zeros',fontsize=10)
    save(fig,'spectral_momentum')
    fig, axs = plt.subplots(2,3,figsize=(11.5,6.4),sharex=True,sharey=True,layout='constrained')
    for ax, name in zip(axs.flat,chosen):
        gid=name+'_W16'; ky=atlas[gid+'_ky']; p=atlas[gid+'_p']; wt=atlas[gid+'_weights']
        # Match ascending occupied ranks to descending empty ranks. Near each endpoint
        # use the corresponding independently resolved eigenvectors.
        occ,hole=p[:,0,:],p[:,1,::-1]
        eps=np.log(hole/occ)
        polar=np.where(occ<.5,wt[:,0,0,:]-wt[:,0,-1,:],wt[:,1,0,::-1]-wt[:,1,-1,::-1])
        kgrid=np.broadcast_to(ky[:,None]/np.pi,occ.shape)
        mask=abs(eps)<9
        art=ax.scatter(kgrid[mask], eps[mask],c=polar[mask],s=6,cmap='coolwarm',norm=Normalize(-1,1))
        ax.axhline(0,c='.5',lw=.5);ax.set(title=LABELS[MODELS.index(name)],xticks=[-1,0,1],ylim=(-9,9))
    for ax in axs[-1]: ax.set_xlabel(r'$k_y/\pi$')
    for ax in axs[:,0]: ax.set_ylabel(r'$\varepsilon$')
    fig.colorbar(art,ax=axs.ravel().tolist(),label='Left minus right site weight',shrink=.75)
    fig.suptitle('Entanglement energies on W = 16',fontsize=12)
    save(fig,'spectral_flow')
    fig, axs=plt.subplots(1,2,figsize=(10,4),sharex=True,sharey=True,layout='constrained')
    for ax,depth in zip(axs,['0','8']):
        for name,cl,label in zip(MODELS,COLOR,LABELS):
            rows=[r for r in cdf if r['model']==name and r['W']=='16' and r['depth']==depth and r['twist']=='0.5']
            rows.sort(key=lambda r:float(r['threshold']))
            tr=[float(r['threshold']) for r in rows]
            ax.plot(tr,[float(r['particle_weight']) for r in rows],color=cl,marker='o',ms=3,label=label)
            ax.plot(tr,[float(r['hole_weight']) for r in rows],color=cl,ls=':',marker='+',ms=4)
        ax.set(xscale='log',yscale='log',xlabel=r'Threshold $\lambda$',title='Boundary site' if depth=='0' else 'Interior site, depth 8')
        ax.grid(alpha=.2)
    axs[0].set_ylabel(r'Local measure of $[0,\lambda]$')
    axs[1].legend(fontsize=7,ncol=2)
    fig.suptitle('W = 16, half-grid twist    •    particle (solid) and hole (dotted)',fontsize=11)
    save(fig,'spectral_core')

    # Additional atlas pages include every requested non-atomic model, including reflections.
    groups = [
        ['m-1.8','m-1.5','m-1.2','m-1','m-0.5'],
        ['m-1.1','m-1.02','m-0.98','m-0.9'],
        ['m2.2','m2.5','m2.8','m3'],
        ['m-1_ax0.7','m-1_ax1.1','m-1.5_ax0.7','m-1.5_ax1.1'],
        ['m-1.5_reflect','m-1_reflect','m-0.5_reflect']]
    for names, tag in zip(groups,['chiral','fine','trivial','deformed','reflected']):
        fig, axes=plt.subplots(len(names),4,figsize=(11.6,2*len(names)),layout='constrained')
        for row, name in zip(axes,names):
            scans=[r for r in margins if r['model']==name]
            ar,ap,ae,ac=row
            for idx,mark,cl in [(0,'o','#167085'),(1,'+','#a24e32')]:
                valid=[r for r in scans if r['status']=='resolved sample']
                ar.scatter([int(r['W']) for r in valid],
                           [float(r[['particle_double_Nx','hole_double_Nx'][idx]]) for r in valid],
                           color=cl,marker=mark,s=13)
            ar.set(yscale='log',ylim=(1e-26,1),xlim=(0,13),xticks=[1,4,8,12],ylabel=name)
            exact=[int(r['W']) for r in scans if r['status']=='exact zero']
            if exact:ar.text(.96,.18,'exact zero for W ≥ 2',transform=ar.transAxes,ha='right',color='#a74635',fontsize=7)
            gid=name+'_W4';ks=atlas[gid+'_ky'];prob=atlas[gid+'_p'];sr=next(r for r in scans if r['W']=='4')
            roots=[float(v) for v in sr['special_ky'].split('|') if v]
            incl=np.ones(len(ks),dtype=bool)
            for k in roots:
                incl &= ~np.isclose(abs(ks),k,atol=1e-10)
                for node in sorted(set([k,-k])): ap.axvline(node/np.pi,ls='--',lw=.6,c='#a74635')
            for rank,cl in enumerate(['#167085','#ca8c31','#755c91']):
                for sec,mark in [(0,'o'),(1,'+')]:
                    ok=incl & (prob[:,sec,rank]>float(sr['prob_floor']))
                    ap.scatter(ks[ok]/np.pi,prob[ok,sec,rank],marker=mark,s=5,color=cl,alpha=.7)
            ap.set(yscale='log',ylim=(1e-26,1),xticks=[-1,0,1])
            gid=name+'_W16';ks=atlas[gid+'_ky'];prob=atlas[gid+'_p'];wt=atlas[gid+'_weights']
            occ=prob[:,0];hole=prob[:,1,::-1]; eps=np.log(hole/occ)
            pol=np.where(occ<.5,wt[:,0,0,:]-wt[:,0,-1,:],wt[:,1,0,::-1]-wt[:,1,-1,::-1])
            ok=abs(eps)<9
            ae.scatter(np.broadcast_to(ks[:,None]/np.pi,eps.shape)[ok],eps[ok],c=pol[ok],vmin=-1,vmax=1,cmap='coolwarm',s=3)
            ae.axhline(0,c='.5',lw=.5);ae.set(ylim=(-9,9),xticks=[-1,0,1])
            for depth,cl in [('0','#167085'),('8','#c48632')]:
                vals=[r for r in cdf if r['model']==name and r['W']=='16' and r['depth']==depth and r['twist']=='0.5']
                for field,style,mark in [('particle_weight','-','o'),('hole_weight',':','+')]:
                    ac.plot([float(r['threshold']) for r in vals],[float(r[field]) for r in vals],ls=style,marker=mark,color=cl,ms=2)
            ac.set(xscale='log',yscale='log',ylim=(1e-13,1.7),xticks=[1e-24,1e-12,1e-3])
        for a,t in zip(axes[0],['Resolved minimum vs W','Three lowest ranks, W = 4','Entanglement energies, W = 16','Cumulative core weights, W = 16']):a.set_title(t,fontsize=9)
        for a,t in zip(axes[-1],['W','Tangential momentum / π','Tangential momentum / π','Probability threshold']):a.set_xlabel(t)
        save(fig,'spectral_atlas_'+tag)


if __name__=='__main__':
    main()
