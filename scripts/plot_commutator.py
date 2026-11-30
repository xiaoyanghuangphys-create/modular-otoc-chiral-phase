"""Replot the disk, geometry and noise figures from archived tables."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from chiral_modular.commutator import disk_regions

ROOT=Path(__file__).resolve().parents[1]
COLORS=['#006a72','#c26717','#714f8b','#bbc1c4','#252a34']


def rows(stem):
    with (ROOT/'data'/f'{stem}.csv').open() as f:
        return list(csv.DictReader(f))


def save(fig,stem):
    for ext in ('png','svg'):
        fig.savefig(ROOT/'figures'/f'{stem}.{ext}', dpi=175, bbox_inches='tight')
    plt.close(fig)


def geometry():
    fig,axes=plt.subplots(1,2,figsize=(8.3,3.4),layout='constrained')
    sites,tag=disk_regions(32,6)
    x,y=np.array(sites).T-16.5
    cmap=ListedColormap(COLORS[:3])
    a=axes[0]
    a.scatter(x,y,c=tag,cmap=cmap,marker='s',s=38,vmin=0,vmax=2)
    a.set(xlabel='Parent coordinate x',ylabel='Parent coordinate y',title='Disk with clockwise sectors',aspect='equal')
    a.legend(handles=[Patch(color=COLORS[i],label=n) for i,n in enumerate('ABC')],loc='upper left',ncol=3,fontsize=8)
    a.set_ylim(-6.5,8.6)
    a=axes[1]; x,y=np.meshgrid(np.arange(-2,9),np.arange(-7,8),indexing='ij')
    d=abs(x)+abs(y); mask=np.select([(x<0)|(x>=6),d==0,d<=3],[3,0,1],default=2)
    a.scatter(y.ravel(),x.ravel(),c=mask.ravel(),cmap=ListedColormap(COLORS[:4]),marker='s',s=40,vmin=0,vmax=3)
    a.axhline(-.5,ls='--',lw=1,color=COLORS[4]); a.axhline(5.5,ls='--',lw=1,color=COLORS[4])
    a.set(xlabel='Periodic tangent y',ylabel='Strip coordinate x',title='Buffered probe at the lower cut',aspect='equal')
    a.text(0,7.15,'Traced-out parent',ha='center',fontsize=8)
    a.set_ylim(-2.6,8.2)
    save(fig,'chirality_geometries')


def disk():
    d=rows('disk')
    fig,ax=plt.subplots(1,2,figsize=(8.2,3.4),layout='constrained')
    names=[('m-1','m = −1'),('m+1','m = +1'),('m+3','m = +3'),('aniso','deformed m = −1')]
    for i,(name,label) in enumerate(names):
        sel=[a for a in d if a['model']==name and a['L']=='48' and a['mask']=='circle' and a['cutoff']=='1e-11']
        r=[float(a['radius']) for a in sel]
        j=np.array([float(a['J']) for a in sel])
        ax[0].plot(r,j,marker='o',ms=3,color=COLORS[i],label=label)
        target=np.pi*int(sel[0]['parent_chern'])/3
        ax[1].semilogy(r,abs(j-target),marker='o',ms=3,color=COLORS[i],label=label)
    ax[0].axhline(np.pi/3,lw=.8,color='#333333',ls=':')
    ax[0].axhline(-np.pi/3,lw=.8,color='#333333',ls=':')
    ax[0].set(ylabel='Disk modular commutator J',xlabel='Disk radius',title='Oriented response')
    ax[0].legend(fontsize=8,loc='center right')
    ax[1].set(ylabel='Absolute deviation from πC/3',xlabel='Disk radius',title='Finite-radius convergence')
    save(fig,'disk_chirality')


def noise():
    fig,ax=plt.subplots(1,2,figsize=(8.2,3.4),layout='constrained')
    d=[r for r in rows('disk_noise') if r['radius']=='8']
    ax[0].plot([float(r['p']) for r in d],[float(r['J']) for r in d],'o-',color=COLORS[0],label='Disk J (radius 8)')
    ax[0].axhline(np.pi/3,lw=1,ls=':',color=COLORS[4],label='π/3')
    ax[0].set(xlabel='Noise probability p',ylabel='Disk modular commutator',title='Local Gaussian noise')
    ax[0].legend(fontsize=8)
    for L,W,marker in ((64,6,'o'),(128,10,'x')):
        d=[r for r in rows('noise_depth') if r['Ly']==str(L) and float(r['p'])==.05 and float(r['s'])==8 and -26<=int(r['x'])<=-1]
        ax[1].semilogy([-int(r['x']) for r in d],[float(r['commutator_lower']) for r in d],marker=marker,ls='-' if L==64 else 'none',ms=4,color=COLORS[0 if L==64 else 1],label=f'W = {W}, Lᵧ = {L}')
    ax[1].axhline(.04,lw=1,ls='--',color=COLORS[4],label='4ε = 0.04')
    ax[1].set(xlabel='Separation along −y',ylabel='Commutator norm on one-particle sector',title='Full-rank circuit test at s = 8')
    ax[1].legend(fontsize=8)
    save(fig,'noise_and_depth')


if __name__=='__main__':
    geometry()
    disk()
    noise()
