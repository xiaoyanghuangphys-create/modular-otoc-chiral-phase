"""Draw the partition definitions and information profiles from retained CSVs."""
from pathlib import Path
import csv
import os
os.environ.setdefault('MPLCONFIGDIR',str(Path(os.environ.get('TMPDIR','/tmp'))/'chiral-markov-mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / 'figures'
MASSES = [-1.5,-1.,-.5,2.5,3.]
COLORS = dict(zip(MASSES,['#146086','#d06421','#16795d','#804480','#626367']))


def rows(name):
    with (HERE/'data'/name).open() as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'{name}.{ext}',dpi=175,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def partitions():
    fig,axs = plt.subplots(1,4,figsize=(11,3.4),layout='constrained')
    xx,yy=np.meshgrid(np.arange(-8,9),np.arange(-8,9),indexing='ij')
    palette=['#eeeae4','#89b8b2','#eba957','#79353e']
    cases=[('Fixed strip', (xx>=0)&(xx<4), (0,0),5),
           ('Wide strip / half-plane', xx>=0,(0,0),4),
           ('Complete parent shield',np.ones_like(xx,bool),(0,0),4),
           ('Digitized disk',xx**2+yy**2<=36,(6,0),4)]
    for ax,(title,keep,(x,y),ell) in zip(axs,cases):
        d=abs(xx-x)+abs(yy-y)
        image=np.where(keep,np.where(d==0,3,np.where(d<=ell,2,1)),0)
        ax.imshow(image.T,origin='lower',extent=(-8.5,8.5,-8.5,8.5),cmap=ListedColormap(palette),vmin=0,vmax=3,interpolation='nearest')
        ax.set_title(title,fontsize=10.8)
        ax.set_xticks([-8,0,8]); ax.set_yticks([-8,0,8]); ax.set_xlabel('normal coordinate $x$')
    axs[0].set_ylabel('tangential coordinate $y$')
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(palette,['traced out','whole exterior C','buffer B','core A'])],loc='outside lower center',ncol=4,frameon=False)
    save(fig,'partition_geometries')


def profiles():
    wide=rows('matched_mi.csv')
    fixed=rows('exterior_mi.csv')
    geom=rows('geometry_controls.csv')
    disk=rows('disk_buffer.csv')
    fig,axs=plt.subplots(2,2,figsize=(9.5,6.8),layout='constrained')
    def curve(ax,group,field='mi_k2',**kwargs):
        group=sorted(group,key=lambda r:int(r['ell']))
        ax.semilogy([int(r['ell']) for r in group],[float(r[field]) for r in group],**kwargs)
    for m in MASSES:
        style=dict(color=COLORS[m],marker='o',markersize=3,linewidth=1.2)
        filter_m=lambda data:[r for r in data if float(r['m'])==m]
        curve(axs[0,0],[r for r in filter_m(wide) if r['full_pure_parent']=='False'],label=f'{m:g}',**style)
        curve(axs[0,1],[r for r in filter_m(wide) if r['full_pure_parent']=='True'],**style)
        curve(axs[1,0],[r for r in filter_m(fixed) if r['W']=='8' and int(r['ell'])<=40],**style)
    for species,marker in [('edge','o'),('depth1','x'),('interior','^'),('pair','s'),('bent','d')]:
        curve(axs[1,1],[r for r in geom if float(r['m'])==-1.5 and r['location']==species],'cmi',label=species,marker=marker,markersize=3)
    axs[0,0].legend(title='mass',ncol=3,fontsize=8,frameon=False)
    axs[1,1].legend(ncol=2,fontsize=8,frameon=False)
    for ax,title in zip(axs.flat,['Wide strip MI · W = 64','Pure parent MI · 96 × 144','Fixed strip MI · W = 8','Core shapes and depths · CMI, m = −1.5']):
        ax.grid(alpha=.19);ax.set_title(title,fontsize=11);ax.set_xlabel('buffer radius');ax.set_ylabel('nats')
    save(fig,'mi_geometry')
    fig,axs=plt.subplots(1,2,figsize=(9.5,3.3),layout='constrained')
    for ax,dep in zip(axs,(0,1)):
        for m in MASSES[:4]:
            for rad in (5,8,10):
                group=[r for r in disk if int(r['depth'])==dep and float(r['m'])==m and int(r['radius'])==rad]
                curve(ax,group,'cmi',color=COLORS[m],ls={5:':',8:'--',10:'-'}[rad],label=f'{m:g}' if rad==10 else None)
        ax.set_title(f'Disk CMI · core depth {dep}');ax.set_xlabel('buffer radius');ax.set_ylabel('nats');ax.grid(alpha=.2)
    axs[0].legend(ncol=2,frameon=False,title='mass')
    axs[1].text(.03,.04,'disk radius  5 ···   8 --   10 —',transform=axs[1].transAxes,fontsize=9)
    save(fig,'disk_buffer')


if __name__ == '__main__':
    partitions()
    profiles()
