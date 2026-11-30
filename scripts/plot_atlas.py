"""All mass and noise settings of the lower-cut fixed-source orb1 scan."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize

ROOT=Path(__file__).resolve().parents[1]


def read(stem):
    return list(csv.DictReader((ROOT/'data'/f'{stem}.csv').open()))


def main():
    maps=[(a,ROOT/'data/dynamics_maps') for a in read('dynamics_manifest') if a['group'] in ('main','noise') and a['depth']=='0' and a['probe']=='orb1']
    maps.extend((a,ROOT/'data/mass_maps') for a in read('mass_maps'))
    with PdfPages(ROOT/'figures/parameter_atlas.pdf') as pdf:
        for a,path in maps:
            with np.load(path/a['file']) as d:
                t,x,f,q=d['s'],d['x'],d['F'],float(d['Q'])
            y=np.arange(-24,25); j=y%len(x)
            ix=np.flatnonzero(abs(t)<=8); t=t[ix]; f=f[ix]
            g=f-q*q; delta=f-f[np.argmin(abs(t))]
            fig,axes=plt.subplots(2,3,figsize=(11.6,7.65),layout='constrained')
            for ax,val,title,scale in zip(axes.flat,(f[:,j],np.full_like(f[:,j],q*q),
                    g[:,j],abs(g[:,j]),delta[:,j],g[:,(-y)%len(x)]),
                    ('Raw F','Disconnected Fd','Signed G','Absolute G','F(s,y) − F(0,y)','Signed G, moving source'),
                    ('raw','base','signed','mag','signed','signed')):
                if scale in ('raw','base'):
                    lo,hi=-1,1
                else:
                    hi=max(.005,abs(g[:,j]).max(),abs(delta[:,j]).max())
                    lo=0 if scale=='mag' else -hi
                art=ax.pcolormesh(y,t,val,cmap='viridis' if scale=='mag' else 'RdBu_r',
                                  norm=Normalize(lo,hi),shading='nearest',rasterized=True)
                ax.set(xlabel='Signed separation along +y',ylabel='Modular time s',title=title)
                fig.colorbar(art,ax=ax,shrink=.83)
            model_title={'rev':'m = −1, reflected tangent momentum','aniso':'m = −1, x hopping = 0.7',
                         'atomic':'Atomic product state'}.get(a['model'],f"m = {a['m']}")
            fig.suptitle(f"{model_title}   |   p = {a['noise']}   |   Fd = {q*q:.6g}\n"
                         f"Lower cut, orbital 1, fixed source except bottom right, W = {a['W']}, Lᵧ = {a['ny']}")
            pdf.savefig(fig)
            plt.close(fig)


if __name__=='__main__': main()
