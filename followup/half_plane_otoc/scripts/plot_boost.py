"""Display boundary weights and the regular half-plane real-saddle crossover."""
import csv
from pathlib import Path
import os
import tempfile

os.environ.setdefault("MPLCONFIGDIR",str(Path(tempfile.gettempdir())/"halfplane-boost-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/'data'/name).open() as f:return list(csv.DictReader(f))
def draw():
    rows=read('direct_regular_branches.csv')
    b=[r for r in rows if r['extremum']=='minimum' and int(r['J'])>=0]
    cases=read('direct_regular_late.csv')
    j=np.array([int(r['J']) for r in b])
    fig,(a1,a2,a3)=plt.subplots(1,3,figsize=(10.8,3.6),constrained_layout=True)
    a1.plot(j,[-float(r['speed']) for r in b],'o-',color='#146d80')
    a1.set(xlabel='Positive-k boost index j',ylabel='Largest left-going speed',title='Higher bands travel faster')
    a2.semilogy(j,[float(r['core']) for r in b],'o-',color='#98620c')
    a2.set(xlabel='Positive-k boost index j',ylabel='Boundary spectral weight',title='Boundary overlap at that speed')
    for v,col in [(-4,'#146d80'),(-5,'#8d4056')]:
        d=[r for r in cases if int(r['v'])==v]
        t=np.array([int(r['s']) for r in d]);g=np.array([abs(float(r['G'])) for r in d])
        gsp=np.array([abs(float(r['G_stationary'])) for r in d])
        a3.loglog(t,g,'o-',color=col,label=f'v = {v}')
        a3.loglog(t,gsp,'x:',color=col,label=f'Saddles, {v}')
    a3.set(xlabel='Modular time s',ylabel='Pointwise |G|',title='Signed saddle sum approaches G')
    a3.legend(fontsize=8,frameon=False)
    for ax in (a1,a2,a3):ax.grid(alpha=.18)
    (ROOT/'figures').mkdir(exist_ok=True)
    fig.savefig(ROOT/'figures/direct_regular_boost.png',dpi=165)
    plt.close(fig)
if __name__=='__main__':draw()
