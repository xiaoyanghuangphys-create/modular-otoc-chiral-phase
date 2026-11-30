"""Plot the matched maps, extract finite-window speeds, and visualize the filter bound."""
import argparse
import csv
import os
from pathlib import Path

for variable in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[variable] = '1'
os.environ.setdefault('MPLCONFIGDIR', '/tmp/modular_otoc_followup_mpl')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from dynamics_candidate import HERE, MODELS, Cylinder, projector_k, write_table
from chiral_modular.dynamics import entanglement_energy

LABELS={'candidate': 'Chiral, m = −1.5','reference':'Chiral, m = −1','simple_zero':'Chiral, m = −0.5',
        'reflected':'Reflected, m = −1.5','trivial':'Trivial, m = 2.5','deformed':'Deformed, m = −1.5'}

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(fig, directory, name):
    fig.savefig(directory/(name+'.png'),dpi=175,bbox_inches='tight')
    fig.savefig(directory/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)


def boundary_dispersion(dest):
    rows=[]
    for name in ['candidate','reference','simple_zero','reflected','deformed']:
        m,opts=MODELS[name]
        c=Cylinder(projector_k(64,1024,m,**opts),24)
        for i in [1,2,4,8]:
            pair=c.e.shape[0]-i
            signed=[]
            for k in (i,pair):
                h=entanglement_energy(c.e[k],1e-11)
                inner=np.argsort(abs(h))[:2]
                weight=np.sum(abs(c.v[k,:2,:])**2,axis=0)
                j=inner[np.argmax(weight[inner])]
                signed.append((h[j],weight[j]))
            slope=(signed[0][0]-signed[1][0])/(2*c.k[i])
            rows.append(dict(model=name,mass=m,Lx=64,Ly=1024,W=24,dk=c.k[i],h_plus=signed[0][0],
                             h_minus=signed[1][0],weight_plus=signed[0][1],weight_minus=signed[1][1],
                             centered_dh_dk=slope,fixed_source_velocity=-slope))
    write_table(dest/'dynamics_band_velocities.csv',rows)


def dynamics_figures(data, figures):
    maps=read(data/'dynamics_maps.csv'); fronts=read(data/'dynamics_fronts.csv')
    fig,axes=plt.subplots(2,3,figsize=(10,5.3),sharex=True,sharey=True,layout='constrained')
    for ax,name in zip(axes.flat,['candidate','reference','simple_zero','reflected','deformed','trivial']):
        row=next(r for r in maps if r['series']=='map' and r['model']==name and r['depth']=='0'
                 and r['probe']=='orb1' and float(r['cutoff'])==1e-11)
        with np.load(data/'dynamics_arrays'/row['file']) as z:
            region=np.flatnonzero(abs(z['y'])<=36)
            region=region[np.argsort(z['y'][region])]
            g=z['F'][:,region]-z['Q']**2
            artist=ax.pcolormesh(z['s'],z['y'][region],g.T,shading='nearest',cmap='RdBu_r',vmin=-.04,vmax=.04,
                                 rasterized=True)
        ax.set_title(LABELS[name]);ax.axhline(0,color='#777',lw=.4,alpha=.45)
    for ax in axes[1]: ax.set_xlabel('Modular time s')
    for ax in axes[:,0]: ax.set_ylabel('Target displacement y')
    fig.colorbar(artist,ax=axes,pad=.015,shrink=.82,label='Signed connected G',extend='both')
    save(fig,figures,'dynamics_maps')
    fig,axes=plt.subplots(1,3,figsize=(11,3.3),layout='constrained')
    disks=read(data/'dynamics_disk.csv')
    for name,color,marker in [('candidate','#274b79','o'),('reference','#9c3b30','s'),('simple_zero','#bf832b','^'),
                              ('trivial','#517969','D')]:
        points={int(r['radius']):abs(float(r['J'])-np.pi*float(r['chern'])/3) for r in disks
                if r['model']==name and float(r['cutoff'])==1e-11 and r['Lx']=='48'}
        axes[0].semilogy(list(points),list(points.values()),marker=marker,color=color,ms=4,label=LABELS[name])
    axes[0].set(xlabel='Disk radius',ylabel='|J − π C / 3|',title='Disk commutator')
    axes[0].legend(fontsize=7,frameon=False)
    use=[r for r in fronts if r['file']=='late_candidate_X64_W10_Y4096_d0_orb1_e1e-11.npz'
         and r['direction']=='-1' and float(r['s'])>0]
    s=np.array([float(r['s']) for r in use]);y=np.array([float(r['peak_y']) for r in use])
    peaks=abs(np.array([float(r['peak_G']) for r in use]))
    axes[1].plot(s,-y,c='k',label='Absolute ridge distance')
    for key,marker in [('0.005','o'),('0.01','s'),('0.02','^')]:
        radii=np.array([float(r['G_'+key+'_radius'] or 'nan') for r in use])
        axes[1].plot(s,radii,marker,ms=3.5,fillstyle='none',label='|G| ≥ '+key)
    axes[1].set(xlabel='Modular time s',ylabel='Distance along −y',title='Ridge and last crossings')
    axes[1].legend(fontsize=7,frameon=False)
    axes[2].loglog(s,peaks,'.-',color='#274b79',label='Peak |G|')
    for val in [.005,.01,.02,.04]:
        axes[2].axhline(val,c='#a76b45',lw=.6,ls='--')
    axes[2].set(xlabel='Modular time s',ylabel='Peak |G|',title='Ridge amplitude')
    for ax in axes: ax.grid(alpha=.2,lw=.5)
    save(fig,figures,'dynamics_convergence')
    slopes=[]
    for lo,hi in [(4,12),(16,64),(64,256),(128,768),(256,768)]:
        sel=(s>=lo)&(s<=hi)
        slope,inter=np.polyfit(s[sel],y[sel],1)
        exponent,logscale=np.polyfit(np.log(s[sel]),np.log(peaks[sel]),1)
        slopes.append(dict(file=use[0]['file'],s_min=lo,s_max=hi,n=sum(sel),ridge_slope=slope,intercept=inter,
                           max_ridge_residual=max(abs(s[sel]*slope+inter-y[sel])),peak_loglog_slope=exponent,
                           peak_log_intercept=logscale))
    write_table(data/'dynamics_ridge_windows.csv',slopes)


def obstruction_figure(data,figures):
    checks=read(data/'obstruction_checks.csv'); slices=read(data/'obstruction_slices.csv')
    fig,axes=plt.subplots(1,2,figsize=(8.5,3.3),layout='constrained')
    for m,col,lab in [(-1.,'#8a4055','m = −1'),(-.5,'#315f8d','m = −0.5')]:
        rr=[r for r in checks if float(r['m'])==m and int(r['W'])==2]
        ell=[int(r['ell']) for r in rr]
        axes[0].semilogy(ell,[float(r['CMI_resolvent']) for r in rr],'o-',color=col,label=lab+'  CMI',ms=3)
        axes[0].semilogy(ell,[float(r['sum_lower']) for r in rr],'s--',color=col,label=lab+'  lower',ms=3)
        rr=[r for r in slices if float(r['m'])==m and int(r['W'])==2 and int(r['Lx'])==192]
        axes[1].loglog([float(r['offset']) for r in rr],[float(r['lam_min']) for r in rr],'o-',color=col,label=lab,ms=4)
    axes[0].set(xlabel='Graph buffer radius',ylabel='CMI or squared filter norm',title='Two-cell strip, 48 × 48 parent')
    axes[1].set(xlabel='Momentum offset |q|',ylabel='Smallest covariance eigenvalue',title='Approach to exceptional slice')
    for ax in axes: ax.legend(frameon=False,fontsize=8);ax.grid(alpha=.2,lw=.5)
    save(fig,figures,'obstruction_checks')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=HERE/'data')
    ap.add_argument('--figures',type=Path,default=HERE/'figures')
    args=ap.parse_args()
    args.figures.mkdir(exist_ok=True,parents=True)
    boundary_dispersion(args.data)
    dynamics_figures(args.data,args.figures)
    obstruction_figure(args.data,args.figures)
