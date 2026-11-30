"""Produce the parameter index and optimized finite-grid cone comparisons."""
from pathlib import Path
from collections import defaultdict
import csv
import numpy as np
from chiral_modular.dynamics import theorem3

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
ALIASES={'m-1':'m1','m+1':'p1','m+3':'p3','reflected':'rev','aniso':'aniso','atomic':'atomic'}


def read(stem):
    with (DATA/f'{stem}.csv').open() as f:
        return list(csv.DictReader(f))


def write(stem,rows):
    with (DATA/f'{stem}.csv').open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def cone_table():
    chi={(r['model'],float(r['noise']),int(r['g'])):float(r['monotone_chi']) for r in read('dynamics_purification')
         if (r['W'],r['Ly'],r['Lx'])==('6','32','24')}
    if not chi:
        raise ValueError("Run the purification envelope on the matching W6 cylinder first")
    anchored={ALIASES.get(r['model'],r['model']):float(r['xi']) for r in read('static_envelopes')}
    groups=defaultdict(list)
    for r in read('dynamics_truncations'):
        if float(r['cutoff'])==1e-11 and int(r['ell'])<abs(int(r['distance'])):
            groups[(r['model'],float(r['noise']),float(r['s']),int(r['distance']))].append(r)
    anchor=2*np.log(4); grid_xi={}
    for (model,p,_,_),rows in groups.items():
        for r in rows:
            eta=max(0.,float(r['eta']))+1e-9
            ell=int(r['ell'])
            xi=ell/np.log(anchor/eta) if ell else 0
            key=model,p
            old_grid=anchored.get(model,0.) if p==0 else 0.
            grid_xi[key]=max(grid_xi.get(key,0),old_grid,xi)
    out=[]
    for (model,p,s,x),rows in groups.items():
        results=[]
        for a in rows:
            ell=int(a['ell'])
            correction=chi[model,p,abs(x)-ell]
            direct=theorem3(max(0.,float(a['eta']))+1e-9,s)
            fit=theorem3(anchor*np.exp(-ell/grid_xi[model,p]),s)
            err=np.sqrt(max(0.,float(a['E2_raw']))+1e-12)
            results.append((ell,4*err+correction,4*direct+correction,4*fit+correction))
        row=dict(model=model,p=p,lx=24,ly=32,W=6,s=s,x=x,abs_G=abs(float(rows[0]['G'])),
                 finite_grid_xi=grid_xi[model,p],envelope_prefactor=anchor)
        for j,name in enumerate(('measured_E','measured_CMI','grid_exponential'),start=1):
            best=min(results,key=lambda a:a[j]);row[name]=best[j];row[name+'_ell']=best[0]
        out.append(row)
    write('optimized_cones',out)


def summary():
    lengths=read('static_lengths')+read('additional_static/static_lengths')
    disks=read('disk')+read('disk_noise')
    manifest=read('dynamics_manifest')
    normal=read('dynamics_truncations')
    extras=read('mass_truncations')
    grid_bound=read('static_envelopes')+read('additional_static/static_envelopes')
    certs=read('dynamics_depth')
    rows=[]
    for (name,p) in dict.fromkeys((a['model'],float(a['p'])) for a in disks):
        z=[a for a in disks if a['model']==name and float(a['p'])==p and a['mask']=='circle' and a['L']=='48' and float(a['cutoff'])==1e-11]
        disk=max(z,key=lambda a:int(a['radius']))
        alias=ALIASES.get(name,name)
        maps=[a for a in manifest if a['model']==alias and float(a['noise'])==p and a['depth']=='0' and
              a['probe']=='orb1' and a['group'] in ('main','noise')]
        if maps:
            dat=DATA/'dynamics_maps'/maps[0]['file']
        else:
            dat=DATA/'mass_maps'/f'{name}.npz'
        with np.load(dat) as a:
            x=a['x']; s=a['s']; g=(a['F']-float(a['Q'])**2)[np.argmin(abs(s-4))]
            pk=[]
            for direction in (-1,1):
                loc=np.flatnonzero((direction*x>0)&(direction*x<=64))
                i=loc[np.argmax(abs(g[loc]))]
                pk.append((x[i],abs(g[i])))
        row=dict(model=name,p=p,parent_chern=disk['parent_chern'],parent_gap=disk['parent_gap'],
                 L_disk=48,r_disk=disk['radius'],J=disk['J'],J_swapped_test='radius 4; see disk tables',
                 static_dense_LxLyW='',static_tail_LxLyW='',otoc_LxLyW='32x256/W10',
                 truncation_LxLyW='24x32/W6',bulk_MI_xi='',bulk_CMI_xi='',edge_MI_xi='',edge_CMI_short_xi='',
                 edge_CMI_asymptotic='unresolved',vB_minus='no resolved asymptotic fixed-threshold front',
                 vB_plus='no resolved asymptotic fixed-threshold front',
                 s4_negative_peak=pk[0][1],s4_negative_y=pk[0][0],s4_positive_peak=pk[1][1],s4_positive_y=pk[1][0],
                 max_E_over_T3='',finite_grid_2pi_xi='',regulated_depth_witness='',precision='',interpretation='')
        if p==0:
            dense=[r for stem in ('static_profiles','additional_static/static_profiles') for r in read(stem) if r['model']==name]
            tails=[r for stem in ('static_tail','static_tail_wide','static_tail_extra') for r in read(stem) if r['model']==name]
            def sizes(rr):
                return ' | '.join(f'{a}x{b}/W{c}' for a,b,c in sorted({tuple(map(int,(r['Lx'],r['Ly'],r['W']))) for r in rr}))
            row['static_dense_LxLyW']=sizes(dense);row['static_tail_LxLyW']=sizes(tails) or 'not run'
            for col,region,typ in [('bulk_MI_xi','parent','mi'),('bulk_CMI_xi','parent','cmi'),('edge_MI_xi','edge','mi'),('edge_CMI_short_xi','edge','cmi')]:
                rr=[a for a in lengths if a['model']==name and a['location']==region and a['core']=='1' and a['quantity']==typ]
                if rr:
                    a=max(rr,key=lambda r:int(r['Lx']))
                    row[col]=f"{float(a['xi']):.4g} [{float(a['min_window_xi']):.4g},{float(a['max_window_xi']):.4g}] ell={a['ell_min']}-{a['ell_max']}"
                else:
                    row[col]='zero profile' if name=='atomic' else 'unresolved'
            for a in grid_bound:
                if a['model']==name:
                    row['finite_grid_2pi_xi']=a['nominal_slope']
        else:
            for k in ('bulk_MI_xi','bulk_CMI_xi','edge_MI_xi','edge_CMI_short_xi'):
                row[k]='not fitted'
            row['edge_CMI_asymptotic']='exponential bound proved for fixed p; length not determined'
            row['static_dense_LxLyW']='16x24/W6';row['static_tail_LxLyW']='not run'
        if name=='m-1' and p==0:
            row['otoc_LxLyW']='32x32--8192/W10; W6 and W16 controls, see manifest'
        tr=[r for r in normal+extras if r['model']==alias and float(r['noise'])==p and float(r['cutoff'])==1e-11 and float(r['bound'])>1e-10 and float(r['s'])!=0]
        row['max_E_over_T3']=max((float(r['E'])/float(r['bound']) for r in tr),default='zero/roundoff')
        cc=[a for a in certs if a['model']==alias and float(a['noise'])==p and float(a['epsilon'])==.001]
        if cc:
            witness=max(cc,key=lambda a:int(a['depth_at_least']))
            row['regulated_depth_witness']=(f"D>={witness['depth_at_least']}, eps=.001, s={witness['s']}, "
                f"Ly={witness['Ly']}, y={witness['y']}; finite grid")
        else:
            row['regulated_depth_witness']='not run'
        row['precision']='60-digit benchmark on small m=-1 cylinder; cutoff sweep on primary models' if name=='m-1' and p==0 else (
            'faithful, occupations in [p/2,1-p/2]' if p else 'see precision and disk manifests; single cutoff on ancillary masses')
        row['interpretation']='direction and amplitude are probe-specific; sampled s=4 peaks only'
        if name=='atomic' or p==1:
            row.update(edge_CMI_asymptotic='identically zero',vB_minus='no disjoint signal',vB_plus='no disjoint signal',
                       interpretation='exact product control',max_E_over_T3='zero/roundoff',s4_negative_y='none',s4_positive_y='none')
        if not row['finite_grid_2pi_xi']:row['finite_grid_2pi_xi']='not fitted'
        rows.append(row)
    write('parameter_summary',rows)


if __name__=='__main__':
    cone_table()
    summary()
