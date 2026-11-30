"""Side-by-side CMI residuals, completeness and reproducible resource inventory."""
import os
for k in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[k]='1'
from pathlib import Path
import sys,json,tempfile,platform
import numpy as np
import scipy
import pandas as pd
from analyze_cmi import HERE,DATA,load
from run_cmi import run,grids
from cmi_resolvent import symbol,local_measure,strip_measure,transform,difference
from chiral_modular.models import take_cov
from chiral_modular.static import entropy

def direct(twist):
    lx,ly,w,r=12,18,4,3
    pk=symbol(lx,ly,-.5,twist=twist);kernel=np.fft.ifft2(pk,axes=(0,1))
    sites=[(x,y) for x in range(w) for y in range(-ly//2,ly//2)]
    c=take_cov(kernel,sites)
    phase=np.repeat(np.exp(2j*np.pi*twist*np.array(sites)[:,1]/ly),2)
    c=phase[:,None]*c*phase.conj()[None,:]
    d=np.repeat([x+abs(y) for x,y in sites],2)
    def sub(mask):return entropy(c[np.ix_(mask,mask)])
    eta=sub(d<=r)+sub(d!=0)-sub((d<=r)&(d!=0))-entropy(c)
    val=difference(transform(strip_measure(pk,w),16),transform(local_measure(kernel,w,r,twist)[0],16),16)[0].sum()
    return dict(twist=twist,direct=eta,resolvent=val,difference=eta-val)

def main():
    d=load();stage_manifest=[]
    for stage in ('main','size','sizefill','margin','twist','scan','extended','frontier'):
        wanted=sum(len(rs) for *_,gr in grids(stage) for rs in gr.values())
        obs=d[d.stage==stage]
        stage_manifest.append(dict(stage=stage,expected_rows=wanted,rows=len(obs),
                    sum_row_seconds=obs.time_seconds.sum(),max_row_seconds=obs.time_seconds.max()))
    bas=d.query('stage=="main"');finite=[]
    for p in (DATA/'cmi_brackets').glob('*.csv'):
        b=pd.read_csv(p).merge(bas,on=['m','W','ell'])
        b=b[b.cmi>1e-11]
        finite.extend((b['lower']-b.cmi).clip(lower=0).tolist())
        finite.extend((b.cmi-b.upper).clip(lower=0).tolist())
    with tempfile.TemporaryDirectory() as tmp:
        reps=[]
        for j in (0,1):
            out=Path(tmp)/f'run{j}';run('quick',out,False)
            reps.append(pd.read_csv(next(out.glob('*.csv'))))
        replay=float(max(abs(reps[0].cmi-reps[1].cmi)))
    dmax=float(d.max_raw.max()-1)
    out=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        pandas=pd.__version__,platform=platform.platform(),machine=platform.machine(),
        blas_threads=1,stages=stage_manifest,direct_entropy_checks=[direct(t) for t in (0,.5,.173)],
        two_clean_quick_runs_max_abs_cmi_difference=replay,quick_rows=len(reps[0]),
        negative_min_cmi=d.cmi.min(),logt_negative_mass_min=d.negative_mass.min(),
        max_abs_error_conditional_increment=d.inc_check.abs().max(),
        max_abs_particle_hole_difference=(d.particle-d.hole).abs().max(),
        max_abs_order_change=d.quad_discrepancy.max(),worst_occupation_excursion=max(-d.min_raw.min(),dmax),
        antiunitary_max_imaginary=d.reality_error.max(),max_positive_ell_step_fixed_width=
        bas.sort_values('ell').groupby(['m','W']).cmi.diff().max(),
        max_width_nesting_violation_at_unchanged_AB=-bas[bas.W>bas.ell].sort_values('W').groupby(['m','ell']).cmi.diff().min(),
        max_positive_svd_bound_violation_above_floor=max(finite),max_marginal_dimension=int(2*d.sites_AB.max()),
        max_one_dense_real_matrix_MiB=(2*d.sites_AB.max())**2*8/1024**2,
        largest_interlacing_difference=pd.read_csv(DATA/'cmi_interlacing.csv').interlacing_minus_resolvent.abs().max())
    if any(r['rows']!=r['expected_rows'] for r in stage_manifest):
        raise RuntimeError(f'Incomplete stages {stage_manifest}')
    assert max(abs(x['difference']) for x in out['direct_entropy_checks']) <4e-11 and replay<1e-12
    assert out['max_positive_svd_bound_violation_above_floor']<1e-11
    (DATA/'cmi_validation.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
