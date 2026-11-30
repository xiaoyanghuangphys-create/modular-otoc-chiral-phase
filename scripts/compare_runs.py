"""Audit two locally executed grids."""
from pathlib import Path
import argparse
import platform
import json
import csv
import gzip
import hashlib
import numpy as np
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('other',type=Path,help='root of the independently regenerated repository')
other=parser.parse_args().other
root=Path(__file__).resolve().parents[1]
a=root/'data'; b=other/'data'
spectral_files=sorted(x.relative_to(a) for x in a.rglob('*.npz'))
mat=0.
fmax=0.
for f in spectral_files:
    with np.load(a/f) as x,np.load(b/f) as y:
        assert set(x.files)==set(y.files)
        for k in x.files:
            assert x[k].shape==y[k].shape
            diff=np.max(np.abs(x[k]-y[k]),initial=0)
            mat=max(mat,float(diff))
            if k=='F':fmax=max(fmax,float(diff))
def load(root,name):
    return list(csv.DictReader((root/name).open()))
def checks(names,fields,labels):
    ds={k:0. for k in fields}
    count=0
    for name in names:
        x=load(a,name);y=load(b,name)
        assert len(x)==len(y)
        count+=len(x)
        for u,v in zip(x,y):
            assert all(u[k]==v[k] for k in labels),(name,u,v)
            for k in fields:
                diff=abs(float(u[k])-float(v[k]))
                if np.isfinite(diff):
                    ds[k]=max(ds[k],diff)
    return dict(compared_rows=count,max_abs_delta=ds)
result={
'procedure':'Comparison of archived arrays and independently generated arrays from reproduce.py --full, on matching labeled finite grids.',
'comparison_python':platform.python_version(),
'npz_files':len(spectral_files),
'max_abs_F_map_difference':fmax,
'max_difference_across_all_npz_fields_including_spectral_weights':mat,
'static_profiles':checks(['static_profiles.csv','additional_static/static_profiles.csv'],['cmi','mi'],['model','Lx','Ly','W','ell','core','location']),
'resolvent_tails':checks(['static_tail.csv','static_tail_wide.csv','static_tail_extra.csv'],['cmi'],['model','Lx','Ly','W','ell']),
'interlacing':checks(['static_interlacing.csv'],['cmi'],['Lx','W','ell']),
'disk_and_noise':checks(['disk.csv','disk_noise.csv'],['J'],['model','L','radius','p','cutoff','mask']),
'local_errors':checks(['dynamics_truncations.csv','mass_truncations.csv'],['E','E2_raw','F','G','eta'],['model','noise','distance','s','ell','cutoff','depth']),
'depth':checks(['dynamics_depth.csv'],['observed_abs_G','static_correction','depth_at_least'],['model','noise','Ly','s','epsilon']),
'SVD_benchmark':checks(['depth_svd.csv'],['G','static_correction','margin','depth_at_least'],['Lx','Ly','W','model','time','cutoff']),
'precision':checks(['high_precision.csv'],['reference_G','double_G'],['m','s','x','cutoff','depth']),
'quarter_contour_optima':checks(['optimized_cones.csv'],['measured_E','measured_CMI','grid_exponential'],['model','p','s','x']),
'parameter_rows':len(load(b,'parameter_summary.csv')),
'interpretation':'Maximum absolute differences between two executions of the finite grids.'
}
with gzip.open(a/'dynamics_fronts.csv.gz','rb') as f,gzip.open(b/'dynamics_fronts.csv.gz','rb') as g:
 result['front_table_decompressed_byte_identical']=hashlib.sha256(f.read()).hexdigest()==hashlib.sha256(g.read()).hexdigest()
print(json.dumps(result,indent=2))
