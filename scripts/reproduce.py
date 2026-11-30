"""Regenerate the saved research outputs or reanalyze their archived arrays."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
CALCULATE=[
    ['run_static.py'],
    ['run_static.py','--extra','--out','data/additional_static'],
    ['run_static_tail.py'],
    ['run_static_tail.py','--wide','--out','data/static_tail_wide.csv'],
    ['run_static_tail.py','--extra','--out','data/static_tail_extra.csv'],
    ['check_static_tail.py'],['check_static_interlacing.py'],
    ['run_commutator.py'],['run_dynamics.py'],['run_purification.py'],
    ['run_mass_scan.py'],['check_precision.py'],['check_depth_svd.py'],
    ['run_noise.py'],['run_commutator.py','--noise']
]
ANALYZE=[
    ['plot_static.py'],['plot_static.py','--data','data/additional_static'],
    ['plot_static_tail.py'],['plot_commutator.py'],['plot_dynamics.py'],['plot_atlas.py'],
    ['summarize.py'],['assemble_report.py']
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest():
    from importlib.metadata import version
    src=sorted(p for name in ('scripts','src','tests','configs') for p in (ROOT/name).rglob('*')
               if p.is_file() and '__pycache__' not in p.parts)
    raw=sorted(p for p in (ROOT/'data').rglob('*') if p.is_file() and p.name!='manifest.json')
    git=subprocess.run(['git','rev-parse','--verify','HEAD'],cwd=ROOT,capture_output=True,text=True)
    def digests(files):
        return {str(f.relative_to(ROOT)):sha(f) for f in files}
    data=dict(source_revision_at_indexing=git.stdout.strip() if git.returncode==0 else None,
              source_tree_sha256=digests(src),data_sha256=digests(raw),
              python=platform.python_version(),platform=platform.platform(),
              packages={p:version(p) for p in ('numpy','scipy','matplotlib','pytest')},
              precision_reference='mpmath 1.3.0, 60 decimal digits',
              conventions='C_ij=<c_j^dagger c_i>; U=rho^is, Heisenberg U^dagger O U. Natural logs, lattice spacing 1. Fixed source at (depth,0).',
              region_masks='Coordinate generators in models.py, static.py, commutator.py, dynamics.py. W<=Lx/2; y periodic. Disk sectors clockwise.',
              seeds='Deterministic grids. Randomized comparisons use seeds specified in tests; disk Fock 21397, contour Fock 873.',
              parameter_index='parameter_summary.csv; for row-specific sizes, cutoffs, masks, times and probes use named tables and dynamics_manifest.csv',
              thresholds=[.005,.01,.02,.04],principal_log_cutoff=1e-11,
              calculation_commands=CALCULATE,analysis_commands=ANALYZE)
    (ROOT/'data/manifest.json').write_text(json.dumps(data,indent=2)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--analysis-only',action='store_true',help='read raw saved data, regenerate figures, estimates, Markdown and manifest')
    mode.add_argument('--full',action='store_true',help='run tests, all finite numerical grids, then analysis')
    parser.add_argument('--pdf',action='store_true',help='also render the final report (optional document dependencies)')
    a=parser.parse_args()
    env=os.environ.copy()
    for k in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        env[k]='1'
    env['PYTHONPATH']=str(ROOT/'src')+os.pathsep+env.get('PYTHONPATH','')
    env.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig'))
    (ROOT/'data').mkdir(exist_ok=True)
    if a.full:
        subprocess.run([sys.executable,'-m','pytest','-q'],cwd=ROOT,env=env,check=True)
    todo=(CALCULATE if a.full else [])+ANALYZE+([['render_report.py']] if a.pdf else [])
    for command in todo:
        print('Running',*command,flush=True)
        subprocess.run([sys.executable,str(ROOT/'scripts'/command[0])]+command[1:],cwd=ROOT,env=env,check=True)
    manifest()


if __name__=='__main__': main()
