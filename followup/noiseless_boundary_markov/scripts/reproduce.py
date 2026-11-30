"""Verify stored results, rebuild analyses, or regenerate the complete follow-up."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

STUDY=Path(__file__).resolve().parents[1]
REPO=STUDY.parents[1]
ANALYSES=['analyze_cmi.py','plot_cmi.py','plot_controls.py','plot_spectral.py','plot_candidate_dynamics.py']


def run(study, name, *args):
    cmd=[sys.executable,str(study/'scripts'/name),*map(str,args)]
    print('Running',name,*args,flush=True)
    subprocess.run(cmd,cwd=study,check=True)


def reproduce(mode,destination):
    if mode=='verify':
        subprocess.run([sys.executable,'-m','pytest','-q','tests','followup/noiseless_boundary_markov/tests'],
                       cwd=REPO,check=True)
        run(STUDY,'verify_reproduction.py')
        return
    if mode=='figures':
        for script in ANALYSES:
            run(STUDY,script)
        return
    if destination is None:
        raise SystemExit('Full mode requires a new destination directory.')
    root=destination.resolve()
    if root.exists() or REPO in root.parents:
        raise SystemExit('Choose a new directory outside this checkout.')
    root.mkdir(parents=True)
    copy=shutil.ignore_patterns('__pycache__','.pytest_cache')
    for name in ('src','scripts','configs','tests'):
        shutil.copytree(REPO/name,root/name,ignore=copy)
    study=root/'followup'/STUDY.name
    for name in ('scripts','src','tests','sections'):
        shutil.copytree(STUDY/name,study/name,ignore=copy)
    for name in ('data','figures'):
        (study/name).mkdir()
    for script in ('run_controls.py','run_spectral.py','refine_spectral.py','check_spectral_precision.py'):
        run(study,script)
    for stage in ('quick','main','size','sizefill','twist','scan','extended','margin','frontier'):
        run(study,'run_cmi.py','--stage',stage,'--save-marginals')
    for mode in ('old','interlace'):
        run(study,'check_cmi_replay.py',mode)
    run(study,'check_cmi_replay.py','old','--ordering','swap','--out',study/'data/cmi_old_replay_repeat.csv')
    for script in ('cmi_brackets.py','check_cmi_brackets.py','cmi_integrands.py'):
        run(study,script)
    run(study,'cmi_integrands.py','--width-comparison')
    for script in ('check_endpoint_obstruction.py','dynamics_candidate.py','check_candidate_phase.py',*ANALYSES,'validate_cmi.py'):
        run(study,script)
    run(study,'verify_reproduction.py','--reference',STUDY/'data','--output',study/'data/reproduction_check.json')
    run(study,'build_manifest.py')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['verify','figures','full'],default='verify',nargs='?')
    parser.add_argument('--destination',type=Path)
    options=parser.parse_args()
    reproduce(options.mode,options.destination)
