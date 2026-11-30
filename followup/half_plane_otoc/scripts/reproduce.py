"""List generation commands, verify this archive, or reproduce in a new directory."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parents[1]
PARENT="0f295a77228e8db42c9365f54478580ac6c95245"
STEPS=[
    "normal_bounds.py","two_cell_reference.py","contact_modes.py","run_hankel.py",
    "late_rays.py","warped_quadrature.py","run_direct.py","run_regular_boost.py","plot_boost.py",
    "run_width_rays.py --parts WIDTH","summarize_width.py --parts WIDTH",
    "regular_late_rays.py --parts LATE","analyze_regular_late.py --parts LATE","plot_width.py",
    "run_cmi.py","run_cmi_positive.py --mesh base --order 4 --steps 5",
    "run_cmi_positive.py --mesh fine --order 8 --steps 9","run_cmi_completion.py --mesh base --order 4 --trace",
    "run_cmi_completion.py --mesh fine --order 8","run_cmi_width_defect.py","run_cmi_width_defect.py --matched",
    "summarize_cmi.py","compare_rays.py","plot_results.py","replay.py"
]


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(2**20),b""):
            h.update(chunk)
    return h.hexdigest()


def archive():
    from importlib.metadata import version
    files={}
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or any(p.startswith(".") and p!=".gitattributes" or p=="__pycache__"
                               for p in path.relative_to(ROOT).parts):
            continue
        if path != ROOT/"data/manifest.json":
            files[str(path.relative_to(ROOT))]={"bytes":path.stat().st_size,"sha256":sha(path)}
    info=dict(parent_commit=PARENT,python=platform.python_version(),machine=platform.machine(),
              packages={k:version(k) for k in ["numpy","scipy","mpmath","pandas","matplotlib","pytest"]},
              parameters="Each raw file records the method, grid and/or refinement level. For settings see the named generator.",
              archive_use="Runtime fields and some numerical results may differ across machines.",
              generation_commands=STEPS,files=files)
    (ROOT/"data/manifest.json").write_text(json.dumps(info,indent=2)+"\n")


def verify():
    info=json.loads((ROOT/"data/manifest.json").read_text())
    for name,entry in info["files"].items():
        if not (ROOT/name).exists() or sha(ROOT/name)!=entry["sha256"]:
            raise SystemExit("Missing or changed archive member: "+name)
    print(f"Verified {len(info['files'])} file hashes.",flush=True)
    subprocess.run([sys.executable,"-m","pytest","-q"],cwd=REPO,check=True)


def full(dest,pdf):
    dest=dest.resolve()
    if dest.exists() or REPO in dest.parents:
        raise SystemExit("Choose a new destination outside the repository.")
    def excluded(src,names):
        omit={".git",".pytest_cache",".venv","__pycache__",".DS_Store",".mplconfig"}
        if Path(src)==ROOT:omit|={"data","figures","report.pdf"}
        return omit.intersection(names)
    shutil.copytree(REPO,dest,ignore=excluded)
    target=dest/ROOT.relative_to(REPO)
    (target/"data").mkdir()
    (target/"figures").mkdir()
    with TemporaryDirectory() as work:
        for cmd in STEPS:
            script,*args=cmd.split()
            args=[str(Path(work)/a.lower()) if a in ("WIDTH","LATE") else a for a in args]
            subprocess.run([sys.executable,"scripts/"+script,*args],cwd=target,check=True)
    if pdf:subprocess.run([sys.executable,"scripts/build_report.py"],cwd=target,check=True)
    for mode in ("manifest","verify"):
        subprocess.run([sys.executable,"scripts/reproduce.py",mode],cwd=target,check=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="action",required=True)
    for mode in ("commands","manifest","verify"):sub.add_parser(mode)
    launch=sub.add_parser("full")
    launch.add_argument("--destination",type=Path,required=True)
    launch.add_argument("--pdf",action="store_true")
    args=ap.parse_args()
    if args.action=="commands":
        for cmd in STEPS:print("python scripts/"+cmd)
    elif args.action=="manifest":archive()
    elif args.action=="verify":verify()
    else:full(args.destination,args.pdf)
