"""Recompute three signed half-plane points on a new grid and compare to the release."""
import argparse
import csv
import json
from pathlib import Path
import platform
import resource
import time
from run_hankel import ROOT, np, measures, kernels, connected


def main(out):
    start=time.monotonic()
    checks=[]
    for mass,s,y,rtol in [(-1.5,64,-256,2e-5),(-1.,32,512,.025),(-.5,64,1024,.05)]:
        n=12288
        k=2*np.pi*(np.arange(n)+.3471)/n
        spec=measures(k,mass,22,180)
        x,z,a,c=kernels(spec,s)
        phase=np.exp(1j*y*k)/n
        X,Z=phase@x,phase@z
        g=float(connected(X,Z,a,c)[0])
        with (ROOT/"data/hankel"/f"{mass:g}_fine.csv").open() as f:
            rows=[r for r in csv.DictReader(f) if float(r["s"])==s and int(r["y"])==y and float(r["cutoff"])==1e-14]
        ref=float(rows[0]["G"])
        residual=abs(g/ref-1)
        checks.append(dict(m=mass,s=s,y=y,G=g,reference_G=ref,relative_change=residual,
                           relative_tolerance=rtol,passed=bool(residual<=rtol)))
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    report=dict(passed=all(r["passed"] for r in checks),Ny=n,Nx=180,L=22,twist=.3471,
                seconds=time.monotonic()-start,peak_rss_bytes=rss if platform.system()=="Darwin" else 1024*rss,
                results=checks)
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
    if not report["passed"]:raise SystemExit("Replay tolerance exceeded")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"data/replay.json")
    main(p.parse_args().out)
