"""Index all archived follow-up inputs and results, with content fingerprints."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import platform
import numpy
import pandas
import scipy

ROOT=Path(__file__).resolve().parents[1]


def main():
    files={}
    for dirname in ('data','figures','src','scripts','tests'):
        for f in sorted((ROOT/dirname).rglob('*')):
            if not f.is_file() or f.name=='manifest.json' or '__pycache__' in f.parts or f.suffix=='.pyc':
                continue
            item=dict(bytes=f.stat().st_size,sha256=sha256(f.read_bytes()).hexdigest())
            if f.suffix=='.csv':
                with f.open() as stream:
                    item['rows']=sum(1 for _ in csv.DictReader(stream))
            files[f.relative_to(ROOT).as_posix()]=item
    cmi=[p for p in files if p.startswith('data/cmi_runs/')]
    timings=[]
    for name in cmi:
        with (ROOT/name).open() as stream:
            timings.extend(float(row['time_seconds']) for row in csv.DictReader(stream))
    manifest=dict(reference_system=dict(machine=platform.machine(),python=platform.python_version(),
                          numpy=numpy.__version__,scipy=scipy.__version__,pandas=pandas.__version__),
                  cmi_checkpoint_files=len(cmi),cmi_checkpoint_rows=len(timings),
                  sum_cmi_checkpoint_row_seconds=sum(timings),max_cmi_row_seconds=max(timings),
                  source_baseline='74da1f2a9de6 (original working tree), ea6f943 (published baseline)',
                  units='entropy in nats, distance in lattice spacings, dimensionless modular time',
                  limits='Single-threaded production drivers. Row timings reuse shared work; their sum is not elapsed wall time. Floating-point bounds use no directed rounding.',
                  files=files)
    (ROOT/'data/manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(f"{len(files)} files; {len(timings)} CMI rows; summed row time {sum(timings):.1f} s")


if __name__=='__main__':
    main()
