"""Assemble a standalone Markdown report from audited sections and saved tables."""
from pathlib import Path
import csv
import re

ROOT=Path(__file__).resolve().parents[1]
RP=ROOT/'report'


def section(name):
    return (RP/f'{name}.md').read_text().strip()


def nested(text):
    return re.sub(r'^(#+) ',r'#\1 ',text,flags=re.M)


def condensed_table():
    rows=list(csv.DictReader((ROOT/'data/parameter_summary.csv').open()))
    out=['## Parameter index','',
         'The two length columns give short-window exponential fits in sites for a single-site core. The column marked “edge” is CMI to the full exterior. The parent column equals both MI and CMI by purity. The final columns are disjoint fixed-source maxima of the absolute connected signal on each side at $s=4$. A dash means no fit was used. The longer noiseless edge scans do not determine an asymptotic length. No model has an identified asymptotic fixed-absolute-threshold velocity in these runs. The atomic and $p=1$ disjoint signals vanish identically. The [machine-readable parameter index](../data/parameter_summary.csv) includes each setting’s sizes, MI estimates, fit windows and spans, bounds, precision controls, and front status.','',
         '| Parent | $p$ | $C$ | Gap | Disk $J$ | Parent length | Edge length | $-y$ peak | $+y$ peak |',
         '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    def length(raw):
        try:return f'{float(raw.split()[0]):.3f}'
        except ValueError:return '—'
    def fmt(num):return f'{float(num):.4g}'
    for r in rows:
        n={'reflected':'reflected −1','aniso':'deformed −1','atomic':'atomic'}.get(r['model'],r['model'][1:].replace('-','−'))
        cells=[n,fmt(r['p']),r['parent_chern'],fmt(r['parent_gap']),fmt(r['J']),
               length(r['bulk_CMI_xi']),length(r['edge_CMI_short_xi']),fmt(r['s4_negative_peak']),fmt(r['s4_positive_peak'])]
        out.append('| '+' | '.join(cells)+' |')
    out+=['','Disk radius is 12 at $p=0$ and eight at $p>0$. For direct noise comparisons use radius eight throughout, as in the noise section. $C$ and the direct gap always describe the periodic *parent Hamiltonian*.']
    return '\n'.join(out)


def assemble():
    theory=section('theory')
    general,extra=theory.split('### Uniform static clustering for a rank-one parity target',1)
    # The target-specific technical appendix independently derives the rotation.
    # Only its distinct long-time cross-check is repeated in the assembled report.
    benchmark=extra.split('### Check of the long-time depth witness',1)[1]
    purif=nested(section('purification'))
    dynamics=nested(section('dynamics'))
    text='\n\n'.join([section('summary'),section('setup'),section('chirality'),section('static'),dynamics,
                         general.rstrip(),purif,
                         '### Independent reconstruction of the long-time benchmark\n\nAn independent calculation'+benchmark.split('An independent calculation',1)[1],
                         section('cones'),section('noise'),condensed_table(),section('validation'),section('handoff'),section('sources')])+'\n'
    # Use current standard LaTeX text commands in the public Markdown, too.
    text=re.sub(r'\{\\rm\s+([^{}]+)\}',r'{\\mathrm{\1}}',text)
    (RP/'report.md').write_text(text)


if __name__=='__main__':assemble()
