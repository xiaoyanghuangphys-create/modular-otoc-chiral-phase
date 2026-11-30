"""Assemble the archival Markdown and render its linked, paginated PDF edition."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import quote

STUDY=Path(__file__).resolve().parents[1]
REPO=STUDY.parents[1]
SECTIONS=['opening','sources','spectral','endpoint_obstruction','cmi','controls','dynamics','algorithms','verdict']
REMOTE='https://github.com/xiaoyanghuangphys-create/modular-otoc-chiral-phase/blob/main/'


def compile_report(markdown_only):
    parts = [STUDY/'algorithm.md' if name=='algorithms' else STUDY/'sections'/f'{name}.md' for name in SECTIONS]
    report='\n\n'.join(path.read_text().strip() for path in parts)+'\n'
    report=report.replace('](../figures/','](figures/')
    report=re.sub(r'\{\\rm\s+([^{}]+)\}',r'{\\mathrm{\1}}',report)
    report=report.replace(r'{\bf1}',r'\mathbf{1}')
    (STUDY/'report.md').write_text(report)
    if markdown_only:
        return
    import typst
    pandoc=os.environ.get('PANDOC') or shutil.which('pandoc')
    if not pandoc:
        import pypandoc
        pandoc=pypandoc.get_pandoc_path()
    def pdf_link(match):
        label,target=match.groups()
        if '://' in target or target.startswith('#'):
            return match.group(0)
        clean=target.split('#',1)[0]
        path=(STUDY/clean).resolve()
        if not path.exists():
            raise FileNotFoundError(target)
        url=REMOTE.replace('/blob/','/tree/') if path.is_dir() else REMOTE
        anchor=('#'+target.split('#',1)[1]) if '#' in target else ''
        return f'[{label}]({url}{quote(path.relative_to(REPO).as_posix())}{anchor})'
    body=re.sub(r'(?<!!)\[([^\]\n]+)\]\(([^)\s]+)\)',pdf_link,report)
    # Force summary to fit on its own page and use a wide final verdict table.
    body=body.replace('## Model, partitions','```{=typst}\n#pagebreak()\n```\n\n## Model, partitions')
    body=body.replace('## Verdict by representative','```{=typst}\n#pagebreak()\n#set page(flipped: true)\n#show table: set text(size: 10pt)\n```\n\n## Verdict by representative')
    out=subprocess.run([pandoc,'-f','markdown+tex_math_single_backslash+raw_attribute','-t','typst','--wrap=none'],
                       input=body,cwd=STUDY,text=True,check=True,capture_output=True)
    if out.stderr:
        print(out.stderr)
    layout=(REPO/'configs/layout.typ').read_text().replace('Modular dynamics at a Chern-insulator entanglement cut','Noiseless boundary Markov length').replace('MODULAR DYNAMICS AT AN ENTANGLEMENT CUT','NOISELESS BOUNDARY MARKOV LENGTH')
    layout=layout.replace('8.6pt','8.1pt')+'\n#show table.cell: set par(leading: .46em)\n'
    with tempfile.NamedTemporaryFile(mode='w',suffix='.typ',dir=STUDY) as tmp:
        tmp.write(layout+out.stdout.replace('times.circle','⊗'))
        tmp.flush()
        try:
            typst.compile(tmp.name,root=str(REPO),output=str(STUDY/'report.pdf'))
        except typst.TypstError as error:
            raise RuntimeError(error.diagnostic) from error


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--markdown-only',action='store_true')
    compile_report(parser.parse_args().markdown_only)
