"""Render the canonical Markdown as a paginated PDF using Pandoc and Typst."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'report'


def render():
    import typst
    pandoc=os.environ.get('PANDOC') or shutil.which('pandoc')
    if not pandoc:
        import pypandoc
        pandoc=pypandoc.get_pandoc_path()
    markdown=(REPORT/'report.md').read_text()
    # Normalize legacy LaTeX font switches for Pandoc's math converter.
    markdown=re.sub(r'\{\\rm\s+([^{}]+)\}',r'{\\mathrm{\1}}',markdown)
    # Keep each explanatory caption attached to its image in the paginated edition.
    lines=markdown.splitlines()
    for i,line in enumerate(lines[:-2]):
        if not line.startswith('![') or not lines[i+2].startswith('*'):
            continue
        caption=lines[i+2]
        if caption.startswith('**Figure '):
            pass
        elif caption.startswith('*') and caption.endswith('*'):
            caption=caption[1:-1]
        else:
            continue
        lines[i]='!['+caption+']('+line.rsplit('](',1)[1]
        lines[i+2]=''
    markdown='\n'.join(lines)
    res=subprocess.run([pandoc,'--from','markdown+tex_math_single_backslash','--to','typst','--wrap=none'],
                       cwd=REPORT,input=markdown,text=True,capture_output=True,check=True)
    if res.stderr:
        print(res.stderr)
    body=res.stdout.replace('times.circle','⊗')
    with tempfile.NamedTemporaryFile(suffix='.typ',dir=REPORT,mode='w') as tmp:
        tmp.write((ROOT/'configs/layout.typ').read_text()+'\n'+body)
        tmp.flush()
        try:
            typst.compile(tmp.name,root=str(ROOT),output=str(REPORT/'report.pdf'))
        except typst.TypstError as e:
            raise RuntimeError(e.diagnostic) from e


if __name__=='__main__':render()
