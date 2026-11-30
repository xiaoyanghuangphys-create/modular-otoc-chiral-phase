"""Render the report and its methodological appendices with the repository's layout."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parents[1]


def render():
    import typst
    pandoc=os.environ.get("PANDOC") or shutil.which("pandoc")
    if not pandoc:
        import pypandoc
        pandoc=pypandoc.get_pandoc_path()
    parts=[(ROOT/"report.md").read_text()]
    for file in ("hankel.md","direct.md","width.md","cmi.md"):
        part=(ROOT/file).read_text()
        # The summary already shows these two figures.
        part=re.sub(r"^!\[.*?\]\(figures/(?:direct_regular_boost|cmi_halfline)\.png\)\s*$","",part,flags=re.M)
        parts.append(part)
    md="\n\n".join(parts)
    md=re.sub(r"\{\\rm\s+([^{}]+)\}",r"{\\mathrm{\1}}",md)
    result=subprocess.run([pandoc,"-f","markdown+tex_math_single_backslash","-t","typst","--wrap=none"],
                          input=md,text=True,capture_output=True,check=True)
    if result.stderr:
        raise ValueError(result.stderr)
    layout=(REPO/"configs/layout.typ").read_text().replace("Modular dynamics at a Chern-insulator entanglement cut",
            "Fast modular propagation at a single chiral boundary").replace("MODULAR DYNAMICS AT AN ENTANGLEMENT CUT",
            "MODULAR PROPAGATION IN THE HALF-PLANE")
    # Use live permalinks to the published data and code; figures remain embedded.
    def remote(match):
        target=match.group(1)
        if "://" in target or target.startswith("#"):
            return match.group()
        path=(ROOT/target).resolve().relative_to(REPO)
        route="tree" if (REPO/path).is_dir() else "blob"
        return '#link("https://github.com/xiaoyanghuangphys-create/modular-otoc-chiral-phase/'+route+'/main/'+str(path)+'")['
    layout += '\n#show figure.where(kind:image): set image(width:84%)\n'
    body=re.sub(r'#link\("([^"]+)"\)\[',remote,result.stdout).replace("times.circle","⊗")
    with tempfile.NamedTemporaryFile("w",suffix=".typ",dir=ROOT) as stream:
        stream.write(layout+"\n"+body)
        stream.flush()
        try:typst.compile(stream.name,root=str(REPO),output=str(ROOT/"report.pdf"))
        except typst.TypstError as e:raise RuntimeError(e.diagnostic) from e


if __name__=="__main__":render()
