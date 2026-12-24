"""Typeset the in-paper TikZ at its printed size, with no external artwork.

Each sheet has a two millimetre white border. The manuscript uses neither
these PDFs nor the export wrapper. Both consume the same editable sources.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
ORDER = ("fold", "crossing", "certificate", "circuit", "return", "oval",
         "control", "gain", "resonance", "selection")
KEYS = ("fold", "crossing", "certificate", "circuit", "outside", "ovals",
        "control", "gain", "resonance", "selection")
NEW = tuple(key for key in ORDER if key not in ("return", "oval"))
STYLE = "plotstyles"
CURVES = ("crossing", "circuit", "control", "gain", "resonance", "selection")
MODULES = ((STYLE, "ovaldata") + tuple(key+"data" for key in CURVES)
           + tuple(name+"figure" for name in ORDER))
INPUT = r"(?m)^\\input\{([a-z]+)\}%$"
EXPORT = r"""
\newsavebox{\artbox}
\begin{document}
\setbox\artbox=\hbox{%
CONTENT%
}
\typeout{ARTWIDTH: \the\wd\artbox\space LIMIT: \the\textwidth}
\pdfpagewidth=\dimexpr\wd\artbox+4mm\relax
\pdfpageheight=\dimexpr\ht\artbox+\dp\artbox+4mm\relax
\pdfhorigin=2mm
\pdfvorigin=2mm
\shipout\box\artbox
\end{document}
"""


def body(name):
    """Extract only the graphics and all its data, without the caption."""
    tex = (PAPER / (name+"figure.tex")).read_text()
    contents = tex.split(r"\centering"+ "\n")[1].split(r"\caption{")[0].strip()
    assert contents.count(r"\begin{tikzpicture}") == 1
    def expand(match):
        return (PAPER/(match[1]+".tex")).read_text().strip()
    return re.sub(INPUT, expand, contents)


def export(name, target, gray=False):
    target.mkdir(parents=True, exist_ok=True)
    stem = f"{ORDER.index(name)+1:02d}-{name}"
    preamble = (PAPER / "main.tex").read_text().split(r"\begin{document}")[0]
    # No hyperlinks or bookmark processing in a detached drawing.
    preamble = re.sub(r"(?m)^\\usepackage\[[^\n]+\]\{hyperref\}\n", "", preamble)
    preamble = preamble.split(r"\title{")[0]
    if gray:
        preamble += (r"\colorlet{Passage}{black!80}\colorlet{Escape}{black!70}"
                     r"\colorlet{OvalA}{black!80}\colorlet{OvalS}{black!65}" + "\n")
    if name in NEW:
        preamble += (PAPER/(STYLE+".tex")).read_text()
    definitions, picture = body(name).split(r"\begin{tikzpicture}")
    wrapper = preamble + definitions + EXPORT.replace("CONTENT", r"\begin{tikzpicture}"+picture)
    assert r"\input{" not in wrapper
    (target/(stem+".tex")).write_text(wrapper)
    env = dict(os.environ, TZ="UTC", SOURCE_DATE_EPOCH="1798070400",
               TEXMFVAR=str(target.resolve()/"texvar"),
               TEXMFCONFIG=str(target.resolve()/"texconfig"), TMPDIR=str(target.resolve()))
    proc = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                           "-no-shell-escape", stem+".tex"], cwd=target, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(proc.stdout.decode(errors="replace")[-3500:])
    log = (target/(stem+".log")).read_text(errors="replace")
    diagnostics = [line for line in log.splitlines() if re.search(
        r"Overfull|Underfull|Warning:|Missing character:|^!", line)]
    assert not diagnostics, diagnostics
    size = re.search(r"ARTWIDTH: ([\d.]+)pt LIMIT: ([\d.]+)pt", log)
    width, limit = map(float, size.groups())
    assert 0 < width <= limit, (name, width, limit)
    pdf = target/(stem+".pdf")
    doc = PdfReader(pdf, strict=True)
    assert len(doc.pages) == 1
    box = doc.pages[0].mediabox
    assert abs(float(box.width)*25.4/72 - 4 - width*25.4/72.27) < .001
    assert not list(doc.pages[0].images)
    print(f"{stem}  {width:6.2f} / {limit:.0f} pt  {float(box.height)*25.4/72-4:5.2f} mm high  "
          f"{sha256(pdf.read_bytes()).hexdigest()}")
    return pdf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="Print only these figures, by name")
    parser.add_argument("--gray", action="store_true", help="Monochrome proof")
    args = parser.parse_args()
    for name in args.names or ORDER:
        if name not in ORDER:
            parser.error("unknown figure "+name)
        export(name, ROOT/"work"/("monochrome" if args.gray else "artwork"), args.gray)


if __name__ == "__main__":
    main()
