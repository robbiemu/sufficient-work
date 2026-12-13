"""Typeset the optional manuscript and its six-row diagram from the checkout root."""
from argparse import ArgumentParser
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

STEM = "certified-attention-from-integer-halfspace-sums"


def diagram(path):
    w, h = 440, 97
    f = Canvas(str(path), pagesize=(w, h), invariant=1)
    f.setTitle("A six-row inclusive halfspace query")
    f.setFillColor(HexColor("#F1F6F8"))
    f.roundRect(0, 0, w, h, 5, stroke=0, fill=1)
    ink = HexColor("#19334B")
    f.setFillColor(ink)
    f.setFont("Helvetica-Bold", 10)
    f.drawString(12, 79, "Inclusive threshold at zero")
    f.setFont("Helvetica", 9)
    f.drawRightString(426, 79, "Four qualifying rows")
    for i, label in enumerate(("-1", "-1", "0", "+1", "+1", "+1")):
        x = 12+70*i
        f.setFillColor(HexColor("#54697B" if i < 2 else "#A24518" if i == 2 else "#006D63"))
        f.roundRect(x, 39, 65, 29, 4, stroke=0, fill=1)
        f.setFillColorRGB(1, 1, 1)
        f.setFont("Helvetica-Bold", 13)
        f.drawCentredString(x+32.5, 49, label)
    for a, b, label in ((0, 2, "Omit 2"), (2, 3, "Check 1"), (3, 6, "Aggregate 3")):
        first, last = 12+70*a, 7+70*b
        f.setStrokeColor(HexColor("#8CA8B3"))
        f.setLineWidth(.7)
        f.line(first, 31, last, 31)
        f.setFillColor(ink)
        f.setFont("Helvetica", 9.5)
        f.drawCentredString((first+last)/2, 14, label)
    f.save()


def build(source, out):
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        diagram(tmp/"halfspace-rows.pdf")
        shutil.copyfile(source, tmp/(STEM+".tex"))
        for _ in range(2):
            proc = subprocess.run(["pdflatex", "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode",
                                   STEM+".tex"], cwd=tmp, text=True, stdout=subprocess.PIPE, timeout=45)
            if proc.returncode:
                raise RuntimeError(proc.stdout[-1800:])
        for line in proc.stdout.splitlines():
            if "Overfull" in line or "Warning:" in line:
                print(line)
        shutil.copyfile(tmp/(STEM+".pdf"), out/(STEM+".pdf"))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--source", type=Path, default=Path("drafts")/(STEM+".tex"))
    a = p.parse_args()
    build(a.source, a.out)
