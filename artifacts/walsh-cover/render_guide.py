"""Draw the figures and typeset the Markdown guide with ReportLab.

Run from any directory. See README.md for dependencies and reproduction.
"""

from fractions import Fraction
from html import escape
from pathlib import Path
import os
import re
import subprocess
from tempfile import TemporaryDirectory

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph

from check_examples import (H, WATCHED, cell_changes, inclusion_example, path, rank_limit,
                            signed_rows, support, transform, walsh)


DRAFTS = Path(__file__).resolve().parents[2] / "drafts"
GUIDE = DRAFTS / "walsh-circuit-covers-guide.md"
W, HEIGHT = 612, 792
LEFT, TOP, WIDTH, ART = 46, 216, 520, 312
TIMELINE_TOP, TIMELINE_HEIGHT = 332, 207
CHANGES_TOP = 253
INK, BLUE, BROWN = "#102B46", "#106596", "#A3560B"
GREEN, RED, FAINT = "#006858", "#AA3934", "#526A7C"
SKY, SAND, MINT, ROSE = "#DDEFF9", "#FFE8BB", "#DAF3E9", "#FFE4DD"
PAPER, WHITE, LINE = "#F2F6F8", "#FFFFFF", "#C2D1D9"
F, B, TIT = "Vera", "VeraBold", "LiberationSerif"
serif = os.environ.get("LIBERATION_SERIF", "LiberationSerif-Bold.ttf")
pdfmetrics.registerFont(TTFont(TIT, serif))
for face, file in ((F, "Vera.ttf"), (B, "VeraBd.ttf")):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent / "fonts" / file)))
pdfmetrics.registerFontFamily(F, normal=F, bold=B)


class Figure:
    """Illustration coordinates run from the top left in printer's points."""

    def __init__(self, canvas):
        self.c = canvas

    def text(self, x, y, s, size=12, color=INK, face=F, align="center"):
        c, s = self.c, str(s)
        w = pdfmetrics.stringWidth(s, face, size)
        x -= {"left": 0, "center": w / 2, "right": w}[align]
        if x < -0.1 or x + w > WIDTH + 0.1:
            raise ValueError((s, x, w))
        c.setFillColor(HexColor(color))
        c.setFont(face, size)
        c.drawString(x, ART - y, s)

    def line(self, x1, y1, x2, y2, color=LINE, width=1):
        self.c.setStrokeColor(HexColor(color))
        self.c.setLineWidth(width)
        self.c.line(x1, ART - y1, x2, ART - y2)

    def rect(self, x, y, w, h, color, r=0):
        self.c.setFillColor(HexColor(color))
        self.c.roundRect(x, ART - y - h, w, h, r, stroke=0, fill=1)

    def dot(self, x, y, r, color):
        self.c.setFillColor(HexColor(color))
        self.c.circle(x, ART - y, r, fill=1, stroke=0)

    def arrow(self, x, y, u, v, color, width=2):
        self.line(x, y, u, v, color, width)
        length = ((x - u)**2 + (y - v)**2)**0.5
        a, b = (u - x) * 8 / length, (v - y) * 8 / length
        for sign in (-1, 1):
            self.line(u, v, u - a + sign*b/2, v - b - sign*a/2, color, width)

    def node(self, x, y, name, selected=True, r=15):
        left = name[0] == "L"
        color = (BLUE if left else BROWN) if selected else "#DDE5EA"
        if left:
            self.dot(x, y, r, color)
        else:
            self.rect(x - r, y - r, r * 2, r * 2, color, 3)
        self.text(x, y + 3.7, name, 10.4, WHITE if selected else FAINT, B)

    def chain(self, labels, selected, x, y, gap, r=15):
        for i, (a, b) in enumerate(zip(labels, labels[1:])):
            strong = selected is not None and a in selected and b in selected
            self.line(x + i*gap, y, x + (i+1)*gap, y,
                      GREEN if strong else "#9BAEBB", 5 if strong else 1.6)
        for i, name in enumerate(labels):
            self.node(x + i*gap, y, name, selected is None or name in selected, r)

    def matrix(self, x, y, rows, cell, emphasis=None):
        for i, row in enumerate(rows):
            for j, a in enumerate(row):
                u, v = x + j*cell, y + i*cell
                color = emphasis(i, j) if emphasis else WHITE
                self.rect(u, v, cell-2, cell-2, color, 2)
                self.text(u + cell/2 - 1, v + cell*.64, a, cell*.46, INK, B)


def midnight(f):
    for x, label in [(1, "DATE"), (111, "EASTERN TIME"), (236, "PROJECT RECORD")]:
        f.text(x, 15, label, 9.5, FAINT, B, "left")
    f.line(0, 25, WIDTH, 25)
    events = [
        (45, "30 Nov 2026", "10:12:10 am", "Collins asked how fast we could choose signs"),
        (73, "31 Dec 2026", "11:53:09 pm", "Astra linked the observation graph to matroids"),
        (95, "", "11:55:23 pm", "Examples of ranks 16,384 and 2,048 reviewed"),
        (123, "1 Jan 2027", "12:14:24 am", "Research paused"),
        (145, "", "7:45:45 am", "Commit 985a3f6e"),
        (167, "", "That morning", "ChatGPT 6.3 Pro reduced the rank to 1,609"),
        (189, "", "9:25:02 am", "Lean proof reviewed for ranks 1,609 and up"),
    ]
    f.line(219, events[0][0]-4, 219, events[-1][0]-4)
    for y, date, time, event in events:
        f.text(1, y, date, 11, FAINT, F, "left")
        f.text(111, y, time, 11, FAINT, F, "left")
        f.dot(219, y-4, 2.5, BLUE)
        f.text(236, y, event, 11.2, INK, F, "left")
    f.line(0, TIMELINE_HEIGHT-2, WIDTH, TIMELINE_HEIGHT-2)


def number(n):
    return str(n).replace("-", "−")


def input_example(fig, index, name, weight):
    inputs = (1, weight, 0, 0)
    outputs = transform(inputs)
    changes = cell_changes(inputs)
    hits = sum(changes[i][j] != 0 for i, j in WATCHED)
    count = sum(v != 0 for row in changes for v in row)
    center = 90 + index * 170
    fig.text(center, 57, name, 10, INK, B)
    fig.text(center-15, 79, "Input", 10, BLUE, B)
    fig.text(center+57, 79, "Output", 10, BROWN, B)
    for j, value in enumerate(inputs):
        x = center - 57 + 28*j
        fig.rect(x-13, 86, 26, 21, BLUE if value else WHITE, 3)
        fig.text(x, 101, number(value), 12, WHITE if value else FAINT, B)
    for i, row in enumerate(H):
        y = 129 + 28*i
        for j, sign in enumerate(row):
            x = center - 57 + 28*j
            fig.rect(x-13, y-13, 26, 26, MINT if changes[i][j] else WHITE, 2)
            fig.text(x, y+4, "+" if sign == 1 else "−", 13, INK, B)
            if (i, j) in WATCHED:
                fig.dot(x+8, y-8, 2.9, INK)
        fig.rect(center+44, y-13, 26, 26, BROWN if outputs[i] else WHITE, 3)
        fig.text(center+57, y+4, number(outputs[i]), 12, WHITE if outputs[i] else FAINT, B)
    fig.text(center, 248, f"{hits} of {count} changes caught", 10.5, GREEN if hits else RED, B)


def changing_cells(f):
    for x, label, color, dot in [(22, "Cell we watch", WHITE, True),
                                 (187, "Cell that changes", MINT, False),
                                 (359, "Change we catch", MINT, True)]:
        f.rect(x, 10, 18, 18, color, 2)
        if dot:
            f.dot(x+13, 15, 2.9, INK)
        f.text(x+26, 23, label, 10.5, INK, F, "left")
    f.line(14, 37, 506, 37)
    for x in (175, 345):
        f.line(x, 47, x, 251)
    trials = (("A   ADD", 1), ("B   SUBTRACT", -1), ("C   DOUBLE THE SECOND", 2))
    for k, (name, weight) in enumerate(trials):
        input_example(f, k, name, weight)
    inputs = (1, 1, 0, 0)
    output = transform(inputs)[0]
    f.line(14, 261, 506, 261)
    f.text(17, 282, "TOP ROW OF A", 10, INK, B, "left")
    f.text(17, 299, "Change in each cell", 10, FAINT, F, "left")
    for j, delta in enumerate(cell_changes(inputs)[0]):
        x = 171 + j*95
        f.rect(x-42, 272, 84, 30, MINT if delta else WHITE, 4)
        f.text(x, 291, f"{output} × {inputs[j]} = {delta}", 12, GREEN if delta else FAINT, B)


def table(f):
    f.text(125, 20, "FULL WALSH TABLE IN 4D", 10, FAINT, B)
    f.text(376, 20, "ADD COLUMNS 0 AND 1", 10, FAINT, B)
    f.text(44, 48, "Input", 11, BLUE, B)
    f.text(376, 48, "Output", 11, BROWN, B)
    cell = 33
    for i, a in enumerate([1, 1, 0, 0]):
        x = 98 + cell*i
        f.rect(x-13, 31, 26, 25, BLUE if a else WHITE, 3)
        f.text(x, 48, a, 14, WHITE if a else FAINT, B)
        f.text(x, 69, f"Col {i}", 9, BLUE if a else FAINT, B if a else F)
        f.text(44, 93+cell*i, f"Row {i}", 10, FAINT)
    f.matrix(82, 73, [["+" if u == 1 else "−" for u in row] for row in H], cell,
             lambda i, j: MINT if i % 2 == 0 and j < 2 else WHITE)
    f.c.setStrokeColor(HexColor(BLUE))
    f.c.setLineWidth(1.4)
    for j in range(2):
        f.c.roundRect(82 + j*cell, ART-73-(2*cell-2), cell-2, 2*cell-2, 3, stroke=1, fill=0)
    f.line(251, 34, 251, 202)
    for i, s in enumerate(transform((1, 1, 0, 0))):
        y = 89 + cell*i
        f.text(345, y+4, "1 + 1" if s else "1 − 1", 14, INK)
        f.text(392, y+4, "=", 14)
        f.rect(418, y-13, 36, 26, BROWN if s else WHITE, 4)
        f.text(436, y+5, s, 15, WHITE if s else FAINT, B)

    # Keep each sign pair vertical, in the same order as its source column.
    f.line(20, 219, 182, 219)
    f.text(260, 222, "2D SIMPLIFICATION", 10, FAINT, B)
    f.line(338, 219, 500, 219)
    step = 36
    for j, x in enumerate((0, 163)):
        f.line(x+163, 233, x+163, 302)
        f.text(x+81, 242, f"COLUMN {j}", 10, BLUE, B)
        for i, directions in enumerate(({-1: "Left", 1: "Right"}, {-1: "Down", 1: "Up"})):
            sign = H[i][j]
            y = 263+i*25
            f.rect(x+15, y-12, 25, 23, SKY, 3)
            f.text(x+27, y+4, "+" if sign > 0 else "−", 14, BLUE, B)
            f.text(x+48, y+4, directions[sign], 11, INK, F, "left")
        y = 276 + H[1][j]*step/2
        f.arrow(x+104, y, x+104+H[0][j]*step, y-H[1][j]*step, BLUE, 2.6)
        f.dot(x+104, y, 3.1, INK)
    f.text(423, 242, "SUM IN 2D", 10, FAINT, B)
    f.arrow(345, 294, 345+step, 294-step, BLUE, 2.6)
    f.arrow(345+step, 294-step, 345+2*step, 294, BLUE, 2.6)
    f.arrow(345, 294, 345+2*step, 294, GREEN, 2.6)
    f.dot(345, 294, 3.1, INK)
    f.text(464, 270, "(2, 0)", 14, GREEN, B)
    f.text(464, 286, "Two steps", 11, INK)
    f.text(464, 299, "right", 11, INK)


def arrows(f):
    f.text(125, 25, "TWO BLUE ARROWS IN 2D", 10, FAINT, B)
    f.text(383, 25, "TWO ROUTES TO ONE TIP", 10, FAINT, B)
    f.line(251, 18, 251, 207)
    # On the left, both diagonals start at the same point.
    for y in (57, 117, 177):
        f.line(27, y, 151, y)
    for x in (49, 109):
        f.line(x, 41, x, 195)
    f.arrow(49, 117, 109, 57, BLUE, 3)
    f.arrow(49, 117, 109, 177, BLUE, 3)
    f.dot(49, 117, 4, INK)
    f.node(137, 57, "L0", r=13)
    f.node(137, 177, "L1", r=13)
    f.text(182, 61, "(1, 1)", 12, BLUE, B)
    f.text(186, 181, "(1, −1)", 12, BLUE, B)

    # Keep the same scale when comparing L0 with the two unit steps.
    for y in (76, 136):
        f.line(310, y, 457, y)
    for x in (348, 408):
        f.line(x, 49, x, 164)
    f.arrow(348, 136, 408, 136, BROWN, 3)
    f.arrow(408, 136, 408, 76, BROWN, 3)
    f.arrow(348, 136, 408, 76, BLUE, 3)
    f.dot(348, 136, 4, INK)
    f.dot(408, 76, 4, GREEN)
    f.text(422, 67, "(1, 1)", 11.5, GREEN, B, "left")
    f.node(361, 88, "L0", r=13)
    f.node(378, 157, "R0", r=13)
    f.node(430, 106, "R1", r=13)
    f.text(383, 204, "L0 = R0 + R1", 13, INK, B)

    f.line(20, 217, 500, 217)
    f.line(251, 227, 251, 303)
    labels = ["L0", "R0", "L1", "R1"]
    f.text(125, 236, "1   MAKE AN ALTERNATING PATH", 10, FAINT, B)
    f.chain(labels, None, 44, 263, 54)
    f.text(125, 299, "Blue, brown, blue, brown.", 11, INK)
    f.text(383, 236, "2   DOES IT COVER THE CIRCUIT?", 10, FAINT, B)
    f.chain(labels, {"L0", "R0", "R1"}, 302, 263, 54)
    f.text(383, 299, "Yes. L0 and R0 are neighbors.", 11, GREEN, B)


def paths(f):
    chosen = {"L0", "L1", "R0", "R2"}
    f.text(22, 24, "INPUT A, TWO SETS OF DOTS", 10, INK, B, "left")
    f.dot(213, 20, 3, INK)
    f.text(223, 24, "Neighbors on the path", 10, INK, F, "left")
    f.rect(351, 14, 11, 11, MINT)
    f.text(370, 24, "L0 + L1 = 2R0 + 2R2", 10, GREEN, B, "left")
    for k, right in enumerate([(1, 3, 0, 2), range(4)]):
        y = 47 + 136*k
        f.line(20, y-10, 500, y-10)
        color = RED if k == 0 else GREEN
        f.text(23, y+15, "PATH A   MISSES THE CIRCUIT" if k == 0 else "PATH B   COVERS THE CIRCUIT",
               10, color, B, "left")
        names = [name for i, j in enumerate(right) for name in ("L"+str(i), "R"+str(j))]
        f.chain(names, chosen, 39, y+55, 42)
        why = "The four colored labels are separated." if k == 0 else "Two edges join colored labels."
        f.text(24, y+99, why, 11, INK, F, "left")
        watches = path(range(4), right)
        for i in range(4):
            f.text(415+22*i, y+12, f"L{i}", 9.2, BLUE, B)
            f.text(390, y+32+22*i, f"R{i}", 9.2, BROWN, B)
            for j in range(4):
                x, v = 415+22*j, y+29+22*i
                inside = i in (0, 2) and j < 2
                f.rect(x-10, v-10, 20, 20, MINT if inside else WHITE, 1)
                if i in watches[j]:
                    f.dot(x, v, 4.3 if inside else 3, GREEN if inside else INK)


def bridge(f):
    f.text(260, 29, "THE SAME EQUALITY IN TWO LANGUAGES", 10, FAINT, B)
    f.text(123, 69, "Input  f", 16, BLUE, B)
    f.text(397, 69, "Output  Hf", 16, BROWN, B)
    for i in range(4):
        x = 54 + 46*i
        y = 86
        f.node(x, y+16, f"L{i}", i < 2)
        f.node(x+274, y+16, f"R{i}", i % 2 == 0)
        f.text(x, y+56, int(i < 2), 17, BLUE if i < 2 else FAINT, B)
        f.text(x+274, y+56, 2*int(i % 2 == 0), 17, BROWN if i % 2 == 0 else FAINT, B)
    f.text(260, 86, "apply H", 11, INK, B)
    f.arrow(226, 101, 294, 101, INK, 1.7)
    f.line(20, 164, 500, 164)
    f.text(260, 190, "KEEP ONLY THE NONZERO TERMS", 10, FAINT, B)
    for x, s in [(94, "L0"), (186, "L1"), (328, "R0"), (420, "R2")]:
        f.node(x, 227, s, r=17)
    for x, s in [(140, "+"), (246, "="), (374, "+")]:
        f.text(x, 233, s, 20)
    for x in (294, 396):
        f.text(x, 233, 2, 16, BROWN, B)
    f.text(260, 277, "Subtract the brown side. The four terms now add to zero.", 12)


def pair_tests(f):
    labels = [name for i in range(4) for name in (f"L{i}", f"R{i}")]
    watches = path(range(4), range(4))
    f.line(260, 13, 260, 211)
    f.line(15, 218, 505, 218)
    f.text(260, 236, "PATH B     Each dot on green gives one green edge.", 11, INK, B)
    for center, weight, title in [
        (130, 1, "Add L0 and L1"),
        (390, -1, "Subtract L1 from L0"),
    ]:
        inputs = (1, weight, 0, 0)
        outputs = transform(inputs)
        changes = cell_changes(inputs)
        selected = {f"{side}{i}" for side, i in support(inputs)}
        f.text(center, 24, title, 14, INK, B)
        f.text(center-88, 63, "Input", 10.5, BLUE, B)
        f.text(center+83, 63, "Output", 10.5, BROWN, B)
        for j in range(2):
            x = center-29+48*j
            f.text(x, 43, f"L{j}", 11, BLUE, B)
            f.rect(x-22, 48, 44, 22, BLUE, 3)
            f.text(x, 63, number(inputs[j]), 12, WHITE, B)
        for i, value in enumerate(outputs):
            y = 87+27*i
            f.text(center-88, y+4, f"R{i}", 11, BROWN, B)
            for j in range(2):
                x = center-29+48*j
                f.rect(x-22, y-12, 44, 24, MINT if changes[i][j] else WHITE, 2)
                f.text(x, y+5, "+" if H[i][j] == 1 else "−", 15, INK, B)
                if i in watches[j]:
                    f.dot(x+15, y-6, 4 if changes[i][j] else 3.3, GREEN if changes[i][j] else INK)
            f.rect(center+64, y-12, 38, 24, BROWN if value else WHITE, 3)
            f.text(center+83, y+4, number(value), 12, WHITE if value else FAINT, B)
        f.text(center-11, 204, "L0 + L1" if weight == 1 else "L0 − L1", 12.5, BLUE, B, "right")
        f.text(center, 204, "=", 12.5, INK, B)
        f.text(center+11, 204, " + ".join(f"{v}R{i}" for i, v in enumerate(outputs) if v),
               12.5, BROWN, B, "left")
        f.chain(labels, selected, center-108.5, 262, 31, r=11.5)
        edges = [f"{a}–{b}" for a, b in zip(labels, labels[1:]) if a in selected and b in selected]
        f.text(center, 296, " and ".join(edges), 12, GREEN, B)


def kept_square(f, y, with_dots=False):
    """Bring back the same cut and signs when a path chooses the watched cells."""
    side = 112
    keep = side * 1609 / 2048
    f.rect(19, y+3, side, side, "#D2DEE5")
    f.rect(19, y+3, keep, keep, SKY)
    f.line(19+keep, y+3, 19+keep, y+3+keep, BLUE, 1.5)
    f.line(19, y+3+keep, 19+keep, y+3+keep, BLUE, 1.5)
    f.text(19+keep/2, y+38, "KEEP", 9.5, BLUE, B)
    f.text(19+keep/2, y+57, "1,609 × 1,609", 10.2, INK, B)
    f.text(75, y+131, "2,048 × 2,048", 10, FAINT, B)
    f.arrow(139, y+58, 161, y+58, BLUE, 1.5)
    f.text(227, y+11, "FIRST TWO COLUMNS", 9.5, INK, B)
    watches = path(range(4), range(4))
    for j, x in enumerate((237, 273)):
        f.text(x, y+29, f"L{j}", 11, BLUE, B)
        for i, offset in ((0, 46), (1, 73), (1608, 117)):
            if j == 0:
                f.text(212, y+offset+4, f"R{i}", 10.5, BROWN, B, "right")
            f.rect(x-16, y+offset-12, 32, 24, WHITE, 2)
            f.text(x, y+offset+5, "+" if walsh(i, j) == 1 else "−", 14, INK, B)
            if with_dots and i in watches[j]:
                f.dot(x+10, y+offset-7, 3.2, INK)
        for k in (-1, 0, 1):
            f.dot(x, y+95+4*k, 1.1, FAINT)
    f.line(306, y+2, 306, y+131)


def build(f):
    for n, cx, cell in ((2, 55, 25), (4, 205, 22), (8, 410, 15)):
        f.text(cx, 19, f"{n} × {n}", 11.5, INK, B)
        for i in range(n):
            for j in range(n):
                x = cx + (j - (n-1)/2)*cell
                y = 89 + (i - (n-1)/2)*cell
                reverse = n > 2 and min(i, j) >= n//2
                f.rect(x-cell/2+0.6, y-cell/2+0.6, cell-1.2, cell-1.2,
                       ROSE if reverse else WHITE, 1.5)
                size = 11 if n == 8 else 14
                f.text(x, y+size*.34, "+" if walsh(i, j) == 1 else "−",
                       size, RED if reverse else INK, B)
        if n > 2:
            half = n * cell / 2
            f.line(cx, 89-half, cx, 89+half, FAINT, 1)
            f.line(cx-half, 89, cx+half, 89, FAINT, 1)
    f.arrow(104, 89, 137, 89, BLUE, 2)
    f.arrow(277, 89, 323, 89, BLUE, 2)
    f.rect(12, 159, 496, 26, INK, 4)
    f.text(260, 176, "Double eight more times to reach 2,048. Keep the blue square.", 11, WHITE, B)
    kept_square(f, 196)
    for y, title, first, second, color in (
            (215, "1,609 BLUE ARROWS", "Read down a column for", "its 1,609 coordinates.", BLUE),
            (281, "1,609 BROWN ARROWS", "Take one unit step along", "the axis named by a row.", BROWN)):
        f.text(321, y, title, 10.5, color, B, "left")
        f.text(321, y+19, first, 11.5, INK, F, "left")
        f.text(321, y+35, second, 11.5, INK, F, "left")


def cut(f):
    f.text(16, 17, "THREE CUTS OF OUR 4 × 4 TABLE", 10, INK, B, "left")
    f.text(504, 17, "In binary, 0, 1, 2, 3 become 00, 01, 10, 11.", 10.5, FAINT, F, "right")
    f.text(16, 33, "A Walsh sign is minus if the labels share a 1 in an odd number of positions, plus otherwise.",
           10.5, INK, F, "left")
    f.line(14, 40, 506, 40)
    for x in (174, 346):
        f.line(x, 48, x, 193)
    table = [["+" if a == 1 else "−" for a in row] for row in H]
    for center, labels, col, color, title, caption in [
        (87, (0, 3), ROSE, RED, "Keep 0 and 3", "2 × 2  ·  No basis"),
        (260, (0, 1), SKY, BLUE, "Keep 0 and 1", "2 × 2  ·  Basis"),
        (433, (0, 1, 2), SKY, BLUE, "Keep 0, 1 and 2", "3 × 3  ·  Basis"),
    ]:
        f.text(center, 58, title, 11, color, B)
        x = center-33
        for k in range(4):
            f.text(x+10+k*22, 74, f"{k:02b}", 10, FAINT)
            f.text(x-12, 95+22*k, f"{k:02b}", 10, FAINT)
        f.matrix(x, 81, table, 22, lambda i, j: col if i in labels and j in labels else WHITE)
        f.text(center, 188, caption, 10.5, color, B)
    f.line(14, 198, 506, 198)
    f.text(16, 222, "Why isn’t 3 × 3 enough?", 11, INK, B, "left")
    f.chain(["L0", "R0", "L1", "R1", "L2", "R2"], None, 190, 218, 34, r=12)
    f.text(447, 214, "This path covers", 11, INK)
    f.text(447, 228, "all nine circuits.", 11, INK)


def endpoint(f, amounts):
    """Show the Walsh arrows and the endpoint before asking for the inputs back."""
    _, (_, _, _, outputs) = inclusion_example(amounts)
    n = len(amounts)
    xs = [88+40*j for j in range(n)]
    f.text(36, 49, "Input", 11, BLUE, B)
    f.text(331, 29, "READ ACROSS", 10, FAINT, B)
    f.text(331, 49, "Add the signed amounts", 11.5, INK)
    f.text(467, 49, "Output", 11, BROWN, B)
    for j, amount in enumerate(amounts):
        x = xs[j]
        f.text(x, 21, f"L{j}", 11, BLUE, B)
        f.rect(x-18, 30, 36, 26, BLUE, 3)
        f.text(x, 48, amount, 14, WHITE, B)
    for i, result in enumerate(outputs):
        y = 77+30*i
        f.text(36, y+4, f"R{i}", 11, BROWN, B)
        terms = []
        for j, amount in enumerate(amounts):
            sign = H[i][j]
            f.rect(xs[j]-18, y-13, 36, 26, WHITE if sign == 1 else ROSE, 2)
            f.text(xs[j], y+5, "+" if sign == 1 else "−", 15, INK if sign == 1 else RED, B)
            terms.append(("" if j == 0 else " + " if sign == 1 else " − ") + str(amount))
        f.text(331, y+5, "".join(terms), 14, INK, B)
        f.arrow(412, y, 434, y, FAINT, 1.6)
        f.rect(447, y-13, 40, 26, BROWN, 3)
        f.text(467, y+5, number(result), 14, WHITE, B)
    return outputs


def output_pairs(outputs):
    """Show the same two half-differences and one average in both cuts."""
    for i, j, sign, label in [(0, 1, -1, "L1"), (0, 2, -1, "L2"), (1, 2, 1, "L0")]:
        op = "−" if sign < 0 else "+"
        a, b = outputs[i], outputs[j]
        value = Fraction(a + sign*b, 2)
        yield f"(R{i} {op} R{j}) ÷ 2", label, f"({number(a)} {op} {number(b)}) ÷ 2 = {number(value)}"


def backward(f):
    outputs = endpoint(f, (4, 1, 2))
    f.line(15, 161, 505, 161)
    f.text(260, 182, "HIDE THE INPUT. WHICH BLUE AMOUNT SURVIVES EACH TIME?", 10.5, INK, B)
    for x in (173, 347):
        f.line(x, 195, x, 251)
    for x, (choice, label, how) in zip((86, 260, 434), output_pairs(outputs)):
        f.text(x, 209, choice, 11.8, BROWN, B)
        f.node(x-50, 234, label, r=12)
        f.text(x+16, 238, how, 11.8, BLUE, B)


def overlap(f):
    outputs = endpoint(f, (4, 1, 2, 3))
    f.line(15, 191, 505, 191)
    for x, title in [(78, "COMBINE OUTPUTS"), (194, "3 ARROWS"),
                     (308, "4 ARROWS"), (439, "NEW RESULT")]:
        f.text(x, 209, title, 10, INK, B)
    for x in (148, 240, 376):
        f.line(x, 200, x, 301)
    for i, (choice, label, how) in enumerate(output_pairs(outputs)):
        y = 229 + i*29
        f.text(78, y+4, choice, 11.8, BROWN, B)
        f.node(194, y, label, r=11.5)
        f.node(280, y, label, r=11.5)
        f.text(308, y+5, "−" if label == "L0" else "+", 14, INK, B)
        f.node(336, y, "L3", r=11.5)
        f.text(439, y+4, how, 11.6, BLUE, B)


def read_labels(f):
    """Apply the signs of L3 to the first four rows, then show the last label's rows."""
    rows = signed_rows(3)
    xs = [115 + 49*i + (13 if i >= 4 else 0) for i in range(8)]
    f.text(46, 21, "ROWS", 10, FAINT, B)
    f.text(189, 21, "FIRST FOUR COLUMNS", 10, INK, B)
    f.text(398, 21, "FOUR MORE COLUMNS", 10, INK, B)
    f.line(293, 10, 293, 178)
    for i, x in enumerate(xs):
        f.text(x, 40, f"L{i}", 11, BLUE, B)
        f.text(x, 54, f"{i:03b}", 10.5, BLUE if i & 3 == 3 else FAINT, B if i & 3 == 3 else F)
    totals = [0] * len(xs)
    for j, (row, sign) in enumerate(rows):
        y = 70 + 22*j
        f.text(21, y+4, f"{row:02b}", 10, FAINT)
        f.text(59, y+4, ("+" if sign > 0 else "−") + f" R{row}", 11.5, BROWN, B)
        for i, x in enumerate(xs):
            term = sign * walsh(row, i)
            totals[i] += term
            f.rect(x-22, y-9, 44, 18, SKY if i & 3 == 3 else WHITE, 2)
            f.text(x, y+4, "+1" if term > 0 else "−1", 11, BLUE if term > 0 else RED, B)
    f.line(14, 151, 506, 151)
    f.text(46, 169, "Sum", 11.5, INK, B)
    for x, total in zip(xs, totals):
        if total:
            f.rect(x-22, 155, 44, 19, BLUE, 3)
        f.text(x, 169, total, 12, WHITE if total else FAINT, B)

    f.line(14, 184, 506, 184)
    last = 1608
    f.text(16, 206, "Label 1,608", 11.5, BLUE, B, "left")
    for i, bit in enumerate(f"{last:b}"):
        x = 119 + 19*i
        f.rect(x-8, 192, 16, 19, BLUE if bit == "1" else WHITE, 2)
        f.text(x, 206, bit, 11, WHITE if bit == "1" else FAINT, B)
    f.text(420, 206, "2 × 2 × 2 × 2 = 16 rows", 11.2, INK, B)
    for y, weight, label in [(232, 1, "Add"), (255, -1, "Subtract")]:
        f.text(16, y, label, 11, INK, B, "left")
        selected = [row for row, sign in signed_rows(last) if sign == weight]
        for i, row in enumerate(selected):
            f.text(105 + 54*i, y, f"R{row}", 10.3, BROWN, B)


def groups(f):
    z, (inputs, sums, scaled, outputs) = inclusion_example((4, 1, 2, 3))
    xs = [161, 201, 241, 281]
    f.text(36, 34, "Input", 11, BLUE, B)
    f.text(96, 34, "Label", 11, INK, B)
    f.text(221, 18, "Z    ·    READ DOWN", 10, INK, B)
    f.text(412, 19, "THEN READ ACROSS", 10, INK, B)
    f.text(412, 37, "Add the scaled numbers", 11, BROWN, B)
    f.line(310, 12, 310, 233)
    for j, x in enumerate(xs):
        f.text(x, 37, f"{j:02b}", 10.5, INK, B)
    for i, row in enumerate(z):
        y = 56+26*i
        f.rect(17, y-11, 38, 22, BLUE, 3)
        f.text(36, y+4, inputs[i], 12.5, WHITE, B)
        f.text(96, y+4, f"L{i}  ({i:02b})", 10.5, BLUE, B)
        for j, bit in enumerate(row):
            f.rect(xs[j]-18, y-11, 36, 22, SKY if bit else WHITE, 2)
            f.text(xs[j], y+4, bit, 12, BLUE if bit else FAINT, B if bit else F)
        terms = str(scaled[0])
        for j in range(1, len(row)):
            if row[j]:
                terms += (" − " if scaled[j] < 0 else " + ") + str(abs(scaled[j]))
        f.text(330, y+4, f"R{i}", 10.5, BROWN, B)
        f.text(424, y+4, terms + (" = " + str(outputs[i]) if i else ""), 11.1, INK, B)
    f.line(15, 152, 505, 152)
    factors = [(-2)**j.bit_count() for j in range(4)]
    for y, label, values, color in [(169, "Subtotal", sums, BLUE), (195, "Multiply by", factors, INK),
                                     (221, "Scaled number", scaled, BROWN)]:
        f.text(19, y+4, label, 11, color, B, "left")
        for x, value in zip(xs, values):
            f.rect(x-18, y-11, 36, 22, SAND if color == BROWN else WHITE, 2)
            f.text(x, y+4, number(value), 12.2, color, B)
    f.text(413, 174, "Take column 01.", 11, BLUE, B)
    f.text(413, 197, "L1 and L3 give 1 + 3 = 4.", 11.5, INK)
    f.text(413, 222, "4 × (−2) = −8", 12.5, BROWN, B)


def shared_bits(f):
    """Compare each group sum with the Walsh entry for the very same step."""
    z, (_, _, scaled, outputs) = inclusion_example((0, 0, 0, 0, 0, 0, 0, 1))
    xs = [105+38*j for j in range(8)]
    f.text(44, 22, "OUTPUT", 10, FAINT, B)
    f.text(238, 22, "ONE STEP ALONG L7    ·    GROUPS THAT COUNT IT", 10, BLUE, B)
    f.text(422, 22, "SUM", 10, BROWN, B)
    f.text(481, 22, "WALSH", 10, INK, B)
    for j, x in enumerate(xs):
        f.text(x, 45, f"{j:03b}", 10.5, INK, B)
    previous = set()
    for line, i in enumerate((0, 1, 3, 7)):
        y = 67+31*line
        f.text(44, y+4, f"R{i}  ({i:03b})", 11, BROWN, B)
        used = {j for j, bit in enumerate(z[i]) if bit}
        for j, x in enumerate(xs):
            if j not in used:
                continue
            new = line > 0 and j not in previous
            f.rect(x-17, y-13, 34, 26, SAND if new else SKY, 3)
            f.text(x, y+4, number(scaled[j]), 12, BROWN if new else BLUE, B)
        previous = used
        for x, value, color in [(422, outputs[i], BROWN), (481, walsh(i, 7), INK)]:
            f.rect(x-22, y-13, 44, 26, color, 3)
            f.text(x, y+4, number(f"{value:+d}"), 12, WHITE, B)
    f.rect(46, 190, 16, 13, SKY, 2)
    f.text(70, 201, "Start with these terms.", 11, INK, F, "left")
    f.rect(231, 190, 16, 13, SAND, 2)
    f.text(255, 201, "Add a copy of each one times −2.", 11, INK, F, "left")


def votes(f):
    kept_square(f, 10, with_dots=True)
    f.text(413, 24, "ONE POSSIBLE START", 10, INK, B)
    f.chain(["L0", "R0", "L1", "R1"], None, 345, 50, 39, r=13)
    f.text(483, 54, "…", 14, FAINT, B)
    f.text(323, 85, "The dot in L0", 10.5, BLUE, B, "left")
    f.text(323, 101, "R0    + and +    match", 11, INK, F, "left")
    f.text(323, 122, "The extra dot in L1", 10.5, BLUE, B, "left")
    f.text(323, 138, "R1    + and −    differ", 11, INK, F, "left")
    f.rect(12, 151, 496, 26, INK, 4)
    f.text(100, 168, "0 = match    1 = difference", 10.5, WHITE, B)
    f.text(353, 168, "In B, C and E,   1 = yes    0 = no", 10.5, WHITE, B)
    for x, name, meaning in [
            (100, "Dots in x", "one bit per row"), (230, "B", "Always match?"),
            (339, "C", "Always differ?"), (448, "E = B + C", "All bits alike?")]:
        f.text(x, 194, name, 11, INK, B)
        f.text(x, 208, meaning, 10, FAINT)
    for i, bits in enumerate([(0,), (1,), (0, 0), (1, 1), (0, 1), (1, 0)]):
        y = 225 + i*23
        f.line(16, y-11.5, 504, y-11.5, FAINT if i == 2 else LINE, 0.8)
        if i in (0, 2):
            f.text(22, y+4, "1 dot" if i == 0 else "2 dots", 10.5, FAINT, B, "left")
        for j, b in enumerate(bits):
            x = 110 if len(bits) == 1 else 96+j*28
            f.rect(x-10, y-9.5, 20, 19, MINT if b == 0 else SAND, 3)
            f.text(x, y+4, b, 11.5, GREEN if b == 0 else BROWN, B)
        matches, differs = int(not any(bits)), int(all(bits))
        for x, v in zip((230, 339, 448), (matches, differs, matches ^ differs)):
            f.text(x, y+4, v, 12, INK if v else FAINT, B if v else F)


def identity(f):
    graph = path(range(4), range(4))
    f.text(260, 25, "THE FOUR-COLUMN PATH THAT WORKED", 10, FAINT, B)
    for k, name in enumerate(("B", "C")):
        matrix = [[int(all((H[y][x] != H[y][z]) == bool(k) for y in graph[x]))
                   for z in range(4)] for x in range(4)]
        flipped = list(zip(*matrix))
        result = [[a*b for a, b in zip(row, col)] for row, col in zip(matrix, flipped)]
        assert result == [[int(not k and x == z) for z in range(4)] for x in range(4)]
        y = 38 + k*102
        for x, rows, text in zip((48, 224, 400), (matrix, flipped, result),
                                 (name, "Flip " + name, ["Identity", "All zero"][k])):
            f.matrix(x, y+16, rows, 18, lambda i, j: MINT if rows[i][j] else WHITE)
            f.text(x+35, y+10, text, 10, INK, B)
        f.text(171, y+59, "×", 22, FAINT)
        f.text(347, y+59, "=", 22, FAINT)
    f.line(23, 241, 497, 241)
    f.text(260, 267, "E × flip(B)  +  C × flip(E)  =  Identity", 15, INK, B)
    f.text(260, 292, "The extra C × flip(B) occurs twice. Two copies add to zero.", 11, GREEN, F)


def bit_rows(f):
    xs = (266, 330, 394, 458)
    f.text(25, 27, "Compare with L0", 12, INK, B, "left")
    for j, x in enumerate(xs):
        f.text(x, 26, "L" + str(j), 12, BLUE, B)
        f.text(x, 47, f"{j:02b}", 10, FAINT, F)
    t, u = [[int(H[y][z] != H[y][0]) for z in range(4)] for y in (1, 2)]
    for i, (name, op, color, shade) in enumerate([
            ("Row 1", "t", BLUE, SKY), ("Row 2", "u", BLUE, SKY),
            ("C", "tu", BROWN, SAND), ("B", "(1 + t)(1 + u)", BROWN, SAND),
            ("E", "B + C", GREEN, MINT)]):
        y = [74, 109, 157, 192, 239][i]
        f.text(27, y+5, name, 13, color, B, "left")
        f.text(115, y+5, op, 13, INK, F, "left")
        for j, x in enumerate(xs):
            a, b = t[j], u[j]
            digit = (a, b, a*b, (1-a)*(1-b), 1 ^ a ^ b)[i]
            f.rect(x-25, y-14, 50, 28, shade if digit else WHITE, 3)
            f.text(x, y+5, digit, 14, color if digit else FAINT, B if digit else F)
    for y in (133, 215):
        f.line(20, y, 500, y)
    f.text(260, 291, "The same E with no products      1111  +  0101  +  0011  =  1001", 12, GREEN, B)


def rank(f):
    f.text(28, 29, "WHAT CAN A ROW USE?", 10, FAINT, B, "left")
    f.text(495, 29, "Each dot is one building block.", 10, FAINT, F, "right")
    for x, title, total, shade in [(78, "Constant", 1, GREEN), (238, "Single bits", 11, BLUE),
                                   (412, "Pairs of bits", 55, BROWN)]:
        f.text(x, 62, title, 12, INK, B)
        f.text(x, 190, total, 27, shade, TIT)
    f.dot(78, 117, 4, GREEN)
    for j in range(11):
        f.dot(183+j*11, 117, 3.5, BLUE)
    for i in range(10):
        for j in range(10-i):
            f.dot(367 + j*10 + i*5, 78 + i*8.5, 3.2, BROWN)
    f.line(151, 46, 151, 190)
    f.line(325, 46, 325, 190)
    f.rect(20, 207, 480, 39, SKY, 5)
    f.rect(20, 254, 480, 39, MINT, 5)
    for y, name, count, reason, color in [(232, "B or C", "1 + 11 + 55 = 67", "All three kinds", BLUE),
                                           (279, "E", "1 + 11 = 12", "Pairs cancel", GREEN)]:
        f.text(34, y, name, 13, color, B, "left")
        f.text(212, y, count, 14, color, B)
        f.text(482, y, reason, 11, color, F, "right")


def first_limit(f):
    """Compare the full table and the two-product bound on one linear scale."""
    f.text(35, 24, "BITS", 10.5, FAINT, B)
    f.text(105, 24, "COLUMNS", 10.5, BLUE, B)
    f.text(224, 24, "RANK LIMIT", 10.5, BROWN, B)
    for x, label, color in ((312, "Columns", BLUE), (415, "Limit", BROWN)):
        f.rect(x, 16, 18, 7, color, 1)
        f.text(x+25, 24, label, 10.5, INK, B, "left")
    f.line(15, 35, 505, 35)
    for i, bits in enumerate(range(8, 13)):
        y = 57 + 42*i
        columns = 2**bits
        linear, quadratic, bound = rank_limit(bits)
        if bits == 11:
            f.rect(9, y-20, 502, 40, MINT, 5)
        face = B if bits == 11 else F
        f.text(35, y+4, bits, 13, INK, face)
        f.text(132, y+4, f"{columns:,}", 13, BLUE, B, "right")
        f.text(240, y+4, f"2 × {linear} × {quadratic} =", 11.5, INK, face, "right")
        f.text(294, y+4, f"{bound:,}", 13, BROWN, B, "right")
        for offset, value, color in ((-10, columns, BLUE), (2, bound, BROWN)):
            f.rect(312, y+offset, 190*value/4096, 8, color, 1)
    f.rect(10, 253, 500, 49, INK, 5)
    for x, amount, label in ((88, "1,608", "Limit at 11 bits"),
                             (260, "1,609", "First cut above it"),
                             (432, "2,048", "Full table")):
        f.text(x, 275, amount, 17, WHITE, B)
        f.text(x, 293, label, 10.5, WHITE)
    for x in (174, 346):
        f.text(x, 283, "<", 18, WHITE, B)


def extra(f):
    f.rect(0, 0, 520, 171, INK, 8)
    f.text(260, 26, "THE TWO PRODUCTS CAN SUPPLY AT MOST 1,608", 10.5, WHITE, B)
    for k, color in enumerate(("#A1D9FA", "#FEC974")):
        start = 21 + k*224
        for i in range(12):
            for j in range(67):
                f.dot(start + j*3.1, 46+5*i, 1.13, color)
        f.text(start+102, 136, "12 × 67 = 804", 14, color, B)
    f.dot(485, 75, 13, WHITE)
    f.dot(485, 75, 7, RED)
    f.text(484, 114, "One", 11, WHITE, B)
    f.text(484, 129, "short", 11, WHITE, B)
    f.text(260, 201, "A LARGER TABLE STILL HAS THE SAME PROBLEM", 10, FAINT, B)
    for y, label, digit in [(230, "Row 0", 0), (261, "Row 2,048", 1)]:
        f.text(127, y+5, label, 12, INK, B, "right")
        for i in range(12):
            x = 162+i*26
            f.rect(x-11, y-11, 22, 22, SKY if i else SAND, 3)
            f.text(x, y+4, 0 if i else digit, 12, BLUE if i else BROWN, B)
    f.text(260, 298, "These rows differ only above the eleven bits used in the test.", 11)


ARTWORK = [midnight, changing_cells, table, arrows, paths, bridge, pair_tests, build, cut, backward,
           overlap, read_labels, groups, shared_bits, votes, identity, bit_rows, rank, first_limit, extra]
SECTIONS = ["THE NEW YEAR", "THE FIRST QUESTION", "THE SIGNING QUESTION", "TWO BASES", "THE PATH",
            "THE CORRESPONDENCE", "THE PAIR TEST", "THE CONSTRUCTION", "THE CUT", "THE BASIS",
            "THE FOURTH ARROW", "READING THE LABELS", "THE GROUPS", "THE LARGER CUT",
            "ONE PAIR TEST, TWO QUESTIONS",
            "THE IDENTITY", "A WORKED EXAMPLE", "THE RANK BOUND", "THE TWO COUNTS",
            "THE CONTRADICTION"]


def paragraph(c, text, top, size, leading, color=INK, links=None):
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", escape(text))
    # Vera has no superscript plus glyph for the two properties on the last page.
    text = text.replace("⁺", "<super>+</super>")
    if links:
        def link(m):
            return f'<a href="{links[m[2]]}" color="{BLUE}"><u>{m[1]}</u></a>'
        text = re.sub(r"\[([^\]]+)\]\[(\w+)\]", link, text)
    style = ParagraphStyle("body", fontName=F, fontSize=size, leading=leading,
                           textColor=HexColor(color), splitLongWords=False)
    p = Paragraph(text, style)
    _, h = p.wrap(WIDTH, HEIGHT)
    p.drawOn(c, LEFT, HEIGHT-top-h)
    return top + h


def figure_box(artwork):
    if artwork is midnight:
        return TIMELINE_TOP, TIMELINE_HEIGHT
    if artwork is changing_cells:
        return CHANGES_TOP, ART
    if artwork is build:
        return 226, 338
    if artwork is votes:
        return 207, 360
    if artwork is cut:
        return 289, 238
    if artwork is backward:
        return 274, 263
    if artwork is overlap:
        return 186, 310
    if artwork is read_labels:
        return 214, 269
    if artwork is groups:
        return 264, 242
    if artwork is shared_bits:
        return 214, 221
    return TOP, ART


def render_page(c, page, part, links):
    before, after = part.strip().split("\n\n![")
    head, *intro = before.split("\n\n")
    art, *outro, foot = after.strip().split("\n\n")
    figure = DRAFTS / art.split("](")[1].removesuffix(")")
    title = head.lstrip("# ")
    c.bookmarkPage(str(page))
    c.addOutlineEntry(title, str(page))
    c.setFillColor(HexColor(WHITE))
    c.rect(0, 0, W, HEIGHT, stroke=0, fill=1)
    c.setFillColor(HexColor(INK))
    c.setFont(B, 10)
    c.drawString(LEFT, HEIGHT-39, "SUFFICIENT WORK")
    c.setFillColor(HexColor(BLUE))
    c.drawRightString(W-LEFT, HEIGHT-39, SECTIONS[page])
    c.setStrokeColor(HexColor(LINE))
    c.line(LEFT, HEIGHT-53, W-LEFT, HEIGHT-53)
    c.setFillColor(HexColor(INK))
    lines = title.replace(", ", ",\n", 1).splitlines() if ARTWORK[page] is pair_tests else [title]
    if ARTWORK[page] is backward:
        lines = title.replace("that all", "that\nall", 1).splitlines()
    size = min(37, 37*WIDTH/max(pdfmetrics.stringWidth(line, TIT, 37) for line in lines))
    c.setFont(TIT, size)
    for i, line in enumerate(lines):
        c.drawString(LEFT, HEIGHT-(98 if len(lines) == 1 else 83+29*i), line)
    art_top, art_height = figure_box(ARTWORK[page])
    top = 126 if len(lines) > 1 else 115
    if ARTWORK[page] is backward:
        top = 121
    if page == 0:
        top = paragraph(c, intro.pop(0).strip("*"), 112, 11.2, 16, BLUE) + 24
    for i, s in enumerate(intro):
        if ARTWORK[page] in (cut, backward, overlap, read_labels, groups, shared_bits):
            top = paragraph(c, s, top + (5 if i else 0), 12, 16)
            continue
        if i and ARTWORK[page] is changing_cells:
            top = paragraph(c, s, top+8, 12, 17.6)
            continue
        if i and ARTWORK[page] in (bridge, build, votes):
            top += 6
        top = paragraph(c, s, top, 12.6, 18.6) + (16 if page == 0 else 0)
    if top > art_top-10:
        raise ValueError((title, "opening runs into figure", top))

    c.saveState()
    c.translate(LEFT, HEIGHT-art_top-ART)
    c.setLineCap(1)
    f = Figure(c)
    if page != 0:
        f.rect(0, 0, WIDTH, art_height, PAPER, 8)
    ARTWORK[page](f)
    c.restoreState()

    figure_gap, paragraph_gap, leading = (34 if page == 0 else 20), 12, 17.6
    if ARTWORK[page] is changing_cells:
        figure_gap, paragraph_gap = 13, 8
    elif ARTWORK[page] is pair_tests:
        figure_gap, paragraph_gap = 15, 8
    elif ARTWORK[page] in (paths, bridge, cut, extra):
        figure_gap, paragraph_gap, leading = 10, 5, 15
    elif ARTWORK[page] in (backward, read_labels, build, votes, identity, bit_rows):
        figure_gap, paragraph_gap, leading = 10, 5, 15.5
    elif len(outro) >= 4:
        figure_gap, paragraph_gap = 14, 6
    top = art_top + art_height + figure_gap
    for s in outro:
        top = paragraph(c, s, top, 12, leading) + paragraph_gap
    if top > 734:
        raise ValueError((title, "body runs into notes", top))
    c.line(LEFT, 62, W-LEFT, 62)
    if paragraph(c, foot.strip("*"), 745, 9.1, 13, FAINT, links) > 770:
        raise ValueError("Footer too long")
    c.setFillColor(HexColor(FAINT))
    c.setFont(B, 9.5)
    c.drawRightString(W-LEFT, 35, f"{page+1:02} / {len(ARTWORK)}")
    c.showPage()
    return figure


def main():
    text, notes = GUIDE.read_text().split("\n---\n")
    links = dict(re.findall(r"^\[(\w+)\]: (\S+)", notes, re.M))
    with TemporaryDirectory() as tmp:
        pdf = Path(tmp) / GUIDE.with_suffix(".pdf").name
        c = Canvas(str(pdf), pagesize=(W, HEIGHT), invariant=1, pageCompression=1,
                   initialFontName=F)
        c.setCreator("Sufficient Work")
        c.setTitle("A circuit before midnight")
        c.setAuthor("Robert Thomas Collins")
        c.setSubject("An illustrated guide to two bases with no alternating path covering all circuits")
        parts = re.split(r"\n(?=## )", text)
        if len(parts) != len(ARTWORK):
            raise ValueError("The guide and the figures are out of sync")
        figures = [render_page(c, index, part, links) for index, part in enumerate(parts)]
        c.save()
        # Export the same vector artwork for readers on GitHub.
        for i, figure in enumerate(figures, start=1):
            top, height = figure_box(ARTWORK[i-1])
            subprocess.run(["pdftoppm", "-png", "-r", "216", "-f", str(i), "-l", str(i),
                            "-x", str(3*LEFT), "-y", str(3*top), "-W", str(3*WIDTH),
                            "-H", str(3*height), str(pdf), str(Path(tmp)/"fig")], check=True)
            figure.parent.mkdir(exist_ok=True)
            figure.write_bytes((Path(tmp) / f"fig-{i:02}.png").read_bytes())
        GUIDE.with_suffix(".pdf").write_bytes(pdf.read_bytes())


if __name__ == "__main__":
    main()
