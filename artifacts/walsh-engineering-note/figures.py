"""Create two vector diagrams for the engineering note."""
from pathlib import Path
from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen.canvas import Canvas

OUT = Path(__file__).parent / 'tmp' / 'pdfs'
OUT.mkdir(parents=True, exist_ok=True)
INK, GRAY, RULE = map(HexColor, ['#122F41', '#405B6A', '#CCDADE'])
TEAL, FAINT = map(HexColor, ['#00685F', '#F0F5F5'])
CORAL, PALE = map(HexColor, ['#A63B13', '#FCE5D6'])
WATCH = ({0, 2}, {0, 2}, {1, 3}, {1, 3})
H = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
G = tuple((b, a, c, d) for a, b, c, d in H)
CHANGED = {(x, y) for x in range(4) for y in range(4) if H[y][x] != G[y][x]}
assert CHANGED == {(0, 1), (1, 1), (0, 3), (1, 3)}
assert all(y not in WATCH[x] for x, y in CHANGED)
assert G == (H[0], tuple(-a for a in H[3]), H[2], tuple(-a for a in H[1]))


def label(c, x, y, s, pt=10, color=INK, bold=False, center=False):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica', pt)
    c.setFillColor(color)
    (c.drawCentredString if center else c.drawString)(x, y, s)


def cell(c, x, y, checked, changed, value):
    c.setFillColor(TEAL if checked else PALE if changed else FAINT)
    c.roundRect(x-14, y-9.2, 28, 18.4, 1.4, stroke=0, fill=1)
    c.setLineWidth(1.45)
    if changed:
        c.setStrokeColor(CORAL)
        c.line(x-13.6, y-8.7, x+13.6, y-8.7)
    c.setStrokeColor(white if checked else CORAL if changed else INK)
    c.line(x-3.5, y, x+3.5, y)
    if value == 1:
        c.line(x, y-3.5, x, y+3.5)


def tables():
    c = Canvas(str(OUT/'tables.pdf'), pagesize=(480, 143), invariant=1)
    c.setTitle("Swapping two columns preserves all eight observed entries")
    for start, table, caption in [(28,H,'Reference'), (204,G,'After swapping 0 and 1')]:
        label(c, start+46.5, 128, caption, 10.5, INK, True, True)
        for i in range(4):
            label(c, start+31*i, 110, str(i), 9, GRAY, False, True)
            label(c, start-25, 92-21*i, str(i), 9, GRAY, False, True)
        for y, row in enumerate(table):
            for x, v in enumerate(row):
                cell(c, start+x*31, 95-y*21, y in WATCH[x], (x,y) in CHANGED and table==G, v)
    c.setStrokeColor(GRAY)
    c.setLineWidth(1.25)
    c.line(145, 63.5, 161, 63.5)
    c.line(157, 67.5, 161, 63.5)
    c.line(157, 59.5, 161, 63.5)
    c.setLineWidth(0.65)
    c.setStrokeColor(RULE)
    c.line(333, 21, 333, 132)
    for y,checked,changed,title,line in [(110,True,False,'8 checked','All eight signs match.'),
                                        (72,False,True,'4 changed','All four go unread.'),
                                        (34,False,False,'4 other cells','Unread and unchanged.')]:
        cell(c, 361, y, checked, changed, 1)
        label(c, 383, y+2, title, 9.7, INK, True)
        label(c, 383, y-10, line, 8.5, GRAY)
    label(c, 0, 3, 'Column numbers run across the top. Row numbers run down the left. Both tables are Hadamard matrices.', 9.3, GRAY)
    c.showPage()
    c.save()


def graph():
    c = Canvas(str(OUT/'graph.pdf'), pagesize=(480, 119), invariant=1)
    c.setTitle("The eight checks as edges, with a missed circuit")
    left = {0:30, 1:95, 2:170, 3:235}
    right = {0:30, 2:95, 1:170, 3:235}
    for x, rows in enumerate(WATCH):
        for y in rows:
            c.setLineWidth(1.6)
            c.setStrokeColor(TEAL)
            c.line(left[x], 90, right[y], 28)
    for prefix, pos, y, active in [('L',left,90,{0,1}), ('R',right,28,{1,3})]:
        for i,x in pos.items():
            selected = i in active
            c.setFillColor(PALE if selected else white)
            c.setStrokeColor(CORAL if selected else GRAY)
            c.setLineWidth(1.6 if selected else 0.8)
            c.circle(x,y,13.4,stroke=1,fill=1)
            if selected:
                c.setLineWidth(0.65)
                c.circle(x,y,16,stroke=1,fill=0)
            label(c, x, y-3.2, prefix+str(i), 9.6, CORAL if selected else INK, True, True)
    label(c, 273, 94, 'The same eight checks', 11, TEAL, True)
    label(c, 273, 77, 'Each line joins one column to a row', 10, GRAY)
    label(c, 273, 64, 'that we read in that column.', 10, GRAY)
    label(c, 273, 43, 'The missed circuit', 11, CORAL, True)
    label(c, 273, 26, 'No line connects two of the four', 10, GRAY)
    label(c, 273, 13, 'labels with double rings.', 10, GRAY)
    c.showPage()
    c.save()


if __name__ == '__main__':
    tables()
    graph()
