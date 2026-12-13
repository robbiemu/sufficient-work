"""Print the p95 comparison as SVG, or check it with --check. Standard library."""
from argparse import ArgumentParser
from pathlib import Path
from xml.sax.saxutils import escape

from tables import info, windows


def render():
    ink, grey = "#162c42", "#425d70"
    blue, green, amber = "#224d87", "#007b68", "#bc5216"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="624" viewBox="0 0 1000 624" role="img" aria-labelledby="title desc">',
           '<title id="title">P95 joint traffic savings against matched split</title>',
           '<desc id="desc">Nine windows of 384 calls. K/V and K/V with deferred source cost less at 32K and 64K, and more at 16K. The eager source reverses all 64K gains.</desc>',
           '<rect width="1000" height="624" fill="white"/>',
           '<g font-family="Helvetica, Arial, sans-serif">']
    add = out.append

    def text(x, y, label, size=16, color=ink, anchor="start", bold=False):
        weight = "bold" if bold else "normal"
        add(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}"'
            f' font-weight="{weight}">{escape(label)}</text>')

    def line(x, y, x2, y2, color, w=1):
        add(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{w}"/>')

    def mark(x, y, color):
        if color == blue:
            add(f'<rect x="{x-6:.2f}" y="{y-6}" width="12" height="12" rx="1" fill="{color}"/>')
        elif color == green:
            add(f'<circle cx="{x:.2f}" cy="{y}" r="6.8" fill="{color}"/>')
        else:
            add(f'<path d="M{x:.2f} {y-8} l8 8 -8 8 -8 -8 Z" fill="{color}"/>')

    text(28, 39, "P95 joint traffic savings against matched split", 26, bold=True)
    text(28, 66, "384 calls per window, including dense exits. Positive values mean fewer bytes.", 17, grey)
    items = [(40, blue, "K/V only"), (210, green, "K/V + deferred bits"), (487, amber, "K/V + eager bits")]
    for x, color, name in items:
        mark(x, 99, color)
        text(x+15, 105, name, 17, color, bold=True)
    for g in range(3):
        y = 145+141*g
        fill = "#f1f6fa" if g != 1 else "#fafafa"
        add(f'<rect x="16" y="{y}" width="968" height="131" rx="5" fill="{fill}"/>')
    for tick in (-12, -8, -4, 0, 4, 8, 12):
        x = 525 + 26*tick
        label = f"{tick:+d}%" if tick else "Tie"
        text(x, 135, label.replace("-", "−"), 15, grey, "middle", not tick)
        line(x, 145, x, 558, "#8496a5" if not tick else "#d7e1e7", 1.8 if not tick else 1)
    text(962, 135, "Deferred", 15, green, "end", True)
    for j, (name, data) in enumerate(windows(info("source"))):
        model, size = name.split()
        y = 168 + 141*(j//3) + 42*(j%3)
        if j%3 == 1:
            text(31, y+6, model, 17, bold=True)
        text(156, y+6, size, 16, grey, "end")
        p = data["p95"]
        values = [100*(1-p[key]/p["split_B"]) for key in ("joint_B", "deferred_joint_B", "eager_B")]
        assert -12 < values[2] <= values[1] <= values[0] < 12
        coords = [525+26*v for v in values]
        line(f"{coords[-1]:.2f}", y, f"{coords[0]:.2f}", y, "#93a6b4", 2.5)
        for x, color in zip(coords, (blue, green, amber)):
            mark(x, y, color)
        text(962, y+6, f"{values[1]:+.2f}%".replace("-", "−"), 16, green, "end", True)
    text(28, 583, "Each saving compares the two p95 byte totals. Split receives its marks for free.", 15, grey)
    text(28, 604, "Both omit the same 128 B norm line. The three nested windows share one growing cache.", 15, grey)
    out.extend(("</g>", "</svg>"))
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    if p.parse_args().check:
        if render() != Path(__file__).with_suffix(".svg").read_text():
            raise RuntimeError("regenerate the p95 figure")
        print("verified p95 figure")
    else:
        print(render(), end="")
