"""Regenerate the measured tables and a p95 chart from the verified summaries."""
from argparse import ArgumentParser
from xml.sax.saxutils import escape

from report import E, ROOT, SMALL, read


def row(*fields):
    return "| "+" | ".join(f"{x:,}" if isinstance(x, int) else x for x in fields)+" |"


def labels(case):
    return {"pg19": "PG-19", "ruler": "RULER", "nested": "Nested"}[case.split("-")[0]]


def tables(old, layout):
    rows = {"windows": [], "lifetime": [], "seeds": [], "publication": [], "oracle": []}
    for name, r in old["windows"].items():
        n = int(name.split("-")[-1])
        p = r["p95"]
        if n == 16384:
            a = layout["primary"]["nested" if name.startswith("nested") else name]
            q, wins = a["packed_p95"], a["wins"]
        else:
            q, wins = p["priced"], r["wins"]
        rows["windows"].append(row(labels(name), str(n//1024)+"K", p["old_priced"], p["priced"],
                                   q, p["split"], p["split"]-q, wins, r["dense"]))
    for case in SMALL:
        r = old["oracle"][case]
        rows["oracle"].append(row(labels(case), *(r[k]["joint_p95"] for k in ("frozen", "oracle", "ideal", "unit")),
                                  r["oracle"]["wins"]))
        a = layout["packets"][case]
        assert a["min_saving"] == a["max_saving"]
        rows["publication"].append(row(labels(case), a["added_writer_B"], a["added_resident_B"],
                                       a["min_saving"], a["query_saving"]-a["added_writer_B"]))
        for draw in (1, 2):
            r = layout["redraws"][f"{case}-{draw}"]
            rows["seeds"].append(row(labels(case), draw, r["short_p95"], r["packed_p95"],
                                     r["split_p95"], r["margin_p95"], r["wins"], r["dense"]))
    for name in ("pg19-16384", "pg19-32768", "pg19-65536", "ruler-16384", "ruler-32768", "ruler-65536",
                 "six_separate", "nested"):
        r = layout["lifecycle"][name]
        label = {"six_separate": "Six separate", "nested": "One nested"}.get(name)
        if label is None:
            label = labels(name)+" "+str(int(name.split("-")[1])//1024)+"K"
        rows["lifetime"].append(row(label, r["calls"], r["writer_fused_B"], r["query_incl_source_norm_B"],
                                    r["fused_B"], r["split_fused_B"], r["fused_saving_B"], r["wins"]))
    return {key: "\n".join(data) for key, data in rows.items()}


def chart(layout):
    # Connect the two p95 margins on a common absolute byte scale.
    ink, muted, base, new = "#132f41", "#455f70", "#a44313", "#006f65"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1024 610" width="1024" height="610" role="img" aria-labelledby="title desc">',
           '<title id="title">Savings against split at 16K, with paid random sources</title>',
           '<desc id="desc">Each row shows split p95 minus reader p95 over the same 384 queries. Positive margins favor the reader. The two layouts recover the same outputs. Each group has a paired tape and two new draws.</desc>',
           '<rect width="1024" height="610" fill="#fff"/>',
           '<g font-family="Helvetica,Arial,sans-serif">']
    add = out.append

    def text(x, y, label, size=16, color=ink, anchor="start", weight=400):
        add(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{escape(label)}</text>')

    def line(x, y, u, v, c="#c7d6db", w=1):
        add(f'<path d="M{x} {y}L{u} {v}" stroke="{c}" stroke-width="{w}"/>')

    def marker(x, y, color):
        if color == new:
            add(f'<circle cx="{x}" cy="{y}" r="6" fill="{color}"/>')
        else:
            add(f'<rect x="{x-5}" y="{y-5}" width="10" height="10" fill="{color}"/>')

    text(30, 41, "How much does the 16K layout save at p95?", 27, weight=700)
    text(30, 70, "Split p95 minus reader p95 in bytes. Each row includes 384 calls and all dense recoveries.", 17, muted)
    for x, label, color in ((37, "Short reader", base), (207, "Same reader with compressed first strings", new)):
        marker(x, 102, color)
        text(x+14, 108, label, 16, color, weight=600)
    text(989, 108, "Compressed saving", 15, new, "end", 700)
    runs = []
    for i, case in enumerate(SMALL):
        y = 154+i*133
        add(f'<rect x="20" y="{y}" width="984" height="128" rx="5" fill="#f2f6f8"/>')
        text(35, y+70, labels(case), 18, weight=700)
        for j, r in enumerate([layout["primary"][case]]+[layout["redraws"][case+"-"+str(d)] for d in (1, 2)]):
            runs.append((y+23+j*41, ("Paired", "New 1", "New 2")[j], r["short_margin_p95"], r["margin_p95"]))
    lower = min(-20000, min(x[2] for x in runs)//20000*20000)
    upper = max(100000, -(-max(x[3] for x in runs)//20000)*20000)

    def pos(b):
        return round(205+(b-lower)*610/(upper-lower), 2)

    for t in range(lower, upper+1, 20000):
        x = pos(t)
        line(x, 154, x, 548, "#758b99" if t == 0 else "#d7e1e6", 2 if t == 0 else 1)
        text(x, 142, "Tie" if t == 0 else f"{t:,}".replace("-", "−"), 14, muted, "middle", 700 if not t else 400)
    for y, label, a, b in runs:
        text(170, y+5, label, 15, muted, "end")
        line(pos(a), y, pos(b), y, "#81a3a9", 3)
        marker(pos(a), y, base)
        marker(pos(b), y, new)
        text(989, y+6, f"{b:,} B", 17, new, "end", 700)
    text(30, 585, "Source lines are charged only to the reader. Both sides omit the same 128 B norm line.", 16, muted)
    add("</g></svg>")
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    old, layout = read(E/"summary.json"), read(E/"layout.json")
    note, svg = ROOT/"short.md", ROOT/"savings.svg"
    source = original = note.read_text()
    for key, body in tables(old, layout).items():
        start, end = "<!-- "+key+" -->", "<!-- /"+key+" -->"
        head, middle = source.split(start)
        block, tail = middle.split(end)
        header = block.strip().splitlines()[:2]
        assert len(header) == 2 and header[1].startswith("| ---")
        source = head+start+"\n\n"+"\n".join(header)+"\n"+body+"\n\n"+end+tail
    if a.check:
        assert source == original and svg.read_text() == chart(layout)
    else:
        note.write_text(source)
        svg.write_text(chart(layout))
