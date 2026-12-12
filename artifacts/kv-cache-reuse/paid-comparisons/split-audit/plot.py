"""Render the PG-19 64K example from the packed arms of the four-arm replay."""
from argparse import ArgumentParser
from itertools import accumulate
from xml.sax.saxutils import escape

from pathlib import Path

from native_ledger import read
from tables import DEFAULT, saving


def figure(history):
    rows = history["schedules"]["0"]["rows"]
    assert len(rows) == 384 and history["case"] == "pg19-65536"
    assert [r["offset"] for r in rows] == list(range(384))
    (exit_at,) = [r["offset"] for r in rows if not r["issued"]]
    series = [0, *accumulate(saving(r["joint_plus_source_B"]) for r in rows)]
    assert all(-500_000 <= v <= 12_500_000 for v in series)
    ledger = history["primary"]["lifecycle"]
    premium = -saving(ledger["writer_fused_B"])
    net = series[-1] - premium
    assert net == saving(ledger["fused_B"]) == -2_696_576
    delta = series[exit_at] - series[exit_at + 1]
    assert (exit_at, delta, premium) == (230, 7_638_016, 4_046_464)
    ink, muted, teal, rust = "#17324a", "#415a70", "#006b65", "#a04012"
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="560" viewBox="0 0 1040 560" role="img" aria-labelledby="title desc">',
        '<title id="title">The PG-19 64K dense exit erases most of the query saving</title>',
        '<desc id="desc">Cumulative query savings fall from 8,266,752 to 628,736 bytes at offset 230. After 384 calls they reach 1,349,888 bytes, below the extra writer cost of 4,046,464 bytes.</desc>',
        '<rect width="1040" height="560" fill="#fff"/>',
        '<g font-family="Arial,Helvetica,sans-serif">',
    ]

    def label(x, y, value, size=16, fill=ink, weight="normal", anchor="start"):
        out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{escape(value)}</text>')

    def line(x1, y1, x2, y2, color, width=1, dash=""):
        pattern = f' stroke-dasharray="{dash}"' if dash else ""
        out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                   f'stroke="{color}" stroke-width="{width}"{pattern}/>')

    def x(i):
        return 74 + i * 920 / 384

    def y(v):
        return 407 - v * 24 / 1_000_000

    label(34, 40, "One dense exit changes the PG-19 64K result", 28, ink, "bold")
    label(34, 71, "Cumulative query savings against split with both readers packed, in decimal MB", 18, muted)
    for tick in range(0, 13, 2):
        at = y(tick * 1_000_000)
        line(x(0), at, x(384), at, "#a9bbc7" if not tick else "#dce5ec")
        label(x(0) - 14, at + 5, str(tick), 16, muted, anchor="end")
    for tick in range(0, 385, 64):
        label(x(tick), 440, str(tick), 16, muted, anchor="middle")
    label(534, 467, "Calls completed", 16, muted, anchor="middle")
    line(x(0), y(premium), x(384), y(premium), ink, 2, "8 6")
    label(x(384), y(premium) - 12, f"Full writer premium  {premium/1e6:.2f} MB", 17, ink, "bold", "end")
    coords = " ".join(f"{x(i):.1f},{y(v):.1f}" for i, v in enumerate(series))
    out.append(f'<polyline points="{coords}" fill="none" stroke="{teal}" stroke-width="3" '
               'stroke-linecap="round" stroke-linejoin="round"/>')
    a, b = exit_at, exit_at + 1
    line(x(a), y(series[a]), x(b), y(series[b]), rust, 4)
    for i in (a, b, 384):
        color = teal if i == 384 else rust
        out.append(f'<circle cx="{x(i):.1f}" cy="{y(series[i]):.1f}" r="5" fill="{color}"/>')
    line(x(a) + 7, y(series[a]) - 5, 676, 173, rust, 1.5)
    out.append('<rect x="680" y="139" width="307" height="59" fill="#fff"/>')
    label(688, 164, "Dense recovery at offset 230", 18, rust, "bold")
    label(688, 190, f"Costs an extra {delta/1e6:.2f} MB", 17, rust)
    out.append('<rect x="34" y="490" width="972" height="49" rx="6" fill="#edf4f6"/>')
    label(52, 521, f"Queries save {series[-1]:,} B", 18, teal, "bold")
    label(388, 521, f"Writer adds {premium:,} B", 18, ink, "bold")
    label(706, 521, f"Net cost rises {-net:,} B", 18, rust, "bold")
    return "\n".join(out + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=DEFAULT)
    print(figure(read(parser.parse_args().folder / "pg19-65536.json")), end="")
