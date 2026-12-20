#!/usr/bin/env python3
"""Render the research coverings embedded in the README."""

import argparse
import json
import math
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts" / "research-coverings"
DATA = ARTIFACTS / "coverings.json"
FIGURE = ARTIFACTS / "research-coverings.svg"

WIDTH = 928
MARGIN = 26
COLUMN_GAP = 22
ROW_GAP = 15
PANEL_WIDTH = (WIDTH - 2 * MARGIN - COLUMN_GAP) // 2
HALF_SIDE = 114
PANEL_TOP = 44
LEGEND_TOP = 344
LEGEND_STEP = 21
BACKGROUND = "#ffffff"
FOREGROUND = "#1a1c1f"
GRID = "#e0e2e5"
AXIS = "#b7bbc2"
GOLD = "#ffcc46"
GOLD_INK = "#684100"
YELLOW = "#ffe04b"
DASHES = "7 4"


def svg_element(parent, tag, text=None, **attributes):
    element = ET.SubElement(parent, tag, {
        key.replace("_", "-"): str(value) for key, value in attributes.items()
    })
    element.text = text
    return element


def ray(center, angle, reach):
    """Map a reach of 100 to the end of the ray on the square."""
    x, y = math.cos(angle), math.sin(angle)
    distance = reach / 100 * HALF_SIDE / max(abs(x), abs(y))
    return center[0] + x * distance, center[1] + y * distance


def contributors(covering, marker="resolution"):
    """Several result records may support the same plotted region."""
    if marker not in covering:
        return []
    chosen = []
    for result in covering[marker]["results"]:
        path = f"records/{result}.md"
        sources = [p for p in covering["partials"]
                   if any(s["path"] == path for s in p["sources"])]
        if len(sources) != 1:
            raise ValueError(f"{result} must identify one plotted region")
        # A region also cites reviews. Only a result can carry its outline.
        header, end, _ = (ROOT / path).read_text(encoding="utf-8").partition("\n---\n")
        kinds = [s.removeprefix("kind:").strip() for s in header.splitlines() if s.startswith("kind:")]
        if not header.startswith("---\n") or not end or len(kinds) != 1 or kinds[0] not in (
            "result", "'result'", '"result"'
        ):
            raise ValueError(f"{path} must have kind: result for a {marker}")
        if sources[0] not in chosen:
            chosen.append(sources[0])
    if not chosen:
        raise ValueError(f"{covering['key']} needs a result for its {marker}")
    return chosen


def check_resolutions(coverings):
    """Use the generated map's verdict, including reopenings and stale reviews."""
    decisions = json.loads((ROOT / "catalog/investigation.json").read_text(encoding="utf-8"))["decisions"]
    branches = (ROOT / "investigation/R.md").read_text(encoding="utf-8").splitlines()
    for covering in coverings:
        question = Path(covering["question"])
        line, = (s for s in branches if s.startswith("- [") and f"]({question.name})" in s)
        if line.endswith(" · Resolved") != ("resolution" in covering):
            raise ValueError(f"{covering['key']} resolution disagrees with the research map")
        if "milestone" in covering:
            if "resolution" in covering:
                raise ValueError(f"{covering['key']} already has an adopted resolution")
            if not all(covering["milestone"].get(k) for k in ("label", "scope", "results")):
                raise ValueError(f"{covering['key']} needs a milestone label, scope and results")
            contributors(covering, "milestone")
        if "resolution" not in covering:
            continue
        decision = decisions[question.stem]
        resolution = covering["resolution"]
        if resolution["decision"] != decision:
            raise ValueError(f"{covering['key']} needs the adopted decision {decision}")
        record = (ROOT / f"records/{decision}.md").read_text(encoding="utf-8")
        basis = record.partition("\n---\n")[0].partition("\nbasis:")[2]
        for result in resolution["results"]:
            if result not in basis:
                raise ValueError(f"{result} absent from decision {decision}")


def sample_rays(poles, selected):
    """Share vertices between the fills and their outer boundary."""
    for index, pole in enumerate(poles):
        next_pole = poles[(index + 1) % len(poles)]
        start = math.radians(pole["degrees"])
        end = math.radians(next_pole["degrees"])
        span = (end - start) % math.tau
        a, b = pole["id"], next_pole["id"]
        samples = max(1, math.ceil(24 * span))
        steps = {i / samples for i in range(samples)}
        # Insert every change of order. Interpolating the pole maxima alone
        # would bridge the valley between two differently supported results.
        for left, right in combinations(selected, 2):
            diff_a = left["reach"].get(a, 0) - right["reach"].get(a, 0)
            diff_b = left["reach"].get(b, 0) - right["reach"].get(b, 0)
            if diff_a * diff_b < 0:
                weight = diff_a / (diff_a - diff_b)
                # Invert weight = u²(3 - 2u).
                steps.add(.5 - math.sin(math.asin(1 - 2 * weight) / 3))
        for u in sorted(steps):
            yield a, b, start + u * span, u * u * (3 - 2 * u)


def region_path(center, samples, partials):
    points = []
    for a, b, angle, weight in samples:
        radius = max((1 - weight) * p["reach"].get(a, 0) + weight * p["reach"].get(b, 0)
                     for p in partials)
        x, y = ray(center, angle, radius)
        points.append(f"{x:.2f},{y:.2f}")
    return "M" + " L".join(points) + " Z"


def draw_marker(panel, covering, marker, selected, samples, center):
    key = covering["key"]
    mark = svg_element(panel, "g", id=f"{marker}-{key.lower()}")
    goal = covering[marker]
    milestone = marker == "milestone"
    names = ", ".join(p["label"] for p in selected)
    title = goal["label"] if milestone else f"{key} resolved"
    svg_element(mark, "title", f"{title} · {names}. {goal['scope']}")
    outline = region_path(center, samples, selected)
    style = {"stroke_dasharray": DASHES} if milestone else {}
    for color, width in [(GOLD_INK, 4), (YELLOW if milestone else GOLD, 2.3)]:
        svg_element(mark, "path", d=outline, fill="none", stroke=color, stroke_width=width,
                    stroke_linejoin="round", **style)
    x, y = center[0] - PANEL_WIDTH / 2, center[1] - 83
    if milestone:
        svg_element(mark, "text", goal["label"], x=x, y=y + 4,
                    font_size=14, font_weight=600, fill=GOLD_INK)
        return
    svg_element(mark, "path", d=f"M{x},{y} l3,-3 5,5 11,-13 3,3 -14,16 Z",
                fill=GOLD, stroke=GOLD_INK, stroke_width=1.4, stroke_linejoin="round")
    svg_element(mark, "text", f"{key} accepted", x=x + 27, y=y + 4,
                font_size=13, font_weight=600, fill=GOLD_INK)


def draw_pole(panel, pole, center):
    point = ray(center, math.radians(pole["degrees"]), 100)
    x, y = point
    dx, dy = x - center[0], y - center[1]
    mark = svg_element(panel, "g")
    svg_element(mark, "title", pole["target"])
    svg_element(mark, "line", x1=center[0], y1=center[1], x2=x, y2=y, stroke=AXIS)
    svg_element(mark, "circle", cx=x, cy=y, r=2.5)

    line_height = 16
    text_height = (len(pole["label"]) - 1) * line_height
    if abs(dx) > abs(dy):
        anchor = "start" if dx > 0 else "end"
        x += math.copysign(8, dx)
        y += 5 - text_height / 2
    else:
        anchor = "middle"
        y += 18 if dy > 0 else -8 - text_height
    label = svg_element(mark, "text", text_anchor=anchor, font_size=15)
    for index, line in enumerate(pole["label"]):
        svg_element(label, "tspan", line, x=f"{x:.2f}", y=f"{y + index * line_height:.2f}")


def draw_covering(svg, covering, x, y):
    panel = svg_element(svg, "g", id=f"covering-{covering['key'].lower()}")
    svg_element(panel, "text", f"{covering['key']} · {covering['name']}",
                x=x, y=y + 17, font_size=19, font_weight=600)
    center = x + PANEL_WIDTH / 2, y + 174

    for fraction in (.25, .5, .75, 1):
        radius = HALF_SIDE * fraction
        svg_element(panel, "rect", x=center[0] - radius, y=center[1] - radius,
                    width=2 * radius, height=2 * radius, fill="none",
                    stroke=AXIS if fraction == 1 else GRID)

    poles = sorted(covering["poles"], key=lambda pole: pole["degrees"])
    marker = "milestone" if "milestone" in covering else "resolution"
    selected = contributors(covering, marker)
    samples = list(sample_rays(poles, selected))
    for partial in covering["partials"]:
        shape = svg_element(panel, "path", d=region_path(center, samples, [partial]),
                            fill=partial["color"], fill_opacity=.36)
        svg_element(shape, "title", f"{partial['label']}. {partial['note']}")

    if selected:
        draw_marker(panel, covering, marker, selected, samples, center)
    for pole in poles:
        draw_pole(panel, pole, center)
    svg_element(panel, "circle", cx=center[0], cy=center[1], r=2.5)
    svg_element(panel, "rect", x=center[0] + 5, y=center[1] - 8.5, width=26, height=17,
                rx=3, fill=BACKGROUND, fill_opacity=.93)
    svg_element(panel, "text", "0%", x=center[0] + 7, y=center[1] + 5, font_size=14)

    for index, partial in enumerate(covering["partials"]):
        row, column = divmod(index, 2)
        label_x = x + column * PANEL_WIDTH / 2
        label_y = y + LEGEND_TOP + row * LEGEND_STEP
        legend = svg_element(panel, "g")
        svg_element(legend, "title", partial["note"])
        svg_element(legend, "rect", x=label_x, y=label_y - 9, width=10, height=10,
                    rx=2, fill=partial["color"])
        if partial in selected:
            style = {"stroke_dasharray": "4 3"} if marker == "milestone" else {}
            svg_element(legend, "rect", x=label_x - 2, y=label_y - 11, width=14, height=14,
                        rx=3, fill="none", stroke="#ab7600", stroke_width=2, **style)
        svg_element(legend, "text", partial["label"], x=label_x + 17, y=label_y, font_size=14)


def render(coverings):
    # A long legend only needs to extend the row containing that square.
    row_tops = []
    top = PANEL_TOP
    for start in range(0, len(coverings), 2):
        row_tops.append(top)
        pair = coverings[start:start + 2]
        legend_rows = max(math.ceil(len(c["partials"]) / 2) for c in pair)
        top += LEGEND_TOP + (legend_rows - 1) * LEGEND_STEP + 12 + ROW_GAP
    height = top - ROW_GAP + 10
    svg = ET.Element("svg", {
        "xmlns": "http://www.w3.org/2000/svg",
        "width": str(WIDTH), "height": str(height), "viewBox": f"0 0 {WIDTH} {height}",
        "role": "img", "aria-labelledby": "coverings-title coverings-description",
        "font-family": "system-ui, -apple-system, Segoe UI, Arial, sans-serif",
        "fill": FOREGROUND,
    })
    svg_element(svg, "title", "Four research coverings", id="coverings-title")
    resolved = " ".join(f"{c['key']} resolved. {c['resolution']['scope']}"
                        for c in coverings if "resolution" in c)
    goals = " ".join(c["milestone"]["scope"] for c in coverings if "milestone" in c)
    svg_element(svg, "desc",
                "Colored partial results extend from the center of four squares toward research targets. "
                "The square edge is 100% of the estimated difficulty on each pole. "
                f"Solid gold outlines and checks mark resolved questions. {resolved} "
                f"Dashed yellow outlines mark current goals met under stated conditions. {goals} "
                "The accompanying drawing data lists all targets, estimates, and sources.",
                id="coverings-description")
    svg_element(svg, "rect", width=WIDTH, height=height, fill=BACKGROUND)
    svg_element(svg, "text", "0% at the center · 100% at each pole’s edge",
                x=MARGIN, y=23, fill="#5d626a", font_size=14)
    for x, label, color, style in [
        (MARGIN + PANEL_WIDTH + COLUMN_GAP, "Question resolved", GOLD, {}),
        (WIDTH - MARGIN - PANEL_WIDTH / 2, "Current goal met", YELLOW, {"stroke_dasharray": DASHES}),
    ]:
        for stroke, width in [(GOLD_INK, 4), (color, 2.3)]:
            svg_element(svg, "line", x1=x, x2=x + 29, y1=18, y2=18,
                        stroke=stroke, stroke_width=width, **style)
        svg_element(svg, "text", label, x=x + 38, y=23, fill=GOLD_INK, font_size=14)

    for index, covering in enumerate(coverings):
        row, column = divmod(index, 2)
        x = MARGIN + column * (PANEL_WIDTH + COLUMN_GAP)
        draw_covering(svg, covering, x, row_tops[row])

    ET.indent(svg, space="  ")
    return ET.tostring(svg, encoding="utf-8", xml_declaration=True) + b"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the existing SVG")
    args = parser.parse_args()
    cover_data = json.loads(DATA.read_text(encoding="utf-8"))
    check_resolutions(cover_data["coverings"])
    figure = render(cover_data["coverings"])
    if args.check:
        if not FIGURE.is_file() or FIGURE.read_bytes() != figure:
            parser.exit(1, "Regenerate with python3 scripts/render_research_coverings.py\n")
    else:
        FIGURE.write_bytes(figure)


if __name__ == "__main__":
    main()
