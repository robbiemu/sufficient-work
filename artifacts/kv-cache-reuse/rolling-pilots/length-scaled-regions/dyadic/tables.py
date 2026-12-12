"""Render the history tables or check that the documents contain each exact table."""
from argparse import ArgumentParser
import json
from pathlib import Path

from aggregate import CASES, EVIDENCE, SIZES
from publications import prices


PACK = Path(__file__).resolve().parent


def table(fields, rows):
    def fmt(row):
        assert len(row) == len(fields)
        return "| " + " | ".join(f"{x:,}" if isinstance(x, int) else x for x in row) + " |"

    return "\n".join([fmt(fields), fmt(["---"] + ["---:"]*(len(fields)-1)), *(fmt(row) for row in rows)])


def info(which):
    return json.loads((EVIDENCE/which/"summary.json").read_bytes())


def label(case):
    if case == "nested":
        return "Nested, full"
    if case == "six_separate":
        return "Six separate"
    source, n = case.split("-")
    return {"pg19": "PG-19", "ruler": "RULER", "nested": "Nested"}[source] + f" {int(n)//1024}K"


def windows(*sources):
    for case in CASES:
        yield (label(case), *(s["histories"][case] for s in sources))
    for n in SIZES:
        yield (label(f"nested-{n}"), *(s["nested_windows"][str(n)] for s in sources))


def render():
    primary, mass, paired, early = map(info, ("walk", "mass", "source", "prefetch"))
    life = primary["lifecycle"]
    main, source, ordinary, ahead = [], [], [], []
    for name, core, m, s, p in windows(primary, mass, paired, early):
        a, b, c, d = (x["p95"] for x in (core, m, s, p))
        assert a["joint_B"] == c["joint_B"] == d["base_B"]
        assert a["split_joint_B"] == c["split_B"] == d["split_B"]
        assert c["eager_B"] == a["with_source_B"]
        assert core["against_split"]["wins"] == p["wins_before"]
        main.append([name, a["K_B"], a["joint_B"], a["split_joint_B"], p["wins_before"],
                     core["dense"], p["any_skips_before"]])
        source.append([name, c["eager_B"], c["deferred_joint_B"], c["split_B"],
                       core["with_source_against_split"]["wins"], s["cheaper_than_split"]])
        ordinary.append([name, b["K_B"], b["incl_norm_source_B"], b["dense_K_B"],
                         m["below_dense_incl_norm_source"], m["calls_with_whole_skips"]])
        ahead.append([name, p["total"]["unused_B"], d["joint_B"], d["launch_B"], d["split_B"],
                      p["wins"], p["any_skips"]])

    writer, totals = [], []
    for case in (*CASES, "six_separate", "nested"):
        row = life[case]
        if case != "six_separate":
            name = f"{case}-0-{1152 if case == 'nested' else 384}.json"
            w = json.loads((EVIDENCE/"walk"/name).read_bytes())["dyadic"]
            idx = row["dyadic_resident_B"] - row["raw_dense_resident_B"] - 128
            writer.append([label(case), idx, w["index_read_B"], w["index_write_B"],
                           row["writer_fused_B"], row["split_writer_fused_B"]])
        cases = CASES if case == "six_separate" else (case,)
        source_total = sum(paired["lifecycle"][x]["deferred_B"] for x in cases)
        totals.append([label(case), row["fused_B"], row["fused_with_source_B"], source_total,
                       row["split_fused_B"]])
    parts = [[label(name), *entries] for name, *entries in prices(life)]
    return {
        "construction": table(["History", "Cold", "Cold split", "Raw appends", "Later seals", "Later split seals"], parts),
        "queries": table(["Window", "K", "K + V", "Split K + V", "Wins", "Dense", "Any skip"], main),
        "source": table(["Window", "Eager", "Deferred", "Split", "Eager wins", "Deferred wins"], source),
        "writer": table(["History", "Index space", "Index reads", "Index writes", "Writer", "Split writer"], writer),
        "lifetime": table(["History", "K/V", "+ eager", "+ deferred", "Split"], totals),
        "mass": table(["Window", "K3 K", "+ norm and eager", "Full K", "Cheaper", "Any skip"], ordinary),
        "prefetch": table(["Window", "Unused total", "By target", "By launch", "Split", "Wins", "Any skip"], ahead),
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("checks require assertions")
    for name, content in render().items():
        if args.check:
            source = "lookahead.md" if name == "prefetch" else "histories.md"
            assert (PACK/source).read_text().count(content) == 1, name
        else:
            print(name, content, "", sep="\n")
    if args.check:
        print("verified seven tables against the four summaries and publication records")
