"""Print the three SmolLM3 tables from complete four-arm receipts, including redraws."""
from argparse import ArgumentParser
from pathlib import Path

from native_ledger import CASES, combined, read

DEFAULT = Path(__file__).resolve().parents[1] / "evidence"
CP, SP = "candidate_packed", "split_packed"


def saving(bill):
    return bill[SP] - bill[CP]


def label(case, length=None):
    family = {"pg19": "PG-19", "ruler": "RULER", "nested": "Carried"}[case.split("-")[0]]
    if length is None and case == "nested":
        return family
    return f"{family} {int(length or case.split('-')[1]) // 1024}K"


def tables(cases, six):
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert six == combined([cases[c]["primary"] for c in CASES[:-1]])
    rows = [
        "| Histories | Writer | Original reader B | Packed reader B | Original split B | Packed split B | Saving vs packed split |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for series, ledger in (("Six separate", six), ("Carried", cases["nested"]["primary"]["lifecycle"])):
        for writer in ("fused", "unfused"):
            b = ledger[writer + "_B"]
            amount = saving(b)
            rows.append(f"| {series} | {writer} | {b['candidate_original']:,} | {b[CP]:,} | "
                        f"{b['split_original']:,} | {b[SP]:,} | {amount:,} B ({amount/b[SP]:.2%}) |")
    windows = [
        "| Window | Reader p95 B | Split p95 B | Saving B | Strict wins | Dense | Redraw p95 savings B |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    lifetime = [
        "| History | Issued saving B | Dense extra B | Writer extra B | Net saving B | Extra resident B |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for c in CASES:
        primary = cases[c]["primary"]
        ledger = primary["lifecycle"]
        assert primary["calls"] == (1152 if c == "nested" else 384)
        schedules = cases[c]["schedules"]
        for length, window in sorted(schedules["0"]["windows"].items()):
            assert window["calls"] == 384
            p = window["p95_B"]
            more = "—"
            if length == "16384":
                draws = [schedules[str(i)]["windows"][length]["p95_B"] for i in (1, 2)]
                more = " / ".join(f"{saving(d):,}" for d in draws)
            windows.append(f"| {label(c, length)} | {p[CP]:,} | {p[SP]:,} | {saving(p):,} | "
                           f"{window['packed_candidate_wins']} | {window['dense']} | {more} |")
        dense = -saving(primary["dense_query_including_norm_B"])
        issued = saving(primary["query_including_norm_B"]) + dense
        writer = -saving(ledger["writer_fused_B"])
        net = issued - dense - writer
        assert net == saving(ledger["fused_B"]) == saving(ledger["unfused_B"])
        lifetime.append(f"| {label(c)} | {issued:,} | {dense:,} | {writer:,} | {net:,} | "
                        f"{-saving(ledger['resident_B']):,} |")
    return {"history": rows, "windows": windows, "breakdown": lifetime}


def render(folder):
    cases = {c: read(folder / f"{c}.json") for c in CASES}
    return tables(cases, read(folder / "six-separate.json"))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, nargs="?", default=DEFAULT)
    for block in render(p.parse_args().folder).values():
        print("\n".join(block), end="\n\n")
