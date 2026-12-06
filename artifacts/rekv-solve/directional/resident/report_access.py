"""Compare resident or staged orders using the same directed stopping rule."""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODES = {
    "resident": (False, False, False),
    "equal_commands": (True, True, False),
    "comparator_commands_free": (True, False, False),
    "wide_spills": (True, True, True),
}


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as source:
        return [json.loads(line) for line in source]


def align(n):
    return (n + 127) // 128 * 128


def charge(row, name, commands, spill, reprice=False):
    result = row["pol"][name]
    waves = [len(w["ids"]) for w in result[-1]]
    pages = sum(waves)
    assert pages == result[1] and result[6] <= .05
    issued = result[0] + 1536  # current six-head query
    if "file_reads" in row:
        accounted = row["file_reads"][name]
        assert accounted["raw_bytes"] == 16384 * pages
        assert accounted["coefficient_bytes"] == 256 * pages
    if reprice and "file_reads" not in row:
        # File tape sensitivity for the original eager matrix.
        unresolved = row["P"] - row["direct"]
        extra = align(192*unresolved) - align(144*unresolved)
        issued += (2+result[5])*extra + 256*pages
    if commands:
        staged = row.get("commands", {}).get(name)
        issued += staged if staged is not None else sum(2*align(4*n) for n in waves)
    if spill:
        issued += 16384*max(0,(pages-1)//32)
        if name.startswith("A_"):
            decisions = row.get("live_decisions", {}).get(name, max(0,len(waves)-1))
            issued += 16384*decisions
    key_bits, value_bits = map(int, row["cfg"][0])
    seal = 16384 + 512*(key_bits+value_bits) + (1664 if value_bits else 1408) + 256
    amortized = (row["prefill"] + 63)//64 + (seal+31)//32
    return int(issued+amortized)


def cell(row):
    return (row["id"][0].split("-")[0], *row["id"][1:3])


def best_portfolio(rows, commands, spill, reprice):
    names = [name for name in rows[0]["pol"] if name.startswith("F_")]
    bill = {name: sum(charge(row,name,commands,spill,reprice) for row in rows) for name in names}
    name = min(names, key=lambda label: (bill[label],label))
    return name, bill[name], sum(min(charge(row,label,commands,spill,reprice) for label in names) for row in rows)


def compare(rows, extra, dense, gate, mode, reprice):
    active_commands, fixed_commands, spill = mode
    cells = defaultdict(list)
    for row in rows:
        cells[cell(row)].append(row)
    alt_cells = defaultdict(list)
    for variant, records in extra.items():
        for row in records:
            group = cell(row)
            if group in cells:
                alt_cells[(variant, group)].append(row)
    margins = {}
    total_active = total_fixed = total_alt = hindsight = dense_total = releases = 0
    ratios = []
    max_bound = 0.
    for group, members in sorted(cells.items()):
        chosen = gate[f"{group[1]}/{group[2]}"]
        expected = {tuple(r["id"]) for r in members}
        a = [charge(row,chosen,active_commands,spill,reprice) for row in members]
        d = [dense[tuple(row["id"])]["dense_charged"] for row in members]
        for row in members:
            evidence = dense[tuple(row["id"])]
            assert row["sha"] == evidence["sha"] and row["n"] == evidence["n"]
            releases += int(row["completion"].get(chosen, {}).get("dense_bytes",0)>0)
            max_bound = max(max_bound,row["pol"][chosen][6])
        name, cost, hindsight_cost = best_portfolio(members,fixed_commands,spill,reprice)
        best_alt = (cost, "matched", name)
        for (variant, group_id), records in alt_cells.items():
            if group_id != group: continue
            assert expected == {tuple(r["id"]) for r in records}
            for row in records:
                assert row["sha"] == dense[tuple(row["id"])]["sha"]
            other_name, other_cost, _ = best_portfolio(records,fixed_commands,spill,reprice)
            best_alt = min(best_alt,(other_cost,variant,other_name))
        margins["/".join(map(str,group))] = {
            "reader":sum(a), "fixed":cost, "fixed_order":name,
            "best_aperture":best_alt[1], "best_aperture_bytes":best_alt[0],
            "best_aperture_order":best_alt[2],
        }
        total_active += sum(a)
        total_fixed += cost
        total_alt += best_alt[0]
        hindsight += hindsight_cost
        dense_total += sum(d)
        ratios.extend(x/y for x,y in zip(a,d))
    return {
        "groups":len(rows), "reader":total_active,"fixed":total_fixed,
        "fixed_saving":total_fixed-total_active,
        "best_aperture_fixed_saving":total_alt-total_active,
        "per_query_hindsight_saving":hindsight-total_active,
        "dense":dense_total, "dense_p95":float(np.quantile(ratios,.95)),
        "dense_max":max(ratios), "dense_wins":sum(r<1 for r in ratios),
        "dense_fallbacks":releases, "max_bound":max_bound, "cells":margins,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="+", type=Path)
    parser.add_argument("--dense", required=True, type=Path)
    parser.add_argument("--freeze",default="frozen.json")
    parser.add_argument("--alternate", nargs="*", default=[], type=Path)
    parser.add_argument("--reprice", action="store_true", help="charge the file tape in an eager replay")
    args = parser.parse_args()
    rows = [row for path in args.results for row in read(path)]
    assert len({tuple(r["id"]) for r in rows}) == len(rows)
    dense = {tuple(row["id"]):row for row in read(args.dense)}
    extra = {path.name.removesuffix(".gz"):read(path) for path in args.alternate}
    gate = json.loads((HERE/args.freeze).read_text())["gate"]
    summary = {}
    for workload in ("all","pg19","ruler"):
        group = [row for row in rows if workload=="all" or row["id"][0].startswith(workload)]
        summary[workload] = {
            name:compare(group,extra,dense,gate,mode,args.reprice) for name,mode in MODES.items()
        }
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
