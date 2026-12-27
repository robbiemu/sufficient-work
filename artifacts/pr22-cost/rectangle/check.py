"""Retrospective checks on the saved loss bounds, without loading a checkpoint."""
from collections import Counter
from pathlib import Path
import sys

from box import Index, UNDECIDED, certify, corner, enclose
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_frontier import check
from cohort import PAIRS, budgets
from decisions import exact_curve, point
from inputs import read
from replay import MODELS, layout, path
from transcript import pin


def solve(table):
    curve = exact_curve(table)
    assert check(table, curve, enumeration_limit=0)["ok"]
    return curve


def alternative(box):
    """Rebuild certainty spans without possible-set pruning or the order test."""
    low = [[(p[0], c[0]) for p, c in tile] for tile in box]
    nominal = solve(low)
    spans = []
    for _, _, m in nominal:
        high = sum(row[(m >> i) & 1][1][1] for i, row in enumerate(box))
        # Independently solve with prices adverse to m, all costs low.
        opposed = [[(p[int(((m >> i) & 1) == j)], c[0])
                    for j, (p, c) in enumerate(tile)] for i, tile in enumerate(box)]
        price = sum(row[(m >> i) & 1][0] for i, row in enumerate(opposed))
        stop = next((b for b, a, y in solve(opposed) if (a, y) < (price, m)), None)
        if stop is None or high < stop:
            spans.append((high, stop or 0, m))
    return Index(len(box), nominal[0][0], tuple(sorted(spans)))


def measured(row, m):
    pins = []
    for order in row["passes"]:
        record, = [a for a in order if a["method"] == "global"]
        first = record["calls"][0]
        assert (first["mode"], first["side"], first["mask"]) == ("bounds", "both", None)
        pins.append(record["cells"][0]["pin"])
    digest, = set(pins)
    cells = row["bounded"][digest]
    assert len(pins) == 4 and pin(cells) == digest and len(cells)*64 == m
    return enclose(cells)


def pending(row, m, k):
    """Weight payload of the timed global service if the instances stayed live."""
    state = []
    for order in row["passes"]:
        item, = [a["state"] for a in order if a["method"] == "global"]
        f = item["fallback"]
        if f is None:
            assert (item["prepared_weights"], item["borrowed_w"]) == (10*m*k+24*m, 4*m*k)
        else:
            assert 1 <= f <= 64
            assert not item["prepared_weights"] and not item["borrowed_w"]
        state.append(f)
    switch, = set(state)
    data = Counter()
    for step in (1, 2, 3, 64):
        if switch is None or switch > step:
            data["live" + str(step)] = 1
            data["weights" + str(step)] = 14*m*k + 24*m
    return data


def before(box, floor):
    index, rows, stats = certify(box)
    packet = index.pack()
    loaded = Index.unpack(memoryview(packet).tobytes())
    assert loaded == index == alternative(box)
    ceilings = budgets(floor)
    replies = [loaded.ask(b) for b in ceilings]
    counts = Counter(maps=1, common=int(not stats["conflicts"]),
                     overlap=int(not stats["conflicts"] and stats["overlaps"] > 0),
                     possible=len(rows), spans=len(index.spans), payload=len(packet),
                     extensions=stats["extensions"], comparisons=stats["comparisons"],
                     visits=stats["visits"], terms=stats["terms"], differences=stats["differences"],
                     requests=len(ceilings), abstain=sum(v is UNDECIDED for v in replies),
                     refused=sum(v is None for v in replies))
    counts["first_cells"] += 2 * len(box)
    counts["variable_prices"] += sum(lo < hi for row in box for (lo, hi), _ in row)
    counts["maps_abstain"] += int(counts["abstain"] > 0)
    return loaded, rows, ceilings, replies, counts, stats["largest_batch"]


def audit(box, gold, results, label, notes):
    idx, rows, asks, replies, counts, _ = results
    table, real = gold["table"], gold["curve"]
    assert len(table) == len(box) and check(table, real)["ok"]
    for t, enclosed in zip(table, box, strict=True):
        for values, bounds in zip(t, enclosed, strict=True):
            assert all(lo <= a <= hi for a, (lo, hi) in zip(values, bounds, strict=True))
    masks = [m for _, _, m in real]
    proposed = [m for _, _, m in rows]
    assert set(masks) <= set(proposed)
    counts["actual"] += len(real)
    if counts["common"]:
        assert masks == proposed
    else:
        # Give witnesses for the extra mask and for a different winning list.
        other, = set(proposed) - set(masks)
        j = proposed.index(other)
        cheap = rows[j][0]
        favorable = solve(corner(box, other))
        assert point(favorable, cheap)[2] == other
        changes = [[i for i in range(len(box)) if ((other ^ n) >> i) & 1]
                   for n in (proposed[j-1], proposed[j+1])]
        notes.append((label, "actual/possible/extra index/neighbor changes",
                      len(real), len(rows), j, changes))

    def verify(b, reply):
        ref = point(real, b)
        truth = None if ref is None else ref[2]
        assert reply is UNDECIDED or reply == truth
        if counts["common"]:
            # This direct check admits overlapping bands.
            varies = any(a <= b < z for a, z, _ in rows)
            assert varies == (reply is UNDECIDED)
        return truth

    for b, reply in zip(asks, replies, strict=True):
        verify(b, reply)
    # Only now consult the actual switching budgets, including both neighbors.
    for b, _, _ in real:
        for d in (-1, 0, 1):
            answer = idx.ask(b+d)
            verify(b+d, answer)
            counts["boundary"] += 1
            counts["boundary_abstain"] += int(answer is UNDECIDED)
    # Every label between two consecutive union endpoints stays constant.
    # This also tests the tails and the first switch from infeasibility.
    starts = {0, idx.floor, *(b for b, _, _ in real)}
    for start, stop, _ in idx.spans:
        starts.update([start, stop])
    for b in starts:
        verify(b, idx.ask(b))
    if label[1:3] == ("refresh", "hold") and counts["abstain"]:
        j = [i+1 for i, r in enumerate(replies) if r is UNDECIDED]
        b, = {asks[i-1] for i in j}
        # Attaining scenarios at the only ambiguous comparison request.
        lo = [[(p[0], c[0]) for p, c in row] for row in box]
        hi = [[(p[1], c[1]) for p, c in row] for row in box]
        positions = [masks.index(point(solve(t), b)[2]) for t in (lo, hi)]
        assert positions[0] != positions[1]
        notes.append((label, "request numbers, low/high/true indices", j, positions,
                      masks.index(verify(b, idx.ask(b)))))


def report(root):
    totals, notes, peak = Counter(), [], 0
    fields = ("maps", "common", "overlap", "actual", "possible", "spans", "payload",
              "requests", "refused", "maps_abstain", "abstain", "boundary", "boundary_abstain")
    print("model input set", *fields)
    held = Counter()
    for model in MODELS:
        for pop in PAIRS:
            for stage in ("dev", "hold"):
                result = Counter()
                for i, _, groups in layout(model, stage):
                    trial = read(path(root, "trial", model, i, pop))[0]["rows"]
                    old = read(path(root, "previous", model, i))[0]["maps"]
                    batch = {}
                    for name, (_, _, m, k) in groups.items():
                        box = measured(trial[name], m)
                        data = before(box, old[name]["floor"])
                        batch[name] = (box, data)
                        peak = max(peak, data[-1])
                    current = read(path(root, "oracle", model, i, pop))[0]["maps"]
                    assert set(current) == set(trial) == set(old) == set(groups)
                    for name, (_, _, m, k) in groups.items():
                        box, data = batch[name]
                        label = model, pop, stage, i, name
                        audit(box, current[name], data, label, notes)
                        result.update(data[-2])
                        if (model, pop, stage) == ("qwen7", "refresh", "hold"):
                            result.update(pending(trial[name], m, k))
                print(model, pop, stage, *(result[k] for k in fields), flush=True)
                totals.update(result)
                if (pop, stage) == ("refresh", "hold"):
                    held.update(result)
    print("whole sample", *(totals[k] for k in fields))
    print("comparison refresh", *(held[k] for k in fields))
    assert totals["maps"] == 824 and held["maps"] == 376
    assert held["variable_prices"] == held["first_cells"]
    print("comparison refresh first cells with positive width", held["variable_prices"])
    for stat in ("extensions", "visits", "comparisons", "differences", "terms"):
        print(stat, totals[stat])
    print("largest candidate batch", peak)
    for note in notes:
        print(*note)
    for j in ("1", "2", "3", "64"):
        print("7B global weights after", j, "maps and bytes",
              held["live"+j], held["weights"+j])
    print("all four input pins agree, one box counted per map")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    report(HERE.parent / "receipts")
