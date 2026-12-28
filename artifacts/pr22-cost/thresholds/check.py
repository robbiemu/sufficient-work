"""Did the floating control change winners or move their switching budgets?

Offline analysis of the primary study. Receipts supply the numerical cells.
Check both whole frontiers independently of the timed solver. Then predict
every ordinary and boundary disagreement from the switching budgets alone.
"""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_frontier import check
from cohort import PAIRS, budgets
from inputs import read
from replay import MODELS, layout, path
from transcript import pin


def prices(table, mask):
    selected = [pair[(mask >> i) & 1] for i, pair in enumerate(table)]
    return tuple(map(sum, zip(*selected, strict=True)))


def floating(row):
    """A single fixed table per map and identical replies across four orders."""
    results = []
    for seq in row["passes"]:
        service, = [a for a in seq if a["method"] == "float"]
        call, = service["calls"]
        assert (call["mode"], call["side"], call["mask"]) == ("float", "both", None)
        cells, = service["cells"]
        results.append((cells["pin"], service["uncertified"],
                        service["wrong"], service["stress_wrong"]))
    assert len(results) == 4 and results == [results[0]] * 4
    digest, saved, wrong, stress_wrong = results[0]
    data = row["bounded"][digest]
    assert pin(data) == digest
    assert all(e == 0 for pair in data for option in pair for _, e in option)
    return [[(a, b) for (a, _), (b, _) in pair] for pair in data], saved, (wrong, stress_wrong)


def reply(curve, b):
    i = bisect_right(curve, b, key=lambda v: v[0])
    return None if not i else curve[i - 1][2]


def assess(gold, row, floor):
    table, real = gold["table"], gold["curve"]
    reduced, saved, errors = floating(row)
    assert len(reduced) == len(table) and real
    assert check(table, real)["ok"]
    masks = [m for _, _, m in real]
    assert len(set(masks)) == len(masks)
    proposal = [(*prices(reduced, m)[::-1], m) for m in masks]
    # This tests the proposal for missing, extra and out-of-order winners.
    # It recomputes the entire curve, including infeasibility and price ties.
    assert check(reduced, proposal)["ok"]

    counts = Counter(maps=1, switches=len(real))
    intervals, ends, triples = [], [], []
    worst = Fraction(0)
    for (b, a, m), (h, u, n) in zip(real, proposal, strict=True):
        assert m == n and prices(table, m) == (a, b)
        assert b >= 1 and abs(b - h) >= 2
        assert a != u
        low, high = sorted((b, h))
        if ends:
            assert low > ends[-1] + 2
        intervals.append(low)
        ends.append(high)
        worst = max(worst, Fraction(abs(h - b), b))
        counts["early" if h < b else "late"] += 1
        triples.extend((True, False, False) if h < b else (False, True, True))

    def predicted(budget):
        j = bisect_right(intervals, budget)
        return j > 0 and budget < ends[j - 1]

    probes = [b + d for b, _, _ in real for d in (-1, 0, 1)]
    assert triples == list(map(predicted, probes))
    for phase, asks, replies, logged in zip(("ordinary", "boundary"),
            (budgets(floor), probes), saved, errors, strict=True):
        counts[phase] += len(asks)
        missed = []
        for j, (b, answer) in enumerate(zip(asks, replies, strict=True)):
            exact = reply(real, b)
            guess = reply(proposal, b)
            assert answer == (None if guess is None else [guess, None])
            assert predicted(b) == (guess != exact)
            if guess == exact:
                continue
            missed.append(j)
            if guess is None:
                reason = "refused"
            else:
                a, cost = prices(table, guess)
                if cost > b:
                    reason = "over"
                else:
                    assert exact is not None and a > prices(table, exact)[0]
                    reason = "dearer"
            counts[phase + "_" + reason] += 1
        assert missed == logged
        counts[phase + "_miss"] += len(missed)
    assert counts["boundary_miss"] == counts["early"] + 2 * counts["late"]
    assert counts["boundary_over"] == counts["early"]
    return counts, worst


def report(root):
    keys = ("maps", "switches", "early", "late", "ordinary", "ordinary_miss",
            "boundary", "boundary_miss", "boundary_refused", "boundary_over", "boundary_dearer")
    print("model input set", *keys)
    total, held = Counter(), Counter()
    worst = Fraction(0)
    for model in MODELS:
        for pop in PAIRS:
            for phase in ("dev", "hold"):
                data = Counter()
                for i, _, groups in layout(model, phase):
                    actual = read(path(root, "oracle", model, i, pop))[0]["maps"]
                    run = read(path(root, "trial", model, i, pop))[0]["rows"]
                    old = read(path(root, "previous", model, i))[0]["maps"]
                    assert set(actual) == set(run) == set(groups) == set(old)
                    for name in groups:
                        t, error = assess(actual[name], run[name], old[name]["floor"])
                        data.update(t)
                        worst = max(worst, error)
                print(model, pop, phase, *(data[k] for k in keys))
                total.update(data)
                if (pop, phase) == ("refresh", "hold"):
                    held.update(data)
    print("all", *(total[k] for k in keys))
    print("held refresh", *(held[k] for k in keys))
    assert total["maps"] == 824 and held["maps"] == 376
    assert worst < Fraction(5, 10**16)
    print("largest absolute relative budget shift", f"{float(worst):.8e}")
    print("four orders checked, one counted")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    report(HERE.parent / "receipts")
