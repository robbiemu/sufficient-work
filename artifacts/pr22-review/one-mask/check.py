"""Offline replay of the final PR 22 review. No checkpoints or new timings."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

STUDY = Path(__file__).resolve().parents[2] / "pr22-cost"
sys.path.insert(0, str(STUDY / "menu"))
from menu_rules import DIRECT, SCREENS, box, differences, endpoints, exact_menu
from inputs import read
from rectangle.check import measured
from replay import MODELS, PAIRS, layout, path

PINS = {STUDY / line[66:]: line[:64] for line in (STUDY / "SHA256SUMS").read_text().splitlines()}
# One basis point is 0.01 percentage point.
SCALE = 10_000
TOLERANCES = (0, 5, 10, 25, 50, 100)
OTHERS = set(DIRECT + SCREENS) - {"intervals"}


def receipt(file):
    data, digest = read(file)
    assert PINS[file] == digest
    return data, digest


def fixed_endpoint(bounds):
    """Fix the (second loss, first loss, unsigned mask) minimum from bounds."""
    def key(pair, bit, end):
        a, c = pair[bit]
        return c[end], a[end], bit

    mask = 0
    for i, pair in enumerate(bounds):
        if key(pair, 1, 1) < key(pair, 0, 0):
            mask |= 1 << i
        elif key(pair, 0, 1) >= key(pair, 1, 0):
            return None
    return mask


def worst_gap(bounds, mask, bp):
    """Exact maximum of 10000 A(mask) - (10000 + bp) min A in the box."""
    gap = 0
    for i, pair in enumerate(bounds):
        bit = (mask >> i) & 1
        lo, hi = pair[bit][0]
        other = pair[1-bit][0][0]
        gap += max(-bp * lo, SCALE * hi - (SCALE + bp) * other)
    return gap


def tiny_boxes():
    """Compare against every mask, ceiling and realization in binary examples."""
    def tiles(flat):
        return ((flat[:2], flat[2:4]), (flat[4:6], flat[6:]))

    def winners(costs):
        return [min((a, m) for a, c, m in costs if c <= budget)
                for budget in sorted({c for _, c, _ in costs})]

    worlds = {}
    for x in product((0, 1), repeat=8):
        table = tiles(x)
        costs = [tuple(a + b for a, b in zip(u, v)) + (2*j + i,)
                 for j, v in enumerate(table[1]) for i, u in enumerate(table[0])]
        best = winners(costs)
        r = best[0][1]
        gaps = tuple(max(SCALE * costs[r][0] - (SCALE + p) * a for a, _ in best)
                     for p in TOLERANCES)
        worlds[x] = r, gaps
    count = total = separated = 0
    for intervals in product(((0, 0), (0, 1), (1, 1)), repeat=8):
        count += 1
        bounds = tiles(intervals)
        actual = [worlds[w] for w in product(*(range(lo, hi+1) for lo, hi in intervals))]
        total += len(actual)
        masks = {r for r, _ in actual}
        fixed = fixed_endpoint(bounds)
        assert (fixed is not None) == (len(masks) == 1)
        if fixed is not None:
            separated += 1
            assert masks == {fixed}
            for i, bp in enumerate(TOLERANCES):
                assert worst_gap(bounds, fixed, bp) == max(g[i] for _, g in actual)
    print(count, "boxes, realizations", total, "fixed endpoints", separated)
    # Equal first losses can give a constant optimum but different prescribed masks.
    tie = [(((1, 1), (1, 1)), ((1, 1), (0, 0)))]
    assert winners([(1, 1, 0), (1, 0, 1)]) == [(1, 1), (1, 0)]
    assert endpoints(tie) == (1, 0) and worst_gap(tie, 1, 0) == 0
    # Relative tolerance at zero loss and the inclusive one-tick boundary.
    for x, y, bp, passes in ((1, 0, 100, False), (0, 0, 0, True),
                             (1001, 1000, 10, True), (1002, 1000, 10, False)):
        bounds = [(((x, x), (0, 0)), ((y, y), (1, 1)))]
        assert fixed_endpoint(bounds) == 0
        assert (worst_gap(bounds, 0, bp) <= 0) == passes


def grid_passes(bounds, labels, d):
    r, q = labels[0], labels[-1]

    def index(x, y):
        assert min(x, y) >= 0
        total = x + y
        return (d*x + total - 1) // total if total else 0

    for m in labels:
        low, high = differences(bounds, m, r)
        a, b = differences(bounds, q, m)
        if index(low, b) != index(high, a):
            return False
    return True


def check_order_exception(bounds, labels):
    """Can each relative answer be forced even without a common absolute order?"""
    r, q = endpoints(bounds)
    swapped = [[(c, a) for a, c in pair] for pair in bounds]
    nominal, extrema = {}, {}
    for m in labels:
        cells = [pair[m >> i & 1] for i, pair in enumerate(bounds)]
        nominal[m] = tuple(sum(x[0] for x in column) for column in zip(*cells))
        extrema[m] = differences(bounds, m, r), differences(bounds, q, m)
    for d in (64, 256):
        for j in range(d + 1):
            budget = ((d-j)*nominal[r][1] + j*nominal[q][1]) // d
            _, m = min((a, y) for y, (a, c) in nominal.items() if c <= budget)
            (_, hi), (lo, _) = extrema[m]
            assert (d-j)*hi <= j*lo  # The nominal winner always fits.
            for y in labels:
                (lo, _), (_, hi) = extrema[y]
                if y != m and (d-j)*lo <= j*hi:  # A possible feasible rival.
                    assert (differences(swapped, y, m)[0], y) > (0, m)


def inspect_map(bounds, gold, key, pop, hits, certified, grids):
    table, curve = gold["table"], gold["curve"]
    assert all(lo <= value <= hi
               for t, u in zip(table, bounds, strict=True)
               for vals, box_pair in zip(t, u, strict=True)
               for value, (lo, hi) in zip(vals, box_pair, strict=True))
    r = fixed_endpoint(bounds)
    assert r is not None and r == curve[0][2]
    ar = sum(pair[(r >> i) & 1][0] for i, pair in enumerate(table))
    aq = sum(min(a for a, _ in pair) for pair in table)
    q = sum((pair[1][0] < pair[0][0]) << i for i, pair in enumerate(table))
    assert (curve[0][1], curve[-1][1], curve[-1][2]) == (ar, aq, q)
    # These last two simplifications only hold on the observed tables.
    assert aq > 0 and (ar == aq) == (r == q)
    for bp in TOLERANCES:
        gap = SCALE * ar - (SCALE + bp) * aq
        bound = worst_gap(bounds, r, bp)
        assert gap <= bound
        if gap <= 0:
            hits[pop, bp].add(key)
        if bound <= 0:
            certified[pop, bp].add(key)
    _, rows, stats = box.certify(bounds, order_only=True)
    labels = [m for _, _, m in rows]
    if stats["conflicts"]:
        assert (pop, *key, len(labels)) == ("prior", "qwen7", 6, "up_proj", 96)
        check_order_exception(bounds, labels)
        print("forced despite order conflict", pop, *key, "65 and 257")
    else:
        assert labels == [m for _, _, m in curve]
        for d in (64, 256):
            if grid_passes(bounds, labels, d):
                grids[pop, d+1] += 1
    return Fraction(ar - aq, aq), exact_menu(curve)


def pieces(visit):
    return sum(part["ns"]["total"] for call in visit["calls"] for part in call["pieces"])


def margins(menu, trial, answers, clocks):
    """Allow an incompatible rival choice at each map. Keep the full cache release."""
    assert len(menu["x_release_ns"]) == 4
    for i, disposal in enumerate(menu["x_release_ns"]):
        for group in clocks:
            clocks[group][i] -= disposal["intervals"]
        for name, row in menu["rows"].items():
            visits = {a["method"]: a for a in row["passes"][i]}
            candidate = visits["intervals"]
            source, = (v for v in trial["rows"][name]["passes"][i] if v["method"] == "global")
            assert candidate["cells"][0]["pin"] == source["cells"][0]["pin"]
            assert all(visits[k]["answers"] == answers[name] for k in OTHERS | {"intervals"})
            charge = candidate["elapsed_ns"] + candidate["release_ns"]
            rival = {key: pieces(visits[key]) for key in OTHERS}
            assert len(rival) == 9 and min(rival.values()) > 0
            clocks["direct"][i] += min(rival[k] for k in DIRECT) - charge
            clocks["all"][i] += min(rival.values()) - charge
            if name != "down_proj" and "omit_down" in clocks:
                clocks["omit_down"][i] += min(rival.values()) - charge


def main():
    tiny_boxes()
    root = STUDY / "receipts"
    hits, certified = defaultdict(set), defaultdict(set)
    grids, ratios = Counter(), {}
    for model in MODELS:
        clocks = {"direct": [0]*4, "all": [0]*4}
        if model == "qwen7":
            clocks["omit_down"] = [0]*4
        for i, _, groups in layout(model, "hold"):
            for pop in PAIRS:
                oracle, digest = receipt(path(root, "oracle", model, i, pop))
                trial, _ = receipt(path(root, "trial", model, i, pop))
                assert trial["oracle"] == digest
                assert set(groups) == set(oracle["maps"]) == set(trial["rows"])
                answers = {}
                for name, (_, _, m, _) in groups.items():
                    key = model, i, name
                    bounds = measured(trial["rows"][name], m)
                    ratio, masks = inspect_map(bounds, oracle["maps"][name], key, pop,
                                               hits, certified, grids)
                    ratios[pop, key] = ratio
                    if pop == "refresh":
                        answers[name] = masks
                        grids["intermediate"] += int(len(set(masks)) > 2)
                        grids["positions"] += sum(y not in (masks[0], masks[-1]) for y in masks)
                if pop == "refresh":
                    menu, _ = receipt(path(root, "menu", model, i, pop))
                    assert menu["oracle"] == digest and set(menu["rows"]) == set(answers)
                    margins(menu, trial, answers, clocks)
        print(model, "cheapest product pieces minus intervals (ns)")
        for group, ns in clocks.items():
            print(group, *ns)
    assert PAIRS == ("prior", "refresh")
    print("bp prior refresh both | certified prior refresh both")
    for bp in TOLERANCES:
        print(bp, end="")
        for counts in (hits, certified):
            a, b = (counts[pop, bp] for pop in PAIRS)
            print("", len(a), len(b), len(a & b), end="")
        print()
        for pop in PAIRS:
            for key in sorted(hits[pop, bp] - certified[pop, bp]):
                print("  inconclusive", pop, *key, "excess %.12f%%" % (100 * ratios[pop, key]))
    print("grids: positions prior refresh")
    for n in (65, 257):
        print(n, *(grids[pop, n] for pop in PAIRS))
    print("refresh intermediate", grids["intermediate"], "positions", grids["positions"])
    refresh = {key: value for (pop, key), value in ratios.items() if pop == "refresh"}
    assert len(ratios) == 2*len(refresh) == 752
    worst = max(refresh, key=refresh.get)
    print("refresh total", len(refresh), "worst excess %.6f%%" % (100 * refresh[worst]), *worst)
    print("refresh outside 1% by model")
    for model in MODELS:
        group = {key for key in refresh if key[0] == model}
        print(model, len(group - hits["refresh", 100]), "of", len(group))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
