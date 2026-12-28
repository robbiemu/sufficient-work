"""Independent finite checks for the direction frontier and the transfer pilot."""

import ast
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
from re import fullmatch
from types import SimpleNamespace


BASE = Path(__file__).resolve().parents[2]


def hinge_table(n, sample, edges, radius):
    """Pack all edge counts for one sample size and radius as integer digits."""
    bits = (comb(n, sample) * radius).bit_length() + 1
    digit = 1 << bits
    whole = [0]
    for r in range(1, radius + 1):
        # When every vertex is sampled the e-th digit is max(0, r - e).
        whole.append(whole[-1] + (digit**r - 1) // (digit - 1))
    previous = {}
    for size in range(n + 1):
        width = min(edges, comb(size, 2)) + 1
        mask = (1 << (bits * width)) - 1
        ones = mask // (digit - 1)
        guard = ones << (bits - 1)
        current = {}
        for j in range(max(0, sample - n + size), min(sample, size) + 1):
            if j < 2:
                unit = ones * comb(size, j)
                current[j] = [r * unit for r in range(radius + 1)]
            elif j == size:
                current[j] = [value & mask for value in whole]
            else:
                without = previous[j]
                with_vertex = previous[j - 1]
                shift = bits * (size - 1)
                row = []
                for r in range(radius + 1):
                    isolated = without[r] + with_vertex[r]
                    joined = without[r] + with_vertex[max(0, r - j + 1)]
                    universal = (joined << shift) & mask
                    # A guard bit in each digit makes subtraction borrow-free.
                    larger = ((guard + isolated - universal) & guard) >> (bits - 1)
                    prefer_isolated = (larger << bits) - larger
                    row.append(universal ^ ((isolated ^ universal) & prefer_isolated))
                current[j] = row
        previous = current
    return previous[sample], bits


def at_edges(packed, bits, edges):
    return [(v >> (bits * edges)) & ((1 << bits) - 1) for v in packed]


def small_graphs():
    pairs = list(combinations(range(5), 2))
    samples = [sum(1 << j for j, edge in enumerate(pairs) if set(edge) <= set(u))
               for u in combinations(range(5), 3)]
    packed, bits = hinge_table(5, 3, 10, 8)
    for graph in range(1 << len(pairs)):
        seen = [(graph & u).bit_count() for u in samples]
        upper = at_edges(packed, bits, graph.bit_count())
        for r, bound in enumerate(upper):
            assert sum(max(0, r - x) for x in seen) <= bound
    print("All 1024 graphs on five labels satisfy the reconstructed hinge bounds.")


def published_table():
    rows = (BASE / "probes/multi_hinge.txt").read_text().splitlines()
    total = comb(64, 32)
    assert rows[0] == f"C {total}" and len(rows) == 134
    values = at_edges(*hinge_table(64, 32, 505, 126), 505)
    assert rows[1:128] == [f"{r} {v}" for r, v in enumerate(values)]
    for number, line in enumerate(rows[128:], 1):
        # Solve for the largest admissible cutoff at each radius.
        cutoffs = []
        for r, v in enumerate(values[1:], 1):
            gap = (20 * number * v + total - 1) // total
            cutoffs.append(r - max(1, gap))
        cut = max(cutoffs)
        best = min(range(cut + 1, len(values)), key=lambda r: Q(values[r], r - cut))
        match = fullmatch(r"gates (\d+) allow (\d+) at (\d+) bound (\d+)/(\d+)", line)
        assert match and tuple(map(int, match.groups())) == (
            number, cut, best, number * values[best], total * (best - cut))
    print("All 127 full-size hinge sums and six equal-budget gate lines agree.")
    return values


def pure_definitions(path, names, scope):
    """Run the original scalar routines in isolation from model dependencies."""
    body = []
    found = set()
    for node in ast.parse(path.read_text()).body:
        if isinstance(node, ast.FunctionDef):
            name = node.name
        elif isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
        else:
            continue
        if name in names:
            body.append(node)
            found.add(name)
    assert found == names
    exec(compile(ast.Module(body=body, type_ignores=[]), str(path), "exec"), scope)
    return SimpleNamespace(**{name: scope[name] for name in names})


def permutation_scores(ids, inversions):
    remaining = sorted(ids)
    scores = {}
    while remaining:
        j = min(inversions, len(remaining) - 1)
        scores[remaining.pop(j)] = -len(scores)
        inversions -= j
    assert inversions == 0
    return scores


def transfer(values):
    src = BASE / "selection"
    p = pure_definitions(src / "policy.py", {"order", "inversions", "good", "gate", "probes", "SPLITS"}, {})
    tp = pure_definitions(src / "transfer_policy.py",
                          {"CUTS", "CAPS", "RISK", "decide", "indices", "labels"},
                          {"p": p, "Q": Q, "comb": comb})
    assert list(tp.CUTS.items()) == [("head", 25), ("attention", 40), ("suffix", 25)]
    radii = {"head": 31, "attention": 60, "suffix": 31}
    assert tp.CAPS == {k: (values[r], r) for k, r in radii.items()}
    risk = sum(Q(values[r], comb(64, 32) * (r - tp.CUTS[k])) for k, r in radii.items())
    assert tp.RISK == risk == Q(1992989221776493, 41415234823561368) < Q(1, 20)
    for depth in (6, 12):
        labels = tp.labels(depth)
        groups = {k: [labels[i] for i in ids] for k, ids in tp.indices(depth).items()}
        last = range(2 * depth // 3, depth)
        late_blocks = [f"{name}{i}" for i in last for name in ("attn", "mlp")]
        assert groups == {"head": ["head"], "attention": ["head", f"attn{depth-2}", f"attn{depth-1}"],
                          "suffix": ["head", "final", *late_blocks]}
    sample = list(range(62, -1, -2))
    ref = {i: 0 for i in range(64)}
    for errors in product((25, 26), (40, 41), (25, 26)):
        counts = dict(zip(tp.CUTS, errors))
        alternatives = {k: permutation_scores(sample, e) for k, e in counts.items()}
        reached = {}
        first = "full"
        for k, e in counts.items():
            reached[k] = e
            if e <= tp.CUTS[k]:
                first = k
                break
        assert tp.decide(ref, alternatives, sample, "adaptive") == (first, reached)
    for count, first in ((48, "attention"), (49, "full")):
        alternatives = {"attention": permutation_scores(sample, count)}
        assert tp.decide(ref, alternatives, sample, "pilot") == (first, {"attention": count})
    for count in (504, 505):
        order = p.order(permutation_scores(range(64), count))
        assert p.inversions(p.order(ref), order) == count
        assert p.good("kendall", {"m": count}) == (count == 504)
    draws = json.loads((BASE / "plans/transfer-draws.json").read_bytes())
    kinds = ("common", "quartz", "wiki", "program")
    keys = ["dev0", *[f"{k}{i}" for k in kinds for i in range(4)]]
    assert set(draws) == {f"{k}-{q}" for k in keys for q in ("single", "average")}
    assert all(sorted(v["kendall"]) == list(range(64)) for v in draws.values())
    print(f"Transfer risk {risk}. All gate boundaries, depth groups and 34 priority lists passed.")
    undefined_reference(p)


def undefined_reference(policy):
    a, b = (1, 0, 1), (1, 1, 0)
    rows = [a] * 15 + [b] + [a] * 45 + [b] * 3
    assert all(row[0] == 1 and dot(row, row) == 2 for row in rows)
    # All numerators equal one. The following exact keys give the cosine orders.
    full = [0] * 64
    head = [-dot(row[:2], row[:2]) for row in rows]
    order = policy.order(head)
    selected = set(order[:16])
    reference = set(policy.order(full)[:16])
    outside = sorted(set(range(64)) - selected)
    assert reference == set(range(16)) and selected == set(range(15)) | {16}
    assert policy.inversions(order, policy.order(full)) == 45

    def center(s):
        weights = [int(i in s) - Q(1, 4) for i in range(64)]
        return tuple(dot(weights, column) for column in zip(*rows))

    assert center(reference) == (0, 0, 0) and center(selected) == (0, -1, 1)
    assert not policy.good("direction", {"cos": None})
    visible = any(center(selected)[:2])
    passes = 0
    for pair in combinations(outside, 2):
        draw = {"exact": order[:16] + [i for i in outside if i not in pair] + list(pair)}
        sample = policy.probes("direction", draw, order)
        ok = policy.gate("direction", sample, full, head, draw, visible)
        assert ok == (15 in pair)
        passes += ok
    assert Q(passes, comb(48, 2)) == Q(1, 24)
    print(f"The separate direction gate passes {passes} of 1128 omissions on a zero reference update.")


def frontier_and_switch():
    for alpha, target in ((Q(0), Q(0)), (Q(1, 100), Q(143, 9600)), (Q(3, 97), Q(143, 3104)),
                          (Q(1, 20), Q(83, 1280)), (Q(1), Q(1))):
        t = min(47 * alpha / 96, (1 - alpha) / 64)
        baseline = [Q(0)] * 16 + [alpha / 48] * 48
        certified = [a + t for a in baseline]
        omit = [b + (1 - sum(certified)) / 64 for b in certified]
        assert sum(omit) == 1 and all(0 <= a <= b <= q for a, b, q in zip(baseline, certified, omit))
        assert sum(baseline) == alpha and certified[0] + certified[-1] <= alpha
        assert min(sum(baseline) + b - a for a, b in zip(baseline, certified)) == target
    for n in (4, 48):
        for delta in (Q(1, 2), Q(1, 31), Q(1, 1024)):
            u = delta / (1 - delta)
            mass = Q(1)
            ranks = []
            for a in range(n, 0, -1):
                mass *= a / (a + u)
                ranks.append(mass)
            assert sum(ranks) == n * (1 - delta)
            if (n, delta) == (4, Q(1, 2)):
                assert ranks[::-1] == [Q(a, 5) for a in range(1, 5)]
    print("Frontier endpoints and crossover passed. The switched score support has mass 1 - delta.")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def assert_positive(matrix):
    while matrix:
        assert matrix[0][0] > 0
        matrix = [[row[j] - row[0] * matrix[0][j] / matrix[0][0] for j in range(1, len(row))]
                  for row in matrix[1:]]


def small_splice():
    size = 6
    ids = range(size)
    eps = Q(1, 16384)
    delta = eps**3
    mu = Q(1, 16)
    tau = mu * delta / 40
    radii = [Q(1)] * 2 + [1 / (1 - delta)] * 4
    w = [Q(2, 3)] * 2 + [Q(-1, 3)] * 4
    c = 2 * (1 - delta)
    h = Q(1, 40)
    tilt = (Q(1, 4), Q(3), Q(7, 2))
    heads = [(h, h * (1 + (-1)**i * tilt[i // 2])) for i in ids]
    assert sorted(ids, key=lambda i: dot(heads[i], heads[i]))[:2] == [1, 0]
    jitter = {(0, 1): 1, (2, 3): 1, (0, 2): -1, (1, 3): -1}

    def reference(scores):
        rows = [(*heads[i], radii[i] * scores[i] - h) for i in ids]
        assert all(dot(w, column) == 0 for column in zip(*rows))
        d = [w[i]**2 * (radii[i]**2 - dot(rows[i], rows[i])) for i in ids]
        # Solve for off-diagonal entries directly from the row-sum equations.
        shared = sum(d) / (size - 1)
        gram = [[Q(0) for _ in ids] for _ in ids]
        for a in ids:
            gram[a][a] = d[a]
            for b in range(a):
                noise = Q(jitter.get((b, a), 0), 1024)
                gram[a][b] = gram[b][a] = (shared - d[a] - d[b]) / (size - 2) + noise
        assert all(sum(row) == 0 for row in gram)
        assert_positive([row[:-1] for row in gram[:-1]])
        return rows, gram

    def mark(base, e):
        regular = Q(1, size - 1)
        special = Q(3 - size, 2 * (size - 1))
        gram = [row.copy() for row in base]
        for a, b in combinations(ids, 2):
            entry = eps * (special if e in (a, b) else regular)
            gram[a][b] = gram[b][a] = base[a][b] + entry
        assert_positive(gram)
        assert sum(map(sum, gram)) == eps
        assert [i for i in ids if 2 * sum(gram[i]) != eps] == [e]
        return gram

    for i, rotation in product(range(2), range(4)):
        scores = [mu * (1 - delta / 8), mu * (1 + delta / 8)]
        offsets = (-3, -1, 1, 3)
        scores.extend(mu * (1 - delta + delta * offsets[(j + rotation) % 4] / 16) for j in range(4))
        j = max(range(2, 6), key=scores.__getitem__)
        other = scores.copy()
        other[i] = scores[j] - tau
        other[j] = scores[j] - c * (scores[i] - scores[j] + tau)
        assert min(other[:2]) > max(other[2:]) and len(set(other)) == 6
        left_rows, left = reference(scores)
        right_rows, right = reference(other)
        keep = [a for a in ids if a not in (i, j)]
        lift = [[Q(0) for _ in ids] for _ in ids]
        for a in keep:
            for b in keep:
                lift[a][b] = left[a][b] - right[a][b]
            half = -sum(lift[a]) / 2
            lift[a][i] = lift[i][a] = lift[a][j] = lift[j][a] = half
        lift[i][j] = lift[j][i] = -sum(lift[i])
        assert all(lift[a][a] == sum(lift[a]) == 0 for a in ids)
        lmark = mark(left, i)
        rmark = mark([[right[a][b] + lift[a][b] for b in ids] for a in ids], j)
        assert all(lmark[a][b] == rmark[a][b] for a, b in product(keep, repeat=2))
        joint = [row.copy() for row in lmark]
        for a in [i, *keep]:
            joint[i][a] = joint[a][i] = rmark[i][a]
        joint[i][j] = joint[j][i] = left[i][j] + eps / (size - 1)
        assert_positive(joint)
        rows = [right_rows[a] if a == i else left_rows[a] for a in ids]
        full = [[dot(rows[a], rows[b]) + joint[a][b] / (w[a] * w[b]) for b in ids] for a in ids]
        assert all(full[a][a] == radii[a]**2 for a in ids)
        keys = [(h + rows[a][2]) / radii[a] for a in ids]
        assert len(set(keys)) == 6
        assert [(a, b) for a in range(2) for b in range(2, 6) if keys[b] > keys[a]] == [(i, j)]
        winner = w.copy()
        winner[i] -= 1
        winner[j] += 1
        ds = [dot(row, w) for row in full]
        df = [dot(row, winner) for row in full]
        assert dot(w, ds) > 0 and dot(winner, df) > 0
        assert 100 * dot(winner, ds)**2 < dot(w, ds) * dot(winner, df)
    print("Eight exact six-row splices passed with a nonzero Gram perturbation and absolute cosine below 1/10.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    frontier_and_switch()
    small_splice()
    small_graphs()
    transfer(published_table())
