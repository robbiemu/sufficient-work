"""Run from the project root. The oracle uses all sublists and dual prices."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
from runpy import run_path


assert __debug__, "Run with assertions enabled"
for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    digest, path = line.split("  ", 1)
    assert sha256(Path(path).read_bytes()).hexdigest() == digest, path

subject = Path("artifacts/tc-overnight/shared/theory/check_side_index.py")
with redirect_stdout(StringIO()) as transcript:
    tested = run_path(str(subject), run_name="__main__")
assert transcript.getvalue().encode() == subject.with_suffix(".txt").read_bytes()
print("Pinned inputs match. Producer stdout matches the saved transcript byte for byte.")


def oracle(row, book, budget, mix):
    pairs = [row[j] for j in book]
    valid = [f for f, s in pairs if s <= budget]
    if not valid:
        return None
    if not mix:
        return min(valid)
    # Maximize the lower envelope of f + price * (s - budget).
    prices = {F(0)}
    for (f, s), (g, t) in combinations(pairs, 2):
        if s != t:
            prices.add(F(g - f, s - t))
    return max(min(f + p * (s - budget) for f, s in pairs)
               for p in prices if p >= 0)


def check_failure(rows, budget, x, mix, witness, limit):
    seen = set()
    for u, t, first, last in witness:
        assert 0 <= u < len(rows)
        if x is None:  # Second-only infeasibility is returned in deterministic mode.
            assert t is None
            passed = [j for j, (_, s) in enumerate(rows[u]) if s <= budget]
        elif mix:
            assert 0 <= t <= 1
            passed = [j for j, (f, s) in enumerate(rows[u])
                      if f + t * (s - f) <= x + t * (budget - x)]
        else:
            assert t is None
            passed = [j for j, (f, s) in enumerate(rows[u]) if f <= x and s <= budget]
        if not passed:
            assert len(witness) == 1 and first is last is None
            return
        assert passed == list(range(first, last + 1))
        assert seen.isdisjoint(passed)
        seen.update(passed)
    assert len(witness) > limit


def compare(rows, budgets):
    q = len(rows[0])
    books = [b for m in range(1, q + 1) for b in combinations(range(q), m)]
    results = {}
    for budget in budgets:
        for mix in (False, True):
            # This list checks only the discrete predecessor used in certificates.
            levels = {f for row in rows for f, s in row if s <= budget}
            if mix:
                for row in rows:
                    for (f, s), (g, t) in combinations(row, 2):
                        if (s - budget) * (t - budget) < 0:
                            levels.add(f + F(budget - s, t - s) * (g - f))
            scores = {}
            for book in books:
                costs = [oracle(row, book, budget, mix) for row in rows]
                if None not in costs:
                    scores[book] = max(costs)
            for m in range(1, q + 1):
                x, plan, lower = tested["solve"](rows, budget, m, mix)
                expect = min((v for b, v in scores.items() if len(b) <= m), default=None)
                assert x == expect, (rows, budget, mix, m, x, expect)
                results[budget, mix, m] = x
                if x is None:
                    assert plan is None
                    check_failure(rows, budget, None, mix, lower, m)
                    continue
                book, rules = plan
                assert scores[book] == x
                assert len(book) == min(len(b) for b, v in scores.items() if v <= x)
                assert len(rules) == len(rows)
                for row, (f, j, k, p) in zip(rows, rules):
                    assert j in book and k in book and 0 <= p <= 1 and (mix or j == k)
                    assert f == oracle(row, book, budget, mix)
                    assert f == p * row[j][0] + (1 - p) * row[k][0] <= x
                    assert p * row[j][1] + (1 - p) * row[k][1] <= budget
                previous = max((z for z in levels if z < x), default=None)
                assert x in levels and (lower is None) == (previous is None)
                if lower is not None:
                    threshold, witness = lower
                    assert threshold == previous
                    check_failure(rows, budget, threshold, mix, witness, m)
    return results


def clip_even(x, lo, hi):
    return round(min(hi, max(lo, x)))


example = [[((2*j - a)**2, (2*j - 2*a)**2) for j in range(1, 5)] for a in (2, 4)]
assert [clip_even(a, 0, 8) % 2 for a in (2, 4)] == [0, 0]
assert [clip_even(v, 0, 1) for v in (1, 2)] == [1, 1]
values = compare(example, [-1, 0, F(1, 2), 2, F(7, 2), 4, 5, 8, 15, 16, 36, 37])
for m, expected in enumerate([(None, None), (16, 14), (16, 10), (16, 10)], 1):
    assert tuple(values[2, mix, m] for mix in (False, True)) == expected
    print("B=2", "M", m, "first losses", *expected,
          "weight bits", 1 + (m-1).bit_length(), "table bits", 2*m)
for b, j in [(4, 3), (16, 2)]:
    assert tested["solve"](example, b, 1, False)[1][0] == (j-1,)
print("M=1 changes from index 3 at B=4 to index 2 at B=16.")

# All six signed ties round to even, then yield the same two transmitted bits.
weights = [F(n, 2) for n in (-19, -11, -5, 5, 13, 19)]
z = [clip_even(a, -12, 12) for a in weights]
assert z == [-10, -6, -2, 2, 6, 10] and {v % 4 for v in z} == {2}
decoded = [-2 - 4*j for j in (-3, -2, 0, 1, 2)]
assert all(-12 <= v <= 12 and v % 4 == 2 for v in decoded)
rows = []
for a, v in zip(weights, (0, 1, -1, 2, F(-5, 2), F(3, 2))):
    pair = (v, F(3, 2) - v)
    rows.append([tuple((u * clip_even(w, -2, 2) - a*w)**2 for w in pair)
                 for u in decoded])
signed = compare(rows, [0, F(1, 16), F(25, 4), 25, F(169, 4), 100, 250, 1000])
print("Signed ties, sparse levels and a negative step passed", len(signed), "comparisons.")

edge = [
    ([(4, 9)], (8, 9, 10)),
    ([(4, 9)] * 4, (0, 9, 12)),
    ([(0, 4), (4, 0)], (0, 1, 2, 3, 4)),
    ([(0, 4), (1, 1), (4, 0)], (0, 1, 2, 3, 4)),
    ([(0, 0), (1, 0), (4, 0)], (-1, 0, 1)),
]
edges = sum(len(compare([row], bounds)) for row, bounds in edge)
assert tested["stab"]([edge[2][0]], 2, 2, True)[0] == (0, 1)
for row, x, b in [(edge[1][0], 4, 9), (edge[2][0], 2, 2), (edge[3][0], 1, 1),
                  (edge[3][0], 0, 0), (edge[4][0], 1, 0)]:
    events = {t: ids for _, t, ids in tested["intervals"]([row], x, b, True)}
    assert len(events) <= 2*len(row)+3
    for k in range(25):
        t = F(k, 24)
        ids = [j for j, (f, s) in enumerate(row) if (24-k)*(f-x)+k*(s-b) <= 0]
        assert ids in events.values() and events.get(t, ids) == ids
print("Singletons, constants, equality and simultaneous prices passed", edges, "comparisons.")

hole = [((min(4*j, 4) - 2*j)**2, 0) for j in range(3)]
assert hole == [(0, 0), (4, 0), (0, 0)]
for row, x, mix in [(hole, 0, False), (hole, 0, True), ([(0, 4), (4, 4), (4, 0)], 2, True)]:
    try:
        tested["stab"]([row], x, x, mix)
    except ValueError as exc:
        assert "hole" in str(exc)
    else:
        raise AssertionError("A nonconsecutive required set escaped detection")
print("Both post-clipping tests and the weighted-only hole were rejected.")
print("All-book optimum, minimum cardinality and certificate comparisons",
      len(values) + len(signed) + edges)
