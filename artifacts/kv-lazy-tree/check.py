"""Exhaust the complete finite joint law of an adaptive, two-head retrieval.

Five rows have independent marks in {1,2,3,4}; heads share each mark.
The exact window contains the maximizer, with weight one. At levels 0,1
each active head requests the set with mark <= min(4, weight*4*2**level).
Head 0 stops at one true hit and head 1 at two, or at the last level.
This sample-dependent stopping test isolates retrieval from Li's certificate.
"""
from collections import Counter, namedtuple
from fractions import Fraction as F
from itertools import product
from math import prod

M = 4
W = ((3, 1), (1, 1), (1, 2), (1, 1), (1, 1))  # weights in units of 1/M
N = len(W)
ROOT = tuple(range(N))
LEAVES = ((0, 1), (2, 3), (4,))
BRANCHES = {ROOT: ((0, 1), (2, 3, 4)), (2, 3, 4): ((2, 3), (4,))}
NODES = tuple(BRANCHES) + LEAVES
LEAF = {i: r for r in LEAVES for i in r}
UPPER = {r: tuple(max(W[i][h] for i in r) for h in range(2)) for r in NODES}
Outcome = namedtuple("Outcome", "history sampled candidates triggered")


def request_loop(fetch):
    active = [0, 1]
    history = []
    for level in range(2):
        for head in tuple(active):
            hit = tuple(sorted(fetch(head, level)))
            history.append((head, level, hit))
            if len(hit) >= head + 1:
                active.remove(head)
    return tuple(history)


def sampled(history):
    return frozenset(i for _, _, hits in history for i in hits)


def cutoff(weights, history):
    return min(M, max(weights[h] << j for h, j, _ in history))


def dense_history(z, excluded=()):
    return request_loop(lambda h, j: [i for i in ROOT
                                      if i not in excluded and z[i] <= W[i][h] << j])


def dense(z):
    history = dense_history(z)
    candidates = frozenset(i for i in ROOT if z[i] <= cutoff(UPPER[LEAF[i]], history))
    triggered = frozenset(r for r in NODES if min(z[i] for i in r)
                          <= cutoff(UPPER[r], history))
    return Outcome(history, sampled(history), candidates, triggered)


def ways(size, mark):
    return (M - mark + 1)**size - (M - mark)**size


class Branch(Exception):
    pass


def lazy(choose, broken=False):
    """Knows only minima where exposed and accesses row weights after a hit."""
    marks = range(1, M + 1)
    minima = {ROOT: choose({m: ways(N, m) for m in marks})}
    candidates, triggered = set(), set()

    def fetch(h, j):
        hits = []

        def visit(r, inherited):
            bound = UPPER[r] if r in UPPER else inherited
            if minima[r] > bound[h] << j:
                return
            if r in UPPER:
                triggered.add(r)
            if len(r) == 1:
                i = r[0]
                candidates.add(i)
                if minima[r] <= W[i][h] << j:
                    hits.append(i)
                return
            left, right = BRANCHES.get(r, (r[:1], r[1:]))
            if left not in minima:
                corrupt = broken and r == ROOT
                pairs = {(x, y): ways(len(left), x) * ways(len(right), y)
                         for x, y in product(marks, repeat=2)
                         if corrupt or min(x, y) == minima[r]}
                if not corrupt:
                    assert sum(pairs.values()) == ways(len(r), minima[r])
                minima[left], minima[right] = choose(pairs)
            visit(left, bound)
            visit(right, bound)

        visit(ROOT, None)
        return hits

    history = request_loop(fetch)
    return Outcome(history, sampled(history), frozenset(candidates), frozenset(triggered))


def lazy_law(broken=False):
    """Branch exactly over new choices, restarting with the known prefix."""
    law = Counter()

    def descend(prefix, probability):
        known = iter(prefix)

        def choose(options):
            try:
                return next(known)
            except StopIteration:
                raise Branch(options) from None

        try:
            law[lazy(choose, broken)] += probability
        except Branch as new_draw:
            options, = new_draw.args
            total = sum(options.values())
            for choice, count in options.items():
                descend(prefix + (choice,), probability * F(count, total))

    descend((), F(1))
    assert sum(law.values()) == 1
    return law


def check_shadow(z, outcome, actual, expected):
    for region in NODES:
        shadow = dense_history(z, region)
        envelope = F(cutoff(UPPER[region], shadow), M)
        p = [F(cutoff(W[i], shadow), M) for i in region]
        actual["trigger", region] += region in outcome.triggered
        actual["hit", region] += bool(outcome.sampled.intersection(region))
        expected["trigger", region] += 1 - (1 - envelope)**len(region)
        expected["hit", region] += 1 - prod(1 - v for v in p)
    for i in ROOT:
        shadow = dense_history(z, (i,))
        actual["false", i] += i in outcome.candidates.difference(outcome.sampled)
        expected["false", i] += F(cutoff(UPPER[LEAF[i]], shadow) - cutoff(W[i], shadow), M)


def main():
    dense_law, actual, expected = Counter(), Counter(), Counter()
    for z in product(range(1, M + 1), repeat=N):
        out = dense(z)
        dense_law[out] += F(1, M**N)
        check_shadow(z, out, actual, expected)
    assert lazy_law() == dense_law
    assert actual == expected
    print(f"{M**N} dense assignments, {len(dense_law)} outcomes, {len(expected)} shadow identities")
    for label, quantity in (
        ("sampled", lambda a: len(a.sampled)),
        ("false candidates", lambda a: len(a.candidates - a.sampled)),
        ("splits", lambda a: len(a.triggered.intersection(BRANCHES))),
    ):
        mean = sum(p * quantity(o) for o, p in dense_law.items())
        print(f"expected {label} = {mean}")

    # Compare histories alone, discarding auxiliary workload observables.
    def histories(law):
        result = Counter()
        for outcome, p in law.items():
            result[outcome.history] += p
        return result

    bad, good = histories(lazy_law(broken=True)), histories(dense_law)
    tv = sum(abs(bad[s] - good[s]) for s in bad.keys() | good.keys()) / 2
    assert tv > 0
    print(f"independent child redraw changes the history law by TV = {tv}")
    first, second = F(1, 4), F(1, 2)
    assert first + (1 - first) * second == F(5, 8) != second
    assert first * first + (1 - first) * second == F(7, 16) != second


if __name__ == "__main__":
    main()
