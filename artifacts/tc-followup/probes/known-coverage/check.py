"""Exact release mass on retained first-query panels. No model or new draws."""
import csv
from fractions import Fraction
from itertools import combinations
from math import comb, prod
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X / "cutoff"))
from bank import banks
from panels import compare, order, query

HALF = [513**i * 500**(31-i) for i in reversed(range(32))]
UNIT = [1]*64


def symmetric(weights, k):
    c = [1]+[0]*k
    for w in weights:
        for j in range(k, 0, -1):
            c[j] += w*c[j-1]
    return c[-1]


def ends(ranks, weights, k):
    """Weighted increasing subsequences with k entries, by final position."""
    assert 0 < k <= len(ranks) == len(weights)
    mass = weights
    for _ in range(1, k):
        mass = [w*sum(mass[j] for j in range(i) if ranks[j] < r)
                for i, (w, r) in enumerate(zip(weights, ranks))]
    return mass


def split(ranks, weights, k):
    n = len(weights)
    assert len(ranks) == 2*n
    a, b = ranks[:n], ranks[n:]
    left = ends(a, weights, k)
    right = ends([-r for r in reversed(b)], weights, k)[::-1]
    return sum(x*sum(y for j, y in enumerate(right) if a[i] < b[j])
               for i, x in enumerate(left))


DEN = {14: symmetric(HALF, 7)**2, 17: comb(64, 17)}


def mass(ranks, cap):
    assert sorted(ranks) == list(range(64))
    if cap == 14:
        return split(ranks, HALF, 7)
    assert cap == 17
    return sum(ends(ranks, UNIT, 17))


def controls():
    for cap, total in DEN.items():
        assert mass(list(range(64)), cap) == total
        assert mass(list(reversed(range(64))), cap) == 0
    # A single inversion at the split. Include both center positions to detect it.
    test = list(range(64))
    test[31:33] = [32, 31]
    assert DEN[14]-mass(test, 14) == (HALF[-1]*symmetric(HALF[:-1], 6))**2
    assert DEN[17]-mass(test, 17) == comb(62, 15)
    # The first nine are last in reverse order. At most one is possible
    # and even one prevents pairing it with any of the other 55.
    bad = list(reversed(range(55, 64)))+list(range(55))
    assert mass(bad, 14) == symmetric(HALF[9:], 7)*symmetric(HALF, 7)
    assert mass(bad, 17) == comb(55, 17)
    assert 20*mass(bad, 14) < DEN[14]
    # Cross-check nonuniform counted subsets of every size on an eight-row case.
    r = [1, 3, 0, 4, 6, 2, 5, 7]
    w = [11, 7, 5, 3]
    for k in range(1, 5):
        def good(s):
            return [r[i] for i in s] == sorted(r[i] for i in s)
        assert split(r, w, k) == sum(prod((w+w[::-1])[i] for i in s)
            for s in combinations(range(8), 2*k) if sum(i < 4 for i in s) == k and good(s))
        assert sum(ends(r, w+w, k)) == sum(prod((w+w)[i] for i in s)
            for s in combinations(range(8), k) if good(s))


def observations():
    with (X/"query-orientations"/"prices.csv").open() as f:
        ref = {(z["group"], z["task"], z["method"]): z for z in csv.DictReader(f)
               if int(z["query"]) == 1}
    assert len(ref) == 240
    for group, task, name, length, parts, full in banks():
        target = order(full, 1)
        views = [("key", length, parts[0])]
        if name != "all":
            d = next(i for i, g in enumerate(parts) if 10*query(g, 1) >= 9*query(full, 1))
            views = [("head", 0, parts[0]), ("suffix", d, parts[d])]
        for label, depth, g in views:
            guess = order(g, 1)
            ranks = [target.index(i) for i in guess]
            m, h, cosine, _ = compare(guess, target, full)
            z = ref.pop((group, task, label))
            assert (m, h, length, depth) == tuple(int(z[c]) for c in ("disc","hits","blocks","depth"))
            assert f"{cosine:.9f}" == z["cosine"]
            assert sum(i > j for i, j in combinations(ranks, 2)) == m
            for cap, total in DEN.items():
                a = mass(ranks, cap)
                assert 0 <= a <= total and (a == total) == (m == 0)
                if m >= 505:
                    assert 20*a <= total
                yield label, task, length, depth, m, cap, a
    assert not ref


def show(rows, label, cap):
    group = [(t,l,d,m,a) for p,t,l,d,m,k,a in rows if p == label and cap == k]
    n, total = len(group), DEN[cap]
    assert n == len({t for t,*_ in group}) == (32 if label == "key" else 104)
    partial = 64*sum(d for _,_,d,_,_ in group)
    direct = 64*sum(l for _,l,_,_,_ in group)
    print(label, cap, "n, perfect, good", n, sum(m == 0 for *_,m,a in group),
          sum(m <= 504 for *_,m,a in group))
    def fmt(num, den=total):
        return f"{float(Fraction(num,den)):.10g}" if den else "undefined"
    approve = sum(a for *_,a in group)
    wrong = sum(a for *_,m,a in group if m >= 505)
    print("  E approvals, fraction, wrong, wrong/approved", fmt(approve),
          fmt(approve, n*total), fmt(wrong), fmt(wrong, approve))
    for kind, subset in (("all", group), ("good", [r for r in group if r[3] <= 504]),
                         ("bad", [r for r in group if r[3] >= 505])):
        if not subset:
            print(" ", kind, "none")
            continue
        t,_,_,m,a = max(subset, key=lambda r:r[-1])
        print(" ", kind, "positive, n, max, task, discordant",
              sum(r[-1] > 0 for r in subset), len(subset), fmt(a), t, m)
    # Full gradient rows can reuse all full probes on fallback.
    extra = (64-cap)*(n*total-approve)
    complete = cap*n*total+extra
    resume = sum((64*total-(64-cap)*a)*(l-d) for _,l,d,_,a in group)
    restart = sum((64*total-(64-cap)*a)*l for _,l,d,_,a in group)
    print("  probes, E additional, E full rows", cap*n, fmt(extra), fmt(complete))
    print("  query, candidate direct, proxy, E continued, E restarted",
          direct//64, direct, partial, fmt(partial*total+resume), fmt(partial*total+restart))


if __name__ == "__main__":
    assert __debug__
    controls()
    rows = list(observations())
    for label in ("head", "suffix", "key"):
        for cap in DEN:
            show(rows, label, cap)
