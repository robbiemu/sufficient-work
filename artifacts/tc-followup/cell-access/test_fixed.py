"""Exhaust the h=2 binary certificates and positive races. All arithmetic exact."""
from collections import Counter
import csv
from itertools import combinations, product, permutations
from fractions import Fraction as Q
from math import comb

from fixed import BITS, HERE, merge, price, step, sweep


def rows(a):
    return [[[a[4*t+2*w+j]] for w in BITS] for t in BITS for j in BITS]


def front(a):
    return tuple(sorted(set((b, c) for b, c, _ in
                          merge([(0, 0, 0)], [(tuple(sum(a[4*t+2*w:4*t+2*w+2])
                                                      for t in BITS), w) for w in BITS], 0)[0])))


def brute(a):
    p = front(a)
    for size in range(9):
        for paid in combinations(range(8), size):
            if all(front(tuple(a[j] if j in paid else substitute for j in range(8))) == p
                   for substitute in (0, 9)):
                return size
    raise AssertionError


def minimax(h, r):
    # h winning cells and r compulsory losing cells in random order.
    law = sum(Q(j*comb(j-1, r-1), comb(h, r)) for j in range(r, h+1))
    assert law == Q(r*(h+1), r+1)
    return (h+law)/(h+r)


def tests():
    tie = rows((1, 1, 1, 1, 2, 1, 1, 1))
    assert step(tie) == ([((2, 2), 1)], 7)
    zero, positive = Counter(), Counter()
    for a in product(BITS, repeat=8):
        row = rows(a)
        opt = brute(a)
        assert price(row)[0] == opt
        choices, paid = step(row)
        p = tuple((b, c) for b, c, _ in merge([(0, 0, 0)], choices, 0)[0])
        assert p == front(a) and opt <= paid
        zero[opt] += 1
    for a in product((1, 2, 3), repeat=8):
        row = rows(a)
        opt, w, need = price(row)
        choices, paid = step(row)
        assert opt <= paid and paid*3 <= opt*4
        if w is not None:
            assert paid == 4+sum(next(j for j in (1, 2)
                                      if sum(a[4*t+2*(1-w):4*t+2*(1-w)+j]) >=
                                      sum(a[4*t+2*w:4*t+2*w+2])) for t in BITS)
        else:
            assert paid == 8
        positive[paid-opt] += 1
    print("two blocks, binary exact prices", sorted(zero.items()))
    print("two blocks, positive excess", sorted(positive.items()))
    for h in (1, 2, 3, 4, 8, 16, 64):
        val, arg = max((minimax(h, r), r) for r in range(1, h+1))
        print("h", h, "deterministic", Q(2*h, h+1), "randomized", val, "at", arg)
    h = 4
    for r in range(1, h+1):
        allpaid = 0
        for order in permutations(range(h)):
            keys = set()

            def access(t, w, j):
                assert (t, w, j) not in keys
                keys.add((t, w, j))
                return r if w == 0 else (h if j < r else 1)
            choices = sweep(h, access, {(t, w): order for t in BITS for w in BITS})
            assert choices == [0]
            allpaid += len(keys)
        assert Q(allpaid, 24*2*(h+r)) == minimax(h, r)
    print("all 96 four-block orders match")


def totals():
    with (HERE / "fixed.csv").open() as f:
        bank = [dict((k, int(v)) for k, v in row.items() if k != "name") for row in csv.DictReader(f)]
    assert [r["i"] for r in bank] == list(range(168))
    for part, cases in [("development", bank[:14]), ("comparison", bank[14:]), ("all", bank)]:
        print(part, "maps", len(cases), "knots", sum(x["knots"] for x in cases),
              "trades", sum(x["trade"] for x in cases))
        print("  maps saving / minimum / all necessary", sum(x["paid"] < x["full"] for x in cases),
              sum(x["paid"] == x["minimum"] for x in cases), sum(x["minimum"] == x["full"] for x in cases))
        print("  per task cover sizes", [sum(x[f"r{j}"] for x in cases) for j in range(1, 5)])
        for weight in (False, True):
            vals = [sum(x[k]*(512*x["k"] if weight else 1) for x in cases)
                    for k in ("minimum", "paid", "full")]
            l, y, f = vals
            print("  "+("terms" if weight else "cells"), *vals, "saved %", f"{100*(f-y)/f:.6f}",
                  "excess %", f"{100*(y-l)/l:.6f}")
        print("  branch trials", sum(x["work"] for x in cases), max(x["work"] for x in cases))
    print("max additive gap", max((x["paid"]-x["minimum"], x["i"]) for x in bank))


if __name__ == "__main__":
    assert __debug__
    tests()
    totals()
