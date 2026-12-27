"""Exhaustive controls, certificate witnesses and archived work charges."""
import csv
from itertools import product
import random

from menu import BITS, HERE, MASKS, combined, offers, read, solve


def one(a):
    return [[[a[4*(j % 2)+2*w+x] for x in BITS] for w in BITS] for j in range(8)]


def test():
    # A smaller grid repeated at four blocks to stress ties, equality and zeros.
    for a in product(BITS, repeat=8):
        r = one(a)
        opts, got = read(r)
        target = min(sum(min(b[w]) for b in r[:4]) for w in BITS)
        assert solve([opts], [got])[1][0][:2] == [target, target]
        assert len(got) <= 32
        if len(opts) == 1:
            w, = opts
            for t in BITS:
                for bits in MASKS:
                    assert (sum(got.get((4*t+j, 1-w, x), 0) for j, x in enumerate(bits)) >=
                            sum(got[4*t+j, w, x] for j, x in enumerate(bits)))
    rng = random.Random(9743)
    for _ in range(64):
        n = rng.randrange(1, 6)
        rows = [[[[rng.randrange(12) for x in BITS] for w in BITS] for j in range(8)] for _ in range(n)]
        opts, known = zip(*(read(row) for row in rows))
        direct = [{(j, w, x): r[j][w][x] for w in BITS for j in range(8) for x in BITS}
                  for r in rows]
        def points(table):
            return [v[:2] for v in table[1]]
        assert points(solve(opts, known)) == points(solve([BITS]*n, direct))
        for t in BITS:
            p, d, m, nodes = offers(rows, t)
            u, cap, simple, trials = combined(d, m)
            assert u <= cap <= simple
            assert cap >= 16*n-sum(sum(j//4 == t for j, w, x in a) for a in known)
    # Each tile contributes one optional omission with one unit of deficit
    # against the same activation pattern. One shared unit of slack buys one.
    d = [0, 1]+[0]*14
    assert combined(d, [(0, [(1, tuple(d))])]*2)[:3] == (0, 1, 2)
    print("256 binary tables, 64 small multi-tile controls and a coupled slack check")


def stats():
    with (HERE / "prices.csv").open() as f:
        data = [{k: int(v) for k, v in row.items() if k != "name"} for row in csv.DictReader(f)]
    assert [x["i"] for x in data] == list(range(168))
    for label, rs in [("development", data[:14]), ("comparison", data[14:]), ("total", data)]:
        print(label, len(rs), "maps")
        print("  saving / meets lower / lower full / lower strengthened",
              sum(r["paid"] < r["full"] for r in rs), sum(r["paid"] == r["lower"] for r in rs),
              sum(r["full"] == r["lower"] for r in rs), sum(r["single"] < r["lower"] for r in rs))
        for key in ("knots", "work", "fallback", "nodes", "trials"):
            print(" ", key, "sum and max", sum(r[key] for r in rs), max(r[key] for r in rs))
        for weighted in (False, True):
            cells = [sum(r[key]*(512*r["k"] if weighted else 1) for r in rs)
                     for key in ("single", "lower", "paid", "full")]
            _, a, b, c = cells
            print(" ", "terms" if weighted else "cells", *cells, "saved %", f"{100*(c-b)/c:.6f}",
                  "excess %", f"{100*(b-a)/a:.6f}")


if __name__ == "__main__":
    assert __debug__
    test()
    stats()
