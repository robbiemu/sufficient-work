"""Independent interface checks against the fixed public tables."""
from itertools import accumulate, combinations, product
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "interfaces"))
import values
import counts
import replay
from windows import sums


def thresholds():
    n, top = 6, (1 << 138) - 1
    tick = 81000000 << 88
    p = [tick + 32*x for x in (3, 3, 3, 5, 10, 5)]
    costs = sums(p)
    for tied, b0 in product((False, True), (0, top - sum(p))):
        a = [tick + 32*x for x in ((3, 3, 3, 8, 2, 5) if tied else (6, 9, 1, 8, 2, 5))]
        gains = sums(a)

        def read(b):
            best = max((gains[m] for m, x in enumerate(costs) if b0+x <= b), default=None)
            if best is None:
                return None, None
            opts = [m for m, x in enumerate(costs) if b0+x <= b and gains[m] == best]
            return top-best, (min if opts[0].bit_count() % 2 else max)(opts)

        def first(predicate):
            l, r = -1, top
            for _ in range(138):
                mid = (l+r)//2
                if predicate(mid):
                    r = mid
                else:
                    l = mid
            assert l+1 == r and predicate(r) and not predicate(l)
            return r

        def loss(b):
            return read(b)[0]

        f0 = loss(first(lambda b: loss(b) is not None))
        den = f0 - loss(top)

        def count(b):
            f = loss(b)
            return -1 if f is None else (2*n*(f0-f) + den)//(2*den)

        v = [first(lambda b: count(b) >= j) for j in range(n+1)]
        pairs = [(y-x, loss(x)-loss(y)) for x, y in zip(v, v[1:])]
        assert pairs == sorted(zip(p, a), key=lambda t: (t[0], -t[1]))

        def mask(b):
            return read(b)[1]

        u = [first(lambda b: mask(b) is not None and mask(b).bit_count() >= j)
             for j in range(n+1)]
        assert u == v and u[0] == b0
        prices = [y-x for x, y in zip(u, u[1:])]
        prev, labels = 0, [None]*n
        for j, price in enumerate(prices, 1):
            if j == n or price != prices[j]:
                end = mask(u[j])
                for k in range(n):
                    if (end ^ prev) >> k & 1:
                        labels[k] = price
                prev = end
        assert labels == p
        if tied:
            assert mask(u[1]) & mask(u[2]) == 0
        else:
            for j in range(1, n+1):
                best = sorted(range(n), key=a.__getitem__)[-j:]
                assert mask(u[0]+sum(sorted(labels)[-j:])) == sum(1 << k for k in best)
    print("Six-tile inversions at both 138-bit endpoints, tied and strict gains", 4)


def lexicographic():
    n = 6
    groups = [[m for m in range(1 << n) if m.bit_count() == j] for j in range(n+1)]
    passed = cases = 0
    for gaps in product(range(1, 7), repeat=n-1):
        a = list(accumulate(gaps, initial=0))
        gains = sums(a)
        test = all(a[j] + sum(a[:h-1]) > sum(a[j-h:j])
                   for j in range(n) for h in range(1, (j+1)//2+1))
        strict = all(gains[x] < gains[y] for ms in groups for x, y in zip(ms, ms[1:]))
        assert test == strict
        passed += test
    for prices in product(range(40, 43), repeat=n):
        costs = sums(prices)
        for b in set(costs):
            k = max(j for j, c in enumerate(accumulate(sorted(prices), initial=0)) if c <= b)
            remain, chosen = b, 0
            for i in reversed(range(n)):
                if k and prices[i]+sum(sorted(prices[:i])[:k-1]) <= remain:
                    remain -= prices[i]
                    k -= 1
                    chosen |= 1 << i
            assert k == 0 and chosen == max((m.bit_count(), m) for m, c in enumerate(costs) if c <= b)[1]
            cases += 1
    print("Strict priorities among 7776 gap words, greedy mask queries", passed, cases)


def widths():
    left, right = [values.c.model(t) for t in (0, 1)]
    g, n = right.g, right.n
    assert g == 76 and left.n == n
    for t in (0, 1):
        _, zl, zh, hl, hh, k, _ = values.c.pk.geometry(t, g)
        assert (k+zl+hl if not t else -(k+zh+hh)) > 80192465 << 88
        assert g*(hh-hl) < g*(1277318 << 88) < 2*(80192465 << 88)

    def box(side):
        # Free slots before, between and after the sorted digits are symmetric.
        total = comb(side+g-1, g)
        return total, total*g*(side-1)//2, total*(side-1)//(g+1)

    full = box(n)
    shell = tuple(a-b for a, b in zip(full, box(n-1), strict=True))
    mass = 0
    for rule in right.laws:
        number, digits, minima = shell if rule.start else full
        length = rule.end-rule.start+1
        shifts = length*(rule.start+rule.end)//2
        mass += length*(rule.base*number + rule.digits*digits + rule.smallest*minima)
        mass += shifts*number*rule.shift
    sorted_radix = mass//(256*32**2)
    assert sorted_radix == values.second().radix
    (n1, n2), _ = counts.expanded_counts()
    f = factorial(g)
    assert n1*n2 % f == 0
    sizes = (n1*n2//f, left.radix*sorted_radix, n2, right.radix, n2*f,
             right.radix*f, right.radix*(n**g-(n-1)**g))
    bits = tuple((v-1).bit_length() for v in sizes)
    assert bits == (15558, 15559, 7964, 7964, 8334, 8334, 15717)
    print("Value, public and private priority, unrestricted choice upper", *bits)


def singleton():
    # No free digit at a positive shift. Two interior blocks have no valid site.
    data = ({(0, 16, 0, 0, 3, 0): 1}, 0, 96, 0, 0, -9, 0)
    table = values.Ordered(values.c.Coder(data, 1, list(product((0, 16, 32), repeat=2)), 9))
    legal = {}
    for k in range(table.radix):
        try:
            legal[k] = table.unpack(k)
        except ValueError as e:
            assert str(e) == "unused baseline index"
        else:
            assert table.pack(*legal[k]) == k
    assert table.radix == 6 and legal == {0: (9, [-9]), 4: (169, [87])}
    print("Sorted singleton alphabet, legal and unused addresses", len(legal), table.radix-len(legal))


def fixed_bank():
    def task(t, words):
        table = replay.losses(replay.make(words, t, 0, 0), t, 76)
        return sum(x for x, _ in table), [y-x for x, y in table]

    _, other = task(1, list(reversed(range(76))))
    p = [-x for x in other]
    assert p == sorted(set(p))
    threshold = p[0]+p[3]
    assert threshold == p[1]+p[2]
    omitted = [(i, j) for i, j in combinations(range(76), 2) if p[i]+p[j] >= threshold]
    for head, excluded in [([0, 1, 2, 4], [(1, 2)]), ([0, 2, 3, 4], [(0, 3)]),
                           ([0, 1, 2, 3], [(0, 3), (1, 2)])]:
        _, a = task(0, head+list(range(5, 77)))
        assert a == sorted(set(a))
        best = min(a[i]+a[j] for i, j in omitted)
        assert [(i, j) for i, j in omitted if a[i]+a[j] == best] == excluded
    pair = (task(0, [1 << i for i in range(76)]), task(1, [i % 3 for i in range(76)]))
    address = values.encode(pair)
    wire = address.to_bytes(1945, "big")
    assert wire[0] < 128
    decoded = values.decode(int.from_bytes(wire, "big"))
    assert [x for x, _ in decoded] == [x for x, _ in pair]
    assert list(zip(decoded[1][1], decoded[0][1])) == sorted(zip(pair[1][1], pair[0][1]))
    assert address == values.encode(tuple((x, a[17:]+a[:17]) for x, a in pair))
    print("Full bank, 2850 omissions per test, opposite unique winners and tie")
    print("Canonical wire bytes with three distinct prices", len(wire))


if __name__ == "__main__":
    assert __debug__
    thresholds()
    lexicographic()
    widths()
    singleton()
    fixed_bank()
