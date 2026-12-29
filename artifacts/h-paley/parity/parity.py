"""Restored row and curve counts, with an exhaustive binary cycle check.

With --full, check both four-row laws at all eligible primes below 600.
"""
import argparse
from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import comb, isqrt
from operator import and_


def require(condition, *case):
    if not condition:
        raise ValueError(case)


def arithmetic(q):
    """Base-three digits represent the two extension fields modulo X^d - X - 1."""
    if q not in (27, 243):
        require(q > 2 and all(q % i for i in range(2, isqrt(q) + 1)), "prime", q)
        return (lambda x, y: x*y % q), (lambda x, y: (x-y) % q)
    d = 3 if q == 27 else 5
    digits = [tuple(x // (3**i) % 3 for i in range(d)) for x in range(q)]

    def encode(a):
        return sum((x % 3) * 3**i for i, x in enumerate(a))

    def multiply(a, b):
        c = [0] * (2*d-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        for i in reversed(range(d, 2*d-1)):
            c[i-d] += c[i]
            c[i-d+1] += c[i]
        return encode(c[:d])

    mul = [[multiply(a, b) for b in digits] for a in digits]
    sub = [[encode(x-y for x, y in zip(a, b)) for b in digits] for a in digits]
    require(all(len(set(row)) == q for row in mul[1:]), "not a field", q)
    return (lambda x, y: mul[x][y]), (lambda x, y: sub[x][y])

class Field:
    def __init__(self, q):
        self.q = q
        self.mul, self.sub = mul, sub = arithmetic(q)
        roots = Counter(mul(y, y) for y in range(q))
        self.chi = [roots[x]-1 for x in range(q)]
        self.inv = [0] + [next(y for y in range(q) if mul(x, y) == 1)
                          for x in range(1, q)]
        self.delta = [1 + sum(roots[mul(mul(x, sub(x, 1)), sub(x, u))]
                              for x in range(q)) for u in range(q)]
        self.rows = [(1 << q) + sum(1 << x for x in range(q)
                                    if roots[sub(x, a)] == 2) for a in range(q)]
        if q % 4 == 3:
            require(all(row.bit_count() == (q+1)//2 for row in self.rows), "rows")
            require(all((r & s).bit_count() == (q+1)//4
                        for r, s in combinations(self.rows, 2)), "pairs")

    def sign(self, a, b):
        return self.chi[self.sub(b, a)]

    def count(self, labels):
        return reduce(and_, (self.rows[i] for i in labels)).bit_count()

    def div(self, a, b):
        require(b, "division by zero")
        return self.mul(a, self.inv[b])

    def parameter(self, a, b, c, d):
        sub = self.sub
        if a is None:
            return self.div(sub(c, b), sub(d, b))
        u = self.div(sub(c, b), sub(c, a))
        return u if d is None else self.mul(u, self.div(sub(d, a), sub(d, b)))

    def cyclic(self, tri):
        a, b, c = tri
        return self.sign(a, b) == self.sign(b, c) == self.sign(c, a)

    def test_parity(self, labels):
        m = (self.q+1)//4
        val = self.count(labels)
        source = 0
        for a in labels:
            rest = tuple(b for b in labels if b != a)
            degree = sum(self.sign(a, b) == 1 for b in rest)
            cycles = sum(self.cyclic((a, b, c)) for b, c in combinations(rest, 2))
            source += degree == 3
            val -= (degree + cycles) * self.count(rest)
        require((val - m*source) % 2 == 0, "tournament", self.q, labels)
        return val % 2

    def five(self, c, d):
        z = self.div(c, d)
        w = self.div(self.sub(1, d), self.sub(1, c))
        args = c, d, z, w, self.mul(z, w)
        val = sum(e * self.delta[u] * (-1 if self.chi[u] == self.sign(u, 1) == 1 else 1)
                  for e, u in zip((1, -1, -1, -1, 1), args))
        correction = (self.chi[c] < 0) + (self.chi[d] < 0 and
                                          self.sign(c, 1) == self.sign(d, 1))
        require((val - 4*(self.q+1)*correction) % 32 == 0,
                "weighted", self.q, c, d, val)
        return int(val % 32 != 0)

    def normalized(self):
        q = self.q
        rows = curves = 0
        for c, d in combinations(range(2, q), 2):
            rows += 2*self.test_parity((0, 1, c, d))
            curves += self.five(c, d) + self.five(d, c)
        bit = (q+1)//4 % 2
        require(rows == bit*(q-3)*(q-5)//2, "row corrections", q)
        require(curves == bit*(q-3)*(2*q-1)//4, "curve corrections", q)
        return (q-2)*(q-3), rows, curves

    def term(self, a, b, c, d):
        def bit(i, j):
            return int(j is not None and self.sign(i, j) < 0)
        r = bit(a, d) + bit(b, c) - bit(a, c) - bit(b, d)
        s = bit(a, b) + bit(c, d) - bit(a, c) - bit(b, d)
        u = self.parameter(a, b, c, d)
        require(((-1)**r, (-1)**s) == (self.chi[u], self.sign(u, 1)), "winding")
        beta = -1 if r % 2 == s % 2 == 0 else 1
        return beta*self.delta[u], 2*(self.q+1)*(r*s-2*r), bool(r*s % 2)

    def cycles(self, order):
        """Check all integral cycles by elimination on cone boundaries."""
        transitive = {}
        border = {}
        for tri in combinations(order, 3):
            lhs, rhs, critical = self.term(*tri, None)
            require(critical == self.cyclic(tri), "cyclic", tri)
            if not critical:
                transitive[tri] = 1 << len(transitive)
            border[tri] = lhs - rhs
        pivots = {}
        critical_count = 0
        for panel in combinations(order, 4):
            lhs, rhs, critical = self.term(*panel)
            faces = [panel[:i] + panel[i+1:] for i in range(4)]
            require(critical == (sum(t not in transitive for t in faces) == 1),
                    "critical", panel)
            # Every cycle is a sum of boundaries of panel + infinity.
            # Doubles of all these boundaries must satisfy the formula.
            signed = sum((-1)**i * border[t] for i, t in enumerate(faces))
            defect = lhs - rhs + signed
            require(defect % 32 == 0, "double", panel)
            if not critical:
                continue
            critical_count += 1
            # The possible odd coefficients are the kernel on transitive
            # faces. The next bit of the defect must vanish on that kernel.
            col = sum(transitive.get(t, 0) for t in faces)
            bit = defect // 32 % 2
            while col:
                j = col.bit_length()
                if j not in pivots:
                    pivots[j] = col, bit
                    break
                prev, error = pivots[j]
                col ^= prev
                bit ^= error
            else:
                require(not bit, "cycle", panel)
        return comb(len(order), 4), critical_count, critical_count - len(pivots)

def check_box(q, pairs, expected):
    f = Field(q)
    total = triples = fourth = 0
    for ijkl in product((0, 1), repeat=4):
        marks = tuple(row[i] for row, i in zip(pairs, ijkl))
        u = f.parameter(*marks)
        require(f.chi[u] == f.sign(u, 1) == -1, "box", q, marks)
        s = (-1)**sum(ijkl)
        total += s*f.delta[u]
        if marks[0] is None:
            triples += s*f.count(marks[1:])
        else:
            fourth += s*f.count(marks)
    require(total == expected, "curve difference", q, total)
    return triples, fourth


def seven():
    pairs = ((None, 11), (0, 6), (1, 18), (19, 35))
    require(check_box(47, pairs, 64) == (-1, -3), "modulus four")
    pairs = ((3, 34), (0, 4), (1, 14), (7, 12))
    require(check_box(43, pairs, -64)[1] == 4, "eight rows")
    check_box(29, ((None, 3), (0, 6), (1, 22), (17, 21)), 32)

    f = Field(43)
    labels = (0, 1, 10, 2, 23, 18, 34)
    out = []
    panels = []
    for i, a in enumerate(labels):
        pos = tuple(x for x in labels if f.sign(a, x) == 1)
        neg = tuple(x for x in labels if f.sign(a, x) == -1)
        require(set(pos) == {labels[(i+j) % 7] for j in (1, 2, 4)}, "Paley seven")
        out.append(pos)
        panels.extend(((a, *pos), (a, *neg)))
    trans = [t for t in combinations(labels, 3) if not f.cyclic(t)]
    n = [sum(map(f.count, group)) for group in (panels, trans, out)]
    require(n == [50, 117, 38] and (n[0]-n[1]-n[2]-11) % 8 == 4, "seven rows", n)
    require(f.cycles(labels) == (35, 14, 1), "rank")
    print("sharp cases", 47, 43, 29, "Paley seven", n)


def panel(q, labels):
    """Direct columns, including the all-positive one. No curve table."""
    squares = {a*a % q for a in range(1, q)}
    rows = [(1 << q) + sum(1 << ((x + i) % q) for x in squares) for i in labels]
    signs = tuple((j-i) % q in squares for i, j in combinations(labels, 2))
    counts = [tuple(reduce(and_, g).bit_count() for g in combinations(rows, k))
              for k in range(3, len(rows)+1)]
    mask = (1 << (q+1)) - 1
    cells = [mask]
    for row in rows:
        cells = [piece & half for piece in cells for half in (mask ^ row, row)]
    require(cells[-1].bit_count() == counts[-1][0], "end cell")
    return signs, counts, Counter(map(int.bit_count, cells))


def boundaries():
    require(panel(31, (0, 1, 12, 13))[2] == {2: 16}, "balanced 31")
    _, counts, cells = panel(47, (0, 1, 36, 39))
    require(counts[0] == (6,)*4 and cells == {2: 8, 4: 8}, "47")
    for p, c, u, v, values in ((79, 3, 18, 42, (6, 4)), (127, 2, 14, 45, (5, 7))):
        s, a, _ = panel(p, (0, 1, c, u))
        t, b, _ = panel(p, (0, 1, c, v))
        require(s == t and a[0] == b[0] and (a[1][0], b[1][0]) == values,
                "same triples", p, a, b)
    for p, p1, p2 in ((31, (0, 1, 3, 8, 14), (0, 1, 3, 5, 16)),
                      (3167, (0, 1, 97, 1478, 2366), (0, 1, 97, 1478, 1621))):
        s, a, h1 = panel(p, p1)
        t, b, h2 = panel(p, p2)
        require(s == t and all((x-y) % 2 == 0 for u, v in zip(a[:-1], b[:-1])
                                for x, y in zip(u, v)), "lower bits", p)
        require((a[-1][0] - b[-1][0]) % 2 == 1, "five rows")
        if p == 3167:
            require(h1 == {99: 32} and all(x % 2 == 0 for x in h2), "balanced five")
        print("five rows", p, a[-1][0], b[-1][0])


def run(full):
    boundaries()
    seven()
    totals = {3: Counter(), 7: Counter()}
    fields = {27, 243} if full else {27}
    fields.update(q for q in range(7, 600 if full else 80, 4)
                  if all(q % i for i in range(2, isqrt(q)+1)))
    for q in sorted(fields):
        f = Field(q)
        pairs, rows, curves = f.normalized()
        totals[q % 8].update(fields=1, pairs=pairs, rows=rows, curves=curves)
        if q <= 31:
            print("cycles", q, f.cycles(range(q)))
    for residue, tally in totals.items():
        print("mod 8", residue, sorted(tally.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    run(parser.parse_args().full)
