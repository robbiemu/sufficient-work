"""Finite comparison of packed and direct Paley extensions, including quartics."""
from itertools import combinations, permutations, product
from math import isqrt, prod


def check(ok):
    if not ok:
        raise AssertionError("packed extension disagrees with direct intersections")


class Core:
    def __init__(self, q):
        self.q = q
        self.points = range(q)
        self.chi = [-1]*q
        self.chi[0] = 0
        for x in range(1, q):
            self.chi[x*x % q] = 1
        self.I = [self.plus((0, 1, z)) for z in self.points]
        self.S = [sum(self.chi[j*(j-1)*(j-z) % q] for j in self.points) for z in self.points]

    def plus(self, rows):
        return sum(all(self.chi[j-r] > 0 for r in rows) for j in self.points)

    def moment(self, rows):
        return sum(prod(1 if self.chi[j-r] > 0 else -1 for r in rows)
                   for j in self.points)

    def targets(self, rows, quartic):
        for k in range(2, 4 if quartic else 3):
            count = self.plus if k == 2 else self.moment
            for pos in combinations(range(len(rows)-1), k):
                yield pos, count, count([rows[r] for r in pos]+[rows[-1]])


class Slots:
    """Python uses direct modular arithmetic for external packing and decoding."""
    def __init__(self, core, rows):
        self.core, self.rows, self.q = core, rows, core.q
        self.mod = []
        p = self.q
        while len(self.mod) < len(rows):
            p += 1
            if all(p % j for j in range(2, isqrt(p)+1)):
                self.mod.append(p)
        P = prod(self.mod)
        self.E = [(P//p)*pow(P//p, -1, p) for p in self.mod]

    def control(self, flags):
        return sum(e for e, active in zip(self.E, flags, strict=True) if active)

    def read(self, value):
        return [value % p for p in self.mod]

    def push(self, values, shifts):
        # Translation in each slot. Index q denotes infinity.
        for bit in range((self.q-1).bit_length()):
            step = 1 << bit
            c = self.control(t & step for t in shifts)
            values = [values[j]+c*(values[(j-step) % self.q]-values[j])
                      for j in self.core.points]+[values[-1]]
        return values

    def reciprocal(self, values, sign):
        q = self.q
        return [values[q]]+[values[sign*pow(j, -1, q) % q] for j in range(1, q)]+[values[0]]

    def affine(self, values, scales, shifts):
        # U(t) J U(1/t) J U(t) J dilates by t^2. Negate nonsquares separately.
        q = self.q
        c = self.control(self.core.chi[x] < 0 for x in scales)
        roots = [pow(x*self.core.chi[x], (q+1)//4, q) for x in scales]
        for offsets in (roots, [pow(x, -1, q) for x in roots], roots):
            values = self.push(self.reciprocal(values, -1), offsets)
        values = [values[j]+c*(values[-j % q]-values[j]) for j in self.core.points]+[values[q]]
        return self.push(values, shifts)

    def triple(self, positions, target):
        i, j = positions
        pairs = [(r[i], r[j]) if self.core.chi[r[j]-r[i]] > 0 else (r[j], r[i])
                 for r in self.rows]
        base = [int(t >= 2 and h == target) for t, h in enumerate(self.core.I)]+[0]
        return self.affine(base, [(b-a) % self.q for a, b in pairs], [a for a, _ in pairs])

    def quartic(self, positions, target):
        q, chi = self.q, self.core.chi
        roots = [[r[i] for r in self.rows] for i in positions]
        a, b, d = roots
        A, B = [[pow(x-y, -1, q) for x, y in zip(col, d)] for col in [a, b]]
        scales = [(y-x) % q for x, y in zip(A, B)]
        new = [self.push([int(chi[-z] == 1) for z in range(q)]+[0], r) for r in roots]
        answer = [0]*q
        old = [tuple(chi[x-y] for x, y in combinations(row, 2)) for row in zip(*roots)]
        for signs in sorted(set(old)):
            c = self.control(s == signs for s in old)
            x, y, w = signs
            for u, v, h in product((-1, 1), repeat=3):
                correction = x*y*u - x*w*v + y*w*h - u*v*h
                level = (target+1+correction)*x*h
                values = [int(val == level) for val in self.core.S]+[0]
                values = self.push(self.reciprocal(self.affine(values, scales, A), 1), d)
                for z in range(q):
                    active = prod(m[z] if s == 1 else 1-m[z] for m, s in zip(new, (u, v, h)))
                    answer[z] += c*active*values[z]
        return answer

    def masks(self, tests):
        result = [1]*self.q
        for pos, _, target in tests:
            fn = self.triple if len(pos) == 2 else self.quartic
            result = [x*y for x, y in zip(result, fn(pos, target))]
        return result

    def prefix_counts(self, masks, ends):
        bucket = [0]*self.q
        for h, e in zip(ends, self.E):
            bucket[h] += e
        total = running = 0
        for z in reversed(range(self.q)):
            running += bucket[z]
            total += masks[z]*running
        return self.read(total)


def children(core, rows, tests):
    tests = tuple(tests)
    if not rows:
        return []
    if any(len(set(row)) != len(row) for row in rows):
        raise ValueError("a prefix must have distinct labels")
    slots = Slots(core, rows)
    counts = slots.read(sum(slots.masks(tests)))
    jobs = [(i, t) for i, n in enumerate(counts) for t in range(1, n+1)]
    if not jobs:
        return []
    slots = Slots(core, [rows[i] for i, _ in jobs])
    masks = slots.masks(tests)
    lo, hi = [0]*len(jobs), [core.q-1]*len(jobs)
    while lo != hi:
        mid = [(a+b)//2 for a, b in zip(lo, hi)]
        for j, n in enumerate(slots.prefix_counts(masks, mid)):
            if n < jobs[j][1]:
                lo[j] = mid[j]+1
            else:
                hi[j] = mid[j]
    return [(i, z) for (i, _), z in zip(jobs, lo)]


def compare(core, roots, goal, quartic):
    tests = list(core.targets(goal, quartic))
    direct = [(i, z) for i, row in enumerate(roots) for z in core.points
              if z not in row and all(count([row[j] for j in pos]+[z]) == target
                                      for pos, count, target in tests)]
    actual = children(core, roots, tests)
    check(actual == direct)
    return len(actual)


def replay():
    for q in (7, 11, 19, 23, 31):
        core = Core(q)
        # Exercise every affine permutation, including nonsquare scales and infinity.
        pairs = [(a, b) for a in range(1, q) for b in range(q)]
        slots = Slots(core, pairs)
        values = slots.affine(list(range(q+1)), *zip(*pairs))
        for j in core.points:
            check(slots.read(values[j]) == [(j-b)*pow(a, -1, q) % q for a, b in pairs])
        check(slots.read(values[-1]) == [q]*len(pairs))
        roots = [(a, b, c) for a, b in ((0, 1), (1, 0)) for c in range(2, q)]
        total = 0
        for z in range(3, q):
            goal = (0, 1, 2, z)
            for quartic in (False, True):
                total += compare(core, roots, goal, quartic)
        # Isolate the quartic test from the earlier filters, including wrong prefixes.
        slots = Slots(core, roots)
        for moment in {core.moment(row+(z,)) for row in roots for z in core.points if z not in row}:
            masks = slots.quartic((0, 1, 2), moment)
            for z in core.points:
                for row, bit in zip(roots, slots.read(masks[z])):
                    if z not in row:
                        check(bit == (core.moment(row+(z,)) == moment))
        if q == 7:
            it = core.targets((0, 1, 2), False)
            check(children(core, [(0, 1)], it) == [(0, z) for z in (2, 3, 4, 6)])
            try:
                children(core, [(0, 0)], core.targets((0, 1, 2), False))
            except ValueError as err:
                check(str(err) == "a prefix must have distinct labels")
            else:
                check(False)
            compare(core, list(permutations(range(4))), (0, 1, 2, 3, 4), True)
        check(compare(core, [(0, 1, 2)], (0, 1, 2, 3), True) >= 1)
        check(children(core, [], []) == [])
        check(children(core, roots, [((0, 1), None, -1)]) == [])
        if q == 23:
            live = [r for r in roots if core.plus(r) == 2]
            goal = (0, 1, 2, 4)
            check(len(live) == compare(core, live, goal, False) == 24)
            tests = list(core.targets(goal, False))
            check(children(core, [(0, 1, 2), (0, 1, 3)], tests) == [(0, 4), (0, 6)])
        print(q, "affine permutations", len(pairs), "listed extensions", total, flush=True)


if __name__ == "__main__":
    replay()
