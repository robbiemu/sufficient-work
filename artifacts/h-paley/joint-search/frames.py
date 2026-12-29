"""Check free changes of projective frame and the second modular exclusion."""
from collections import Counter
from itertools import combinations, permutations
import sys

from separated import Field, check, invariants


def phi2(x, y):
    # E. Goren, Unlikely Intersections, introduction, classical Phi_2.
    u, v = x+y, x*y
    return (u**3 + 1485*u*v - 162000*(u*u-2*v) - v*v
            + 8748000000*u + 40773375*v - 157464000000000)


def orbit(q, a, labels):
    for pole, zero, unit, fourth in permutations((None, 0, 1, a)):
        def to_infinity(x):
            if pole is None:
                return x
            return 0 if x is None else pow(x-pole, -1, q)
        base = to_infinity(zero)
        scale = pow(to_infinity(unit)-base, -1, q)

        def f(x):
            return (to_infinity(x)-base)*scale % q
        yield f(fourth), tuple(sorted(map(f, labels)))


def check_core(q, fibers, sweep):
    field = None
    for h in ((4,) if sweep else (3, 4)):
        residual = {}
        for c, labels in fibers:
            strata = {}
            for z in labels:
                s = tuple(pow(z-x, q//2, q) == 1 for x in (0, 1, c))
                strata.setdefault(s, []).append(z)
            for group in strata.values():
                for Z in combinations(group, h):
                    values = frozenset().union(*(invariants(q, c, z) for z in Z))
                    if len(values) == 4*h:
                        check((c, Z) not in residual, "duplicate")
                        residual[c, Z] = values
        if sweep and not residual:
            continue
        second = Counter()
        orbits = 0
        while residual:
            a, U = min(residual)
            values = residual[a, U]
            members = set(orbit(q, a, U))
            check(len(members) == 24, "stabilizer")
            orbits += 1
            bad = any(phi2(x, y) % q == 0 for x, y in combinations(values, 2))
            for c, Z in members:
                check(residual.pop((c, Z), None) == values, "frame not recovered")
                if field is None:
                    field = Field(q)
                key = field.key(c, Z[0])
                check(all(field.key(c, z) == key for z in Z), "histogram changed within frame")
                if not bad:
                    second[key] += 1
        print("frames", q, h, orbits, sum(second.values()), max(second.values(), default=0))


def main(stream, sweep):
    fibers = []
    for line in stream:
        key, p, *rest = line.split()
        if key == "fiber":
            fibers.append((int(rest[0]), tuple(sorted(map(int, rest[1:])))))
        else:
            check(key == "summary", "bad input")
            check_core(int(p), fibers, sweep)
            fibers = []
    check(not fibers, "truncated")


if __name__ == "__main__":
    main(sys.stdin, "--sweep" in sys.argv)
