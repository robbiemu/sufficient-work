"""All four-point invariants, retaining occurrence counts at each input history."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb
import sys

from frames import orbit, phi2
from separated import Field, check, invariants, j


def four(q, points):
    """Cross-ratio for a four-subset, with infinity (None) always first if present."""
    a, b, c, d = points
    t = (d-b)*pow(c-b, -1, q)
    if a is not None:
        t = t*(c-a)*pow(d-a, -1, q) % q
    return j(q, t)


def slots(q, a, Z):
    return {U: four(q, U) for U in combinations((None, 0, 1, a, *Z), 4)}


def parametrization(q, t):
    return ((t+27)*pow(t+243, 3, q)*pow(t, -3, q) % q,
            (t+27)*pow(t+3, 3, q)*pow(t, -1, q) % q)


def phi3_zero(q, x, y):
    """Use a polynomial gcd so non-rational common parameters are included."""
    def numerator(a, b):
        # (t+a)(t+b)^3 in descending order.
        return [1, a+3*b, 3*b*(a+b), b*b*(3*a+b), a*b**3]

    left = numerator(27, 243)
    right = numerator(27, 3)
    left[1] -= x
    right[3] -= y
    while len(right) > 1:
        inverse = pow(right[0], -1, q)
        while len(left) >= len(right):
            scalar = left[0]*inverse % q
            for i, coeff in enumerate(right):
                left[i] = (left[i] - scalar*coeff) % q
            while left and not left[0]:
                left.pop(0)
        if not left:
            return True
        left, right = right, left
    return False


def sign_classes():
    classes = []
    for root in ("+++++", "+++-+", "-++++"):
        todo = [tuple(1 if x == "+" else -1 for x in root)]
        found = set()
        while todo:
            t = todo.pop()
            if t in found:
                continue
            found.add(t)
            a, b, d, e, f = t
            todo.extend(((a, -a*b, d, -e*d, -f*d*a), (-b, -a, -e, -d, -f),
                         (a, -a*b, a*d, a*f, a*e)))
        classes.append(found)
    check(list(map(len, classes)) == [12, 12, 8] and
          set.union(*classes) == set(product((-1, 1), repeat=5)), "sign classes")
    return classes


def root_signs(q, a, z):
    return tuple(1 if pow(z-b, q//2, q) == 1 else -1 for b in (0, 1, a))


def candidates(q, fibers, h):
    for a, labels in fibers:
        strata = defaultdict(list)
        for z in labels:
            strata[root_signs(q, a, z)].append(z)
        for group in strata.values():
            for Z in combinations(group, h):
                if len(set().union(*(invariants(q, a, z) for z in Z))) == 4*h:
                    yield a, Z


def inspect(q, fibers, h, sweep):
    records = list(candidates(q, fibers, h))
    if not records and sweep:
        return
    todo = set(records)
    check(len(todo) == len(records), "duplicate record")
    field = Field(q) if todo else None
    counts = [Counter() for _ in range(3)]
    sizes = Counter()
    while todo:
        a, Z = min(todo)
        members = set(orbit(q, a, Z))
        check(len(members) == 24 and members <= todo, "incomplete orbit")
        todo -= members
        expected = comb(h+4, 4)
        values = Counter(slots(q, a, Z).values())
        sizes[len(values)] += 1
        check(sum(values.values()) == expected, "missing slots")
        hits2 = [(x, y) for x, y in combinations(values, 2) if phi2(x, y) % q == 0]
        hits3 = [(x, y) for x, y in combinations(values, 2) if phi3_zero(q, x, y)]
        level = 0 if len(values) < expected else 1 if hits2 else 2 if hits3 else 3
        if h == 4:
            print("orbit", q, a, *Z, "j", len(values), "phi2", len(hits2),
                  "phi3", len(hits3), "through", level)
        for c, labels in members:
            check(Counter(slots(q, c, labels).values()) == values, "wrong projective image")
            key = field.key(c, labels[0])
            check(all(field.key(c, z) == key for z in labels), "false positive")
            for i in range(level):
                counts[i][key] += 1
    print("whole", q, h, sorted(sizes.items()),
          *(f"{sum(hist.values())}/{max(hist.values(), default=0)}" for hist in counts))


def main(stream, sweep):
    sign_classes()
    entries = []
    for line in stream:
        tag, p, *rest = line.split()
        q = int(p)
        if tag == "fiber":
            entries.append((int(rest[0]), tuple(sorted(map(int, rest[1:])))))
        else:
            check(tag == "summary", "bad input")
            if not sweep:
                inspect(q, entries, 3, sweep)
            inspect(q, entries, 4, sweep)
            entries.clear()
    check(not entries, "truncated")


if __name__ == "__main__":
    main(sys.stdin, "--sweep" in sys.argv)
