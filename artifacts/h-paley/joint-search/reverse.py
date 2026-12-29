"""Check the reversed ordered pairs in level-one signed stars, with a boundary example."""
from collections import Counter
from itertools import combinations
import sys

from separated import Field, check, invariants


def signs(q, c, z):
    return tuple(pow(z-a, q//2, q) for a in (0, 1, c))


def pairs(q, fibers, h):
    count, support = 0, set()
    for c, labels in fibers:
        groups = {}
        for z in labels:
            groups.setdefault(signs(q, c, z), []).append(z)
        for group in groups.values():
            for subset in combinations(group, h):
                if len(set().union(*(invariants(q, c, z) for z in subset))) == 4*h:
                    count += 1
                    support.update((c, z) for z in subset)
    reverse = sum((z, c) in support for c, z in support)
    return count, len(support), reverse


def boundary():
    # A signed separated two-set can have both leaves supported in reverse.
    q, field = 347, Field(347)
    for c, z, w in ((8, 79, 189), (79, 8, 313), (189, 8, 344)):
        check(field.key(c, z) == field.key(c, w), "changed histogram")
        check(signs(q, c, z) == signs(q, c, w), "changed root signs")
        check(len(invariants(q, c, z) | invariants(q, c, w)) == 8, "coincident slot")
        print("boundary", q, c, z, w)
    # From (0,1,46,464), any coordinate may be changed individually.
    q, original = 863, (0, 1, 46, 464)
    field = Field(q)
    check(field.key(46, 464) == (110, 110, 103, 104, -41), "base history")
    for i, replacement in enumerate((639, 327, 753, 678)):
        a, b, r = [x for j, x in enumerate(original) if i != j]
        if pow(b-a, q//2, q) != 1:
            a, b = b, a
        c, z, w = ((x-a)*pow(b-a, -1, q) % q for x in (r, original[i], replacement))
        check(field.key(c, z) == field.key(c, w), "changed histogram")
        check(signs(q, c, z) == signs(q, c, w), "changed root signs")
        check(len(invariants(q, c, z) | invariants(q, c, w)) == 8, "coincident slot")
        print("boundary", q, i, c, z, w)


def replay(stream, h):
    fields, fibers, total = set(), [], Counter()
    for line in stream:
        tag, p, *rest = line.split()
        q = int(p)
        if tag == "fiber":
            fibers.append((int(rest[0]), tuple(map(int, rest[1:]))))
        else:
            check(tag == "summary" and q not in fields, "bad summary")
            check(h in (3, 4) and sum(1 for _, L in fibers for _ in combinations(L, h))
                  == int(rest[h-1]), "incomplete fibers")
            fields.add(q)
            count, support, reverse = pairs(q, fibers, h)
            total.update(stars=count, pairs=support, reverse=reverse)
            if count:
                print("core", q, h, count, support, reverse)
            fibers = []
    check(fields and not fibers, "truncated input")
    print("total", h, len(fields), min(fields), max(fields), total)
    boundary()


if __name__ == "__main__":
    replay(sys.stdin, int(sys.argv[1]))
