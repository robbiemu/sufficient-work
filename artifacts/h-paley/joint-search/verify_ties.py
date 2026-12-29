"""Recheck recorded four-anchor ties from the rows and from restricted moments."""
from collections import Counter
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from separated import Field, check


def verify(q, entries):
    field = Field(q)
    nonsquares = field.mask ^ field.bits  # Includes zero.
    length = nonsquares.bit_count()

    def sign(z):
        v = pow(z, q//2, q)
        check(v != 0, "unexpected zero")
        return 1 if v == 1 else -1

    def reciprocal(center, x):
        return center*center*pow(x, -1, q) % q

    def normalized(S, r):
        d = pow(r, -1, q)
        return tuple(sorted(t*d % q for t in S))

    def H(U):
        parity = 0
        for u in U:
            parity ^= field.row(u)
        return 2*(parity & nonsquares).bit_count()-length  # Odd |U| only.

    hist, full = Counter(), Counter()
    classes, centered = set(), set()
    seen = set()
    even = same = negative = five = 0
    for A, delta in entries:
        check(tuple(sorted(set(A))) == A and len(A) == 4 and 1 < min(A)
              and max(A) < q and A not in seen, "invalid four-set")
        seen.add(A)
        rows = {a: field.row(a) for a in (*A, 0, 1)}

        def T(U):
            bits = field.mask
            for x in U:
                bits &= rows[x]
            return bits.bit_count()

        for size in range(1, 5):
            for U in combinations(A, size):
                diff = T((*U, 0))-T((*U, 1))
                check(diff == (delta if size == 4 else 0), "wrong tie")
        for order in permutations(A):
            P = (*order, 0)
            h = tuple(T(U) for d in (3, 4) for U in combinations(P, d))
            hist[h] += 1
            if delta == 0:
                full[h + (T(P),)] += 1

        S = (1,) + tuple((a-1)*pow(a, -1, q) % q for a in A)
        key = min(normalized(S, x) for x in S if sign(x) == 1)
        classes.add(key)
        even += prod(map(sign, S)) == 1
        same += all(sign(x) == 1 for x in S)
        for h in (1, 3, 5):
            for U in combinations(S, h):
                HU = H(U)
                check((HU == 0) == (h < 5 or delta == 0), "frame change")
                v = prod(map(sign, U))
                correction = sum(prod(sign(a-b) for b in U if b != a)
                                 for a in U if sign(a) < 0)
                for center in S:
                    image = [reciprocal(center, x) for x in U]
                    check(H(image) == v*HU+1-v+2*v*correction, "diagonal correction")
        for center in S:
            if all(reciprocal(center, x) in S for x in S):
                centered.add(key)
                if sign(center) < 0:
                    negative += 1
                    check(delta == 0, "missing fifth moment")

    # Every four-position projection of a tied five-set must occur.
    common = max((len(set(a) & set(b)) for a, b in combinations(seen, 2)), default=0)
    for a, b in combinations(seen, 2):
        union = sorted(set(a) | set(b))
        if len(union) == 5 and all(u in seen for u in combinations(union, 4)):
            five += 1
    check(five % 10 == 0, "wrong counting factor")
    print(q, "B4", max(hist.values(), default=0), max(full.values(), default=0),
          "overlap", common, "W5", five//10, "even", even, "same", same,
          "classes", len(classes), "centered", len(centered), "negative", negative)


def main():
    for name in ("collisions.txt", "controls.txt"):
        entries = []
        for line in Path(__file__).with_name(name).read_text().splitlines():
            words = line.split()
            q = int(words[1])
            if words[0] == "four":
                entries.append((tuple(map(int, words[2:6])), int(words[6])))
            else:
                check(words[0] == "q" and len(entries) == int(words[words.index("W4")+1])
                      and sum(d == 0 for _, d in entries) == int(words[words.index("F4")+1]),
                      "census totals")
                verify(q, entries)
                entries = []
        check(not entries, "unfinished file")


if __name__ == "__main__":
    main()
