"""Iterated support for two candidates using every four-point slot at level one."""
from collections import defaultdict
from itertools import combinations

from separated import Field, check
from whole import root_signs, slots


def two_sets(q):
    field = Field(q)
    stars = set()
    for c in range(2, q):
        strata = defaultdict(list)
        for z in range(2, q):
            if z != c:
                strata[field.key(c, z), root_signs(q, c, z)].append(z)
        for group in strata.values():
            for z, w in combinations(group, 2):
                if len(set(slots(q, c, (z, w)).values())) == 15:
                    stars.add((c, z, w))
    return stars


def rounds(stars):
    while True:
        yield stars
        incidence = {(c, z) for c, *Z in stars for z in Z}
        new = {(c, z, w) for c, z, w in stars
               if (z, c) in incidence and (w, c) in incidence}
        if new == stars:
            return
        stars = new


def main():
    history = list(rounds(two_sets(863)))
    print("whole two-sets at 863", list(map(len, history)))
    check({(464, 46, 753), (46, 464, 678), (753, 464, 611)} <= history[0],
          "initial witnesses")
    check(len(history) == 3 and len(history[1]) == 18 and
          (464, 46, 753) in history[1] and not history[2], "second support test")


if __name__ == "__main__":
    main()
