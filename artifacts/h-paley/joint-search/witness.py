"""Small direct regressions for the marked-configuration exclusions."""
from collections import Counter
from itertools import combinations
from math import isqrt, prod

from frames import orbit, phi2
from separated import check, invariants, j
from whole import parametrization, phi3_zero, root_signs, sign_classes, slots


def direct(q, a, Z, expected, size, signs=(-1, -1, 1)):
    check(q % 8 == 7 and all(q % d for d in range(2, isqrt(q)+1)), "prime")
    squares = {x*x % q for x in range(1, q)}

    def chi(x):
        return 0 if x % q == 0 else 1 if x % q in squares else -1

    def words(z):
        return Counter(tuple((x-r) % q in squares for r in (0, 1, a, z))
                       for x in range(q))

    def trace(rows):
        return -int(len(rows) == 4) - sum(prod(chi(x-r) for r in rows) for x in range(q))

    histogram = words(Z[0])
    for z in Z:
        check(words(z) == histogram, "full histogram")
        check(root_signs(q, a, z) == signs, "root signs")
        if q == 16447:
            moving = ((0, 1, z), (0, a, z), (1, a, z), (0, 1, a, z))
            check(tuple(map(trace, moving)) == (32, 36, -212, 32), "traces")
    h = tuple(histogram[k] for k in sorted(histogram))
    check(h == expected, "histogram cells in lexicographic order")
    js = slots(q, a, Z)
    V = set(js.values())
    moving = set().union(*(invariants(q, a, z) for z in Z))
    check(len(js) == 70 and len(V) == size and len(moving) == 16, "slot count")
    check(len(set(orbit(q, a, Z))) == 24, "nonfree action")
    print(q, "histogram", h, "distinct", len(V))
    return V, moving


def main():
    sign_classes()
    q, a = 16447, 4707
    values, moving = direct(q, a, (787, 1069, 8821, 9027),
        (1017, 1040, 1043, 1012, 1043, 1012, 1009, 1048,
         1012, 1043, 1040, 1017, 1040, 1017, 1020, 1034), 68)
    check(len(moving | {j(q, a)}) == 17, "fixed slot")
    check(all(phi2(x, y) % q for x, y in combinations(moving | {j(q, a)}, 2)), "level two")
    check({tuple(sorted((x, y))) for x, y in combinations(values, 2)
           if not phi2(x, y) % q} == {(2955, 5013)}, "whole level two")
    checks = {1082: (14419, 12001), 3318: (31, 5872)}
    for t, pair in checks.items():
        check(parametrization(q, t) == pair and phi3_zero(q, *pair), "parameter")
    check({tuple(sorted((x, y))) for x, y in combinations(moving, 2)
           if phi3_zero(q, x, y)} == {tuple(sorted(v)) for v in checks.values()}, "level three")
    check(phi3_zero(q, 1237, 16293) and {1237, 16293} <= values, "additional level three")
    for x, y in ((0, 1069), (1069, 0), (4707, 787), (787, 4707), (1, 1)):
        check((x-1069)*pow((2-1069)*x-1, -1, q) % q == y, "involution")
    q = 34231
    values, _ = direct(q, 7050, (142, 1772, 3335, 17189),
        (2145, 2126, 2139, 2148, 2139, 2148, 2135, 2136, 2139, 2148, 2135, 2136, 2135, 2136, 2149, 2137), 70)
    check({tuple(sorted((x, y))) for x, y in combinations(values, 2)
           if not phi2(x, y) % q} == {(9529, 21708), (2551, 25927)}, "counterexample")

    # Targeted controls outside the matched sweep, one obstruction of each kind.
    q = 62039
    values, _ = direct(q, 10191, (15379, 31557, 48709, 52126),
        (3861, 3846, 3936, 3867, 3909, 3894, 3804, 3903,
         3879, 3924, 3834, 3873, 3861, 3846, 3936, 3866), 70, (1, -1, -1))
    check({tuple(sorted((x, y))) for x, y in combinations(values, 2)
           if not phi2(x, y) % q} == {(28379, 56967)}, "single level-two relation")
    check(not any(phi3_zero(q, x, y) for x, y in combinations(values, 2)), "level three")

    q, a, Z = 76679, 9802, (18757, 51875, 53209, 75599)
    values, moving = direct(q, a, Z,
        (4791, 4818, 4764, 4797, 4813, 4748, 4802, 4807,
         4775, 4786, 4840, 4769, 4791, 4818, 4764, 4796), 69, (-1, -1, -1))
    check(len(moving | {j(q, a)}) == 17, "fixed slot")
    check({U for U, value in slots(q, a, Z).items() if value == 11526} ==
          {(None, 1, 51875, 75599), (a, 18757, 51875, 75599)}, "single duplicate")
    check(all(phi2(x, y) % q and not phi3_zero(q, x, y)
              for x, y in combinations(values, 2)), "distinct values through level three")


if __name__ == "__main__":
    main()
