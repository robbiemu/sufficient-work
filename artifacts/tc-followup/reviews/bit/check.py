"""Exact all-budget checks for section B. Run with python3.11 -B check.py."""

from fractions import Fraction
from itertools import combinations, pairwise, product


# Atom = (multiplicity, 8*Z, S). Each atom gets both values of R equally.
Q = 8
SIGNS = (-1, 0, 1)
CASES = {
    "scalar-cap": [(1, 6, "-"), (5, 6, "+")],
    "scalar-mixed": [(1, 6, "-"), (5, 6, "+"), (1, 8, "-"), (7, 8, "+")],
    "scalar-over": [(101, 6, "-"), (499, 6, "+")],
    "scalar-global": [(3, 6, "-"), (9, 6, "+"), (4, 8, "+")],
    "together": [(1, 8, "--"), (31, 8, "++")],
    "exclusive": [(1, 8, "-+"), (1, 8, "+-"), (30, 8, "++")],
    "tight": [(1, 6, "-+"), (5, 6, "++")],
    "randomized": [(1, 6, "--"), (7, 8, "++")],
    "over": [(101, 6, "-+"), (499, 6, "++")],
    "outside-valid": [(1, 6, "--"), (7, 6, "++")],
    "columnwise": [(4, 6, "-+"), (3, 8, "+-"), (17, 8, "++")],
    "zero": [(1, 6, "+++"), (1, 7, "+++"), (1, 8, "+++")],
    "triple-tight": [(1, 6, "---"), (1, 6, "--+"), (28, 6, "+++")],
    "several-slopes": [
        (1, 6, "---"), (1, 6, "--+"), (1, 7, "---"),
        (2, 7, "--+"), (1, 7, "+++"), (50, 8, "+++"),
    ],
    "conditional-tie": [(1, 6, "---"), (1, 6, "+++"), (1, 7, "+--"), (17, 8, "+++")],
}


def books(d):
    alphabets = SIGNS, tuple(product(SIGNS, repeat=d)), SIGNS
    for active in (-1, 0, 1, 2):  # no bit, U, V, W
        options = [combinations(a, 2 if i == active else 1) for i, a in enumerate(alphabets)]
        for book in product(*options):
            yield active, book


def policy_points(source, mode, active, book):
    """Direct squared losses for deterministic selectors, within this book."""
    decoded = [(Q*u*w, tuple(Q*u*s for s in v)) for u, v, w in product(*book)]
    cells = {}
    for n, x, signs in source:
        key = (x, signs) if mode == "joint" else (x, signs, 1)[active]
        if key not in cells:
            cells[key] = [[0, 0] for _ in decoded]
        for losses, (scalar, row) in zip(cells[key], decoded):
            losses[0] += n * (x - scalar)**2
            losses[1] += n * sum((x*s - v)**2 for s, v in zip(signs, row))

    points = {(0, 0)}
    for scores in cells.values():
        options = sorted(scores)
        # Replacing a dominated label in one cell cannot hurt either task.
        if len(options) == 2 and options[0][1] <= options[1][1]:
            options.pop()
        points = {(a + x, b + y) for a, b in points for x, y in options}
    return points


def prediction(atoms, mode, floor, initial, d):
    # Aggregate cost and gain by the observed signal, before taking ratios.
    groups = {}
    for n, z, s in atoms:
        key = (z, s) if mode == "joint" else z
        cost, gain = groups.get(key, (0, 0))
        mass = 8 * Q * n * z
        groups[key] = cost + mass, gain + mass * (2*s.count("-") - d)
    by_slope = {}
    for cost, gain in groups.values():
        if gain > 0:
            slope = Fraction(gain, cost)
            old_cost, old_gain = by_slope.get(slope, (0, 0))
            by_slope[slope] = old_cost + cost, old_gain + gain
    knots = [(floor, initial)]
    for _, (cost, gain) in sorted(by_slope.items(), reverse=True):
        x, y = knots[-1]
        knots.append((x + cost, y - gain))
    return knots


def below(x, y, knots):
    for (left, high), (right, low) in pairwise(knots):
        if x <= right:
            return (high - y) * (right - left) > (high - low) * (x - left)
    return y < knots[-1][1]


def check(name, atoms):
    d = len(atoms[0][2])
    assert all(n > 0 and 6 <= z <= 8 and len(s) == d and set(s) <= {"+", "-"}
               for n, z, s in atoms)
    source = [(n, r*z, tuple(1 if c == "+" else -1 for c in s))
              for n, z, s in atoms for r in (-1, 1)]
    # Units of 1/scale allow integer arithmetic throughout the comparison.
    scale = Q**2 * sum(n for n, _, _ in source)
    floor = 2 * sum(n*(Q-z)**2 for n, z, _ in atoms)
    h = 2 * Q * sum(n*(2*z-Q) for n, z, _ in atoms)
    total = 8 * Q * sum(n*z for n, z, _ in atoms)
    cols = [8 * Q * sum(n*z for n, z, s in atoms if s[i] == "-") for i in range(d)]
    c = sum(cols)
    base = d * floor
    if name in {"scalar-cap", "scalar-mixed"}:
        for z in {z for _, z, _ in atoms}:
            assert 6 * sum(n for n, t, s in atoms if t == z and s == "-") <= sum(
                n for n, t, _ in atoms if t == z)
    print(f"{name} d={d} d0={Fraction(floor, scale)} C={Fraction(c, scale)} H={Fraction(h, scale)}")
    for mode in ("joint", "separate"):
        knots = prediction(atoms, mode, floor, base + c, d)
        best_floor = None
        deterministic = None
        violation = False
        witnesses = set()
        count = 0
        for active, book in books(d):
            count += 1
            points = policy_points(source, mode, active, book)
            if book == ((-1, 1), ((1,)*d,), (1,)):
                assert set(knots) <= points
                witnesses.add("knots")
            if name == "tight" and book == ((1,), ((-1, -1), (0, 1)), (0,)):
                assert all(x == floor + h for x, _ in points)
                assert (min(y for _, y in points) == base + c) == (mode == "joint")
                witnesses.add("deficient")
            if name == "columnwise" and book == ((-1, 1), ((1, 0),), (1,)):
                assert (floor + cols[0], base + h) in points
                assert below(floor + cols[0], base + h, knots)
                witnesses.add("drop")
            if name == "scalar-global" and mode == "separate" and book == ((0, 1), ((1,),), (1,)):
                assert (floor + scale//2, base + scale//2) in points
                assert below(floor + scale//2, base + scale//2, knots)
                witnesses.add("missing")
            for x, y in points:
                assert x >= floor and y >= base
                if x == floor and (best_floor is None or y < best_floor):
                    best_floor = y
                if name == "randomized" and 32*(x-floor) <= 3*scale:
                    deterministic = y if deterministic is None else min(deterministic, y)
                if below(x, y, knots):
                    violation = True
        assert count == {1: 108, 2: 567, 3: 3888}[d]
        assert "knots" in witnesses
        assert best_floor == base + sum(min(ci, total-ci, h) for ci in cols)
        scalar_failure = name == "scalar-global" and mode == "separate"
        assert violation == (name in {"scalar-over", "over", "columnwise"} or scalar_failure)
        if name in {"scalar-over", "over"}:
            assert best_floor == base + h < base + c
            result = "floor counterexample"
        elif name == "columnwise":
            assert max(cols) < h < c and best_floor == base + c and "drop" in witnesses
            result = f"counterexample at b={Fraction(cols[0], scale)}, excess={Fraction(h, scale)}"
        elif scalar_failure:
            assert c < h and best_floor == base + c and "missing" in witnesses
            result = "counterexample to aggregate-only cap at b=1/2, excess=1/2"
        else:
            assert name != "tight" or "deficient" in witnesses
            assert (c > h) == (name == "outside-valid")
            pairs = [(Fraction(x-floor, scale), Fraction(y-base, scale)) for x, y in knots]
            if d == 1:
                assert pairs == ([(0, Fraction(c, scale)), (Fraction(c, scale), 0)]
                                 if mode == "joint" else [(0, Fraction(c, scale))])
            if name in {"together", "exclusive"}:
                assert pairs == ([(0, Fraction(1, 4)), (Fraction(1, 8), 0)]
                                 if name == "together" and mode == "joint"
                                 else [(0, Fraction(1, 4))])
            result = "matches " + " ".join(f"({x},{y})" for x, y in pairs)
            if name == "randomized":
                assert pairs == [(0, Fraction(3, 4)), (Fraction(3, 8), 0)]
                assert deterministic == base + c
                result += " at b=3/32 randomized=9/16 deterministic=3/4"
        print(f"  {mode} books={count} floor excess={Fraction(best_floor-base, scale)} {result}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    print("Pairs are (b, first excess). Extend the last knot horizontally.")
    for case, law in CASES.items():
        check(case, law)
    print("PASS")
