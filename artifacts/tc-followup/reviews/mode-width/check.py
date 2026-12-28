"""Independent exact controls. Run from the repository root with Python 3.11."""

from fractions import Fraction as F
from itertools import combinations, product
from json import loads
from math import ceil, floor, isqrt, prod
from pathlib import Path


def solve_rows(rows, width):
    """Row-reduce an augmented or plain matrix using rational arithmetic."""
    rows = [list(map(F, row)) for row in rows]
    pivot = 0
    for col in range(width):
        i = next((i for i in range(pivot, len(rows)) if rows[i][col]), None)
        if i is None:
            continue
        rows[pivot], rows[i] = rows[i], rows[pivot]
        scale = rows[pivot][col]
        rows[pivot] = [v / scale for v in rows[pivot]]
        for j, row in enumerate(rows):
            if j != pivot and row[col]:
                rows[j] = [v - row[col] * p for v, p in zip(row, rows[pivot])]
        pivot += 1
    return pivot, rows


def count_law(slots, p):
    mu = slots * p
    nodes = (floor(mu / 2), floor(mu) - 1, ceil(mu) + 1, ceil(3 * mu / 2))
    equations = []
    for d in range(4):
        factorial = lambda x: prod(x - j for j in range(d))
        equations.append([factorial(n) for n in nodes] + [factorial(slots) * p**d])
    rank, reduced = solve_rows(equations, 4)
    assert rank == 4
    probabilities = [row[-1] for row in reduced]
    assert all(w > 0 and mu / 3 <= n <= 2 * mu for n, w in zip(nodes, probabilities))
    assert sum(w * abs(n - mu) for n, w in zip(nodes, probabilities)) < 5
    return list(zip(nodes, probabilities))


def ordinary_second(mass, weighted_mean):
    """Mass times the adjacent-rounding second moment at weighted_mean / mass."""
    assert mass > 0
    lower = weighted_mean // mass
    return (2 * lower + 1) * weighted_mean - lower * (lower + 1) * mass


def crossing_test(side, multiple):
    # A=(1,1,1). Private rows in task one are (1,1),(0,-1),(0,0).
    # Task two uses only the third group, with its private coefficient 1/2.
    # The third group cannot produce a triple and has no first-task hits.
    cutoff = 256
    slots = side**2
    t = multiple * cutoff / (2 * side)
    c, s = (1 - t*t) / (1 + t*t), 2 * t / (1 + t*t)
    assert c*c + s*s == 1 and 0 < c < 1 < c+s
    small = s * side < cutoff
    assert small == (multiple < 1)
    fields = (F(1), c+s, c-s, F(1), c) if small else (F(1), c+s, c-s, F(1), c, s)
    laws = [count_law(slots, value / side) for value in fields]
    groups = [laws[:3], laws[3:], [laws[0], count_law(slots, F(1, 2*side))]]
    maxima = [[max(n for n, _ in law) for law in group] for group in groups]
    max_exception = sum(F(prod(g), slots**2) for g in maxima if len(g) == 3)
    assert max_exception < F(1, 2)
    for group, top in zip(groups, maxima):
        assert sum(top) < slots
        for i, law in enumerate(group):
            need = sum(ceil(F(top[i]*other, slots)/(1-max_exception))
                       for j, other in enumerate(top) if j != i)
            assert need <= min(n for n, _ in law)
    mean = second = total = F(0)
    for sample in product(*laws):
        counts, weights = zip(*sample)
        a, b, d, e, f = counts[:5]
        w = prod(weights)
        total += w
        first_pair = F(a*b, slots)
        first_triple = F(a*b*d, slots**2)
        if small:
            # Conditional on all large positions, the extra unsigned count is
            # binomial with e trials and the same conditional law for every filling.
            prob = s / side
            extra = e * prob
            first_square = first_triple + ordinary_second(
                1 - first_triple, first_pair - first_triple
            )
            cell_mean = first_pair - extra
            cell_square = first_square - 2*first_pair*extra + extra**2 + extra*(1-prob)
        else:
            # The two exceptional triples put respectively +1 and -1 in this cell.
            other_pair = F(e*counts[5], slots)
            other_triple = F(e*f*counts[5], slots**2)
            exceptional = first_triple + other_triple
            cell_mean = first_pair - other_pair
            ordinary_mean = cell_mean - first_triple + other_triple
            cell_square = exceptional + ordinary_second(1 - exceptional, ordinary_mean)
        mean += w * cell_mean
        second += w * cell_square
    assert total == 1 and mean == c
    excess = second - c
    assert 0 < side * excess < 512
    return len(laws), prod(map(len, laws)), ceil(side * excess)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def floor_test():
    # The source has a weight-only and a private-only direction. A shear
    # hides the identity columns. Inverting the shear restores a valid design.
    x = identity(4)
    x[3][3] = 0
    y = [[F(3, 5), 0, F(2, 3), 0], [F(4, 5), 0, 0, 0],
         [0, 0, 0, 0], [0, F(1, 3), 0, 0]]
    g, gi = identity(4), identity(4)
    g[1][3], gi[1][3] = 3, -3
    a, b = mm(x, g), mm(gi, y)
    target = mm(a, b)
    assert mm(a, gi) == x and mm(g, b) == y and mm(x, y) == target
    assert [solve_rows(mat, 4)[0] for mat in (a, b, target)] == [3, 3, 2]
    loss = [F(0), F(0)]
    for bits in product((0, 1), repeat=4):
        ps = [F(3, 5), F(2, 3), F(4, 5), F(1, 3)]
        prob = prod(p if bit else 1-p for p, bit in zip(ps, bits))
        draw = [[bits[0], 0, bits[1], 0], [bits[2], 0, 0, 0],
                [0, 0, 0, 0], [0, bits[3], 0, 0]]
        decoded = mm(x, draw)
        for i in range(4):
            for j in range(4):
                loss[j // 2] += prob * (decoded[i][j] - target[i][j])**2
    assert loss == [F(2, 5), F(2, 9)]
    print("Ranks 3, 3, 2 with both completions at width 4 give losses 2/5 and 2/9")


def mode_marginals():
    # Align the coordinate axes alternately with e1 and (3/5,4/5).
    # Each private column's second entry can have a hit in just one mode.
    atoms = [(F(1, 2), F(4, 5), F(0)), (F(1, 2), F(0), F(4, 5))]
    joint = sum(weight * p * q for weight, p, q in atoms)
    first = sum(weight * p for weight, p, _ in atoms)
    second = sum(weight * q for weight, _, q in atoms)
    assert joint == 0 and first * second == F(4, 25)
    print("Two aligned modes give unconditional joint hit mass 0 and marginal product 4/25")


def contact_test():
    angles = [(F(3, 5), F(4, 5))] * 2 + [(F(5, 13), F(12, 13)), (F(7, 25), F(24, 25))]
    a = [F(3, 4), F(3, 4), F(1), F(1, 4)]
    b = [F(1, 2), F(1, 2), F(1, 4), F(1)]
    # Each pair of consecutive output coordinates is one reducing plane.
    c1, c2 = [], []
    for i, (co, si) in enumerate(angles):
        for xa, xb in ((a[i], b[i]*co), (0, b[i]*si)):
            c1.append([xa * int(j == i) for j in range(4)])
            c2.append([xb * int(j == i) for j in range(4)])
    directions = []
    for i in range(4):
        co, si = angles[i] if i in (1, 3) else (1, 0)
        masses = ([F(3, 5), F(4, 5), 0, 0], [-F(4, 5), F(3, 5), 0, 0],
                  [0, 0, 1, 0], [0, 0, 0, 1])[i]
        for h, v in ((co, si), (-si, co)):
            directions.append([component for q in masses for component in (q*h, q*v)])
    assert mm(directions, list(zip(*directions))) == identity(8)
    right = [[F(3, 5), -F(4, 5), 0, 0], [F(4, 5), F(3, 5), 0, 0],
             [0, 0, 1, 0], [0, 0, 0, 1]]
    costs = [sum(abs(z) for row in mm(mm(directions, target), right) for z in row) - sum(scales)
             for target, scales in ((c2, b), (c1, a))]
    assert costs == [F(18, 65), F(9, 25)]
    switches = []
    widths = [co+si-1 for co, si in angles]
    for mask in product((0, 1), repeat=4):
        switches.append((sum(x*y*z for x, y, z in zip(mask, b, widths)),
                         sum((1-x)*y*z for x, y, z in zip(mask, a, widths))))
    prices = [y + F(3, 2)*x for x, y in switches]
    contacts = {xy for xy, price in zip(switches, prices) if price == min(prices)}
    mid = (F(23, 130), F(51, 100))
    assert len(contacts) == 3 and tuple(costs) in contacts and mid not in contacts
    assert mid[1] + F(3, 2)*mid[0] == min(prices)

    def price(budget):
        values = [y for x, y in switches if x <= budget]
        for (x, y), (u, v) in combinations(sorted(set(switches)), 2):
            if x < budget < u:
                values.append((y * (u-budget) + v * (budget-x)) / (u-x))
        return min(values)

    budgets = sorted({F(0), F(1), mid[0]} | {x for x, _ in switches})
    halfsteps = [(x+u)/2 for x, u in zip(budgets, budgets[1:])]
    e = F(1, 1300)
    budgets = sorted(set(budgets + halfsteps + [e/2, e, 2*e]))
    results = {v: price(v) for v in budgets}
    for earlier, later in combinations(budgets, 2):
        slope = (results[later] - results[earlier]) / (later - earlier)
        assert -4 <= slope <= 0
    for budget, optimum in results.items():
        reserve = 0 if budget < e else budget - e
        realized_second = F(0) if budget < e else reserve + e
        assert realized_second <= budget and price(reserve) + e <= optimum + 5*e
    assert price(mid[0]) == mid[1]
    print("Four-plane mixed basis and three contacts, all secants and reserved budgets checked")
    left = min(switches)
    right = min((p for p in switches if p[1] == 0))
    assert left == (0, F(629, 650)) and right == (F(233, 325), 0)
    first_switch = F(1, 13)
    fixed_chord = left[1] * (1 - first_switch / right[0])
    assert fixed_chord == F(5032, 5825) and fixed_chord - price(first_switch) == F(95, 466)
    print("At second excess 1/13 the chord between extreme modes exceeds the optimum by 95/466")


def private_space_test():
    edges = list(combinations(range(1, 6), 2))
    circulation = {(1, 2): 2, (2, 3): 1, (2, 4): 1, (1, 3): -1, (1, 4): -1}
    coefs = [circulation.get(edge, 0) for edge in edges]
    scales = [F(j+2) for j in range(10)]
    q = F(1, 128)
    scales[edges.index((2, 3))] = 1-q
    scales[edges.index((2, 4))] = 1-3*q
    norm2 = [-v*w for v, w in zip(coefs, scales)]
    normal = coefs + norm2
    incidence = [[int(i == u) - int(i == v) for u, v in edges] for i in range(1, 6)]
    target = [[F(1, 2)*x for x in row] + [F(1, 2)*x/d for x, d in zip(row, scales)]
              for row in identity(10)] + [[q*x for x in row] + [0]*10 for row in incidence]
    assert all(dot(row, normal) == 0 for row in target)
    rank = solve_rows(target, 20)[0]
    assert rank == 14 and all(dot(row, coefs) == 0 for row in incidence)
    # Complete using rows supported only on the second task.
    private = target[:]
    for j in range(1, 10):
        v = [F(0)] * 10
        v[0], v[j] = -norm2[j], norm2[0]
        v = [x/max(map(abs, v)) for x in v]
        candidate = [0]*10 + v
        assert dot(candidate, normal) == 0
        if solve_rows(private + [candidate], 20)[0] > rank:
            private.append(candidate)
            rank += 1
    assert rank == 19 and len(private) == 20
    assert mm(identity(20)[:15], private) == target
    specials = list(product((-1, 0, 1), repeat=2))
    assert [(x, y) for x, y in specials if (x+3*y) % 128 == 0] == [(0, 0)]
    digits = [[y for x, y in specials if (x+3*y+v) % 128 == 0] for v in coefs]
    assert all(len(row) == 1 for row in digits)
    forced = [dot(row, [digit[0] for digit in digits]) for row in incidence]
    assert forced == [-1, 1, 0, 0, 0]
    print("Same private hyperplane permits rank-15 copying at 20 slots and excludes the rank-14 correction")


def cycle_test():
    # On the negative six-cycle, minimize separately over each shared row sign.
    # The two positive edges sharing x0 belong to the constrained second task.
    floors = []
    for y0, y1, _y2 in product((-1, 1), repeat=3):
        choices = ((y0, y1), (y1,), (-y0,))
        floors.append(sum(min(sum(int(x != v) for v in targets) for x in (-1, 1))
                          for targets in choices))
    assert min(floors) == 0 and F(sum(floors), len(floors)) == F(1, 2)
    print("Negative six-cycle, ceiling floors 0 under fair scalars and 1/2 under independent inputs")


def gap_and_receipts():
    b = F(1, 128)
    coeffs = [56 + 53*16*b, 2 + F(52*8, 7), 52]
    assert coeffs == [F(501, 8), F(430, 7), 52] and max(coeffs) < 64
    scale = 10**10
    jumps = [j*(9-j) for j in range(1, 5)]
    lower_roots = [isqrt(j*(j+1)*scale**2) for j in range(1, 5)]
    enclosure = [b*(sum(F(n*scale, r+offset) for n, r in zip(jumps, lower_roots))-20)
                 for offset in (1, 0)]
    assert F("0.008129") < enclosure[0] <= enclosure[1] < F("0.008130")
    assert b/64 == F(1, 8192)
    print("At width 14 the gap coefficients stay below 64 and the upper construction costs under 0.008130 extra")

    followup, overnight = Path("artifacts/tc-followup"), Path("artifacts/tc-overnight")
    receipts = followup / "frontier/receipts"
    census = loads((overnight / "reviews/census/check.json").read_text())
    old = {i: spent for i, spent, _ in census["row"]["work_stops"]}
    points = pairs = 0
    row_paths = sorted(receipts.glob("row-*.json"))
    assert {int(p.stem.split("-")[1]) for p in row_paths} == set(old)
    for p in row_paths:
        row = loads(p.read_text())["result"]
        previous = old[int(p.stem.split("-")[1])]
        assert previous == row["history"]["census"] <= 50_000_000
        assert row["pairs_with_tile"]-row["tile_pairs"] > 50_000_000-previous
        points += row["points"]
        pairs += row["pairs_with_tile"]
    assert (len(row_paths), points, pairs) == (7, 784_791, 208_710_996)
    fusion = loads((overnight / "reports/fusion.json").read_text())["meta"]
    for menu, n, cost in (("separate", 29_974, 195_271_680), ("fused", 29_650, 191_133_696)):
        assert loads((receipts / (menu + ".json")).read_text())["result"]["points"] == n
        assert fusion["weight_bytes"] + fusion[menu + "_xbytes"] == cost
    extrema = loads((receipts / "penalty.json").read_text())["result"]
    for end, rounded in (("minimum", "20.96446"), ("maximum", "178.76635")):
        assert abs(F(extrema[end]["delta"]) - F(rounded)) < F(1, 200_000)
    native = loads((followup / "calibration/native_summary.json").read_text())["rows"]
    assert set(native["flat"]) == set(native["cubic"]) and len(native["flat"]) == 168
    for label, expected in (("flat", 119), ("cubic", 168)):
        rows = native[label].values()
        assert sum(r["screen"] for r in rows) == expected
        assert all(r["verdict"] == "yes" and 0 <= r["low"] <= r["high"] < 0.25 for r in rows)
        assert all(r["size"] == 16 + r["m"] + 64*(4*r["m"] + 512) for r in rows)
        assert sum(r["size"] for r in rows) == 83_668_608
    print("Seven fresh row runs, both bank costs, penalty extrema and both 168-map summaries agree")


if __name__ == "__main__":
    assert __debug__
    for side in (2**14, 2**18, 2**22):
        cases = [crossing_test(side, q) for q in (F(99, 100), F(101, 100))]
        assert [r[1] for r in cases] == [1024, 4096]
        print("Square-root slot count", side, "ceilings of scaled excess", *(r[2] for r in cases))
    floor_test()
    mode_marginals()
    contact_test()
    private_space_test()
    cycle_test()
    gap_and_receipts()
