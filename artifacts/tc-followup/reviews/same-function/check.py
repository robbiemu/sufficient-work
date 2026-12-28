"""Exact checks for the same-function construction and the shorter finite alphabets."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, comb, isqrt
from struct import pack, unpack


D = 2**22
Q = 4096 * D
ELL = Q // 64
DELTA = Q // 128
IDS = range(1, 65)
HEAD = frozenset(range(1, 17))
RISKLIMIT = F(1, 20)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def binary32(x):
    return unpack(">f", pack(">f", x))[0]


def squares(value, pairs):
    """Express an integer as squares in the shared low-to-high coordinate order."""
    result = []
    for j in range(pairs):
        value, digit = divmod(value, 4)
        result.extend(((digit % 2) << j, (digit // 2) << j, (digit // 2) << j))
    assert value in (0, 1)
    return result + [value << pairs]


def variable(level):
    first = 3 * level
    tail = squares(4096**2 - first**2, 12)
    return [first, *tail]


def head(i):
    return [0, DELTA * (i <= 16) + 2 * i * 4096, DELTA]


def matrix_row(i, v):
    a = head(i)[1] // 4096
    remainder = D**2 - (a**2 + (a // 2)**2 + 2*(D//128)**2 + 2*(D//64)**2 + 1)
    h = isqrt(remainder)
    assert 10000*(D**2-remainder) < 8*D**2 and 1000*h*h > 999*D**2
    assert 0 <= remainder - h*h < 2*D
    axes = [0, 0]
    axes[int(i > 16)] = (-1)**i * h
    z = squares(remainder - h*h, 11)
    fixed = [4096*x for x in [*axes, *z]]
    return [-4096*(a//2), *v, *fixed, *(ELL*(k == i) for k in IDS), DELTA]


def gradient(i, v):
    # All other coordinates of the dense A block vanish on every example.
    return [*head(i), *matrix_row(i, v), *(ELL*(i == k) for k in IDS)]


def all_levels():
    vs = [variable(j) for j in range(1, 1065)]
    width = len(vs[0])
    coords = {0, Q, Q//2}
    for j, v in enumerate(vs, 1):
        coords.update(v)
        assert dot(v, v) == 4096**2
        assert v[0] == 3*j
        coords.add(2*j)
    for i in IDS:
        fixed = gradient(i, [0]*width)
        coords.update(fixed)
        assert dot(fixed, fixed) + 4096**2 == Q**2
        assert fixed[1] + 2*fixed[3] == 0
    for z in coords:
        assert F.from_float(binary32(F(z, Q))) == F(z, Q)
    assert len(set(head(i)[1] for i in IDS)) == 64
    assert min(head(i)[1] for i in HEAD) > max(head(i)[1] for i in IDS if i not in HEAD)
    print("64 fixed rows and 1064 variable blocks factor all 68096 norm and score identities")
    print("scaled coordinate values checked in binary32", len(coords))
    return width


def ceiling_cosine(numerator, denominator_squared):
    """Round an absolute cosine bound up to a millionth using integers."""
    x = numerator**2 * 10**12
    y = isqrt(x // denominator_squared)
    return y + (y*y*denominator_squared < x)


def check_exchanges(width, levels):
    rows = [gradient(i, [0]*width) for i in IDS]
    concrete = [gradient(i, variable(j)) for i, j in zip(IDS, levels, strict=True)]
    for name, inside, outside in (("raw", 1, 0), ("centered", 3, -1)):
        weights = [inside if i in HEAD else outside for i in IDS]
        selected = [dot(weights, col) for col in zip(*rows, strict=True)]
        squared = dot(selected, selected)
        radius = 4096 * sum(map(abs, weights))
        worst = 0
        for i, j in product(range(16), range(16, 64)):
            swapped = [x + (inside-outside)*(v-u)
                       for x, u, v in zip(selected, rows[i], rows[j], strict=True)]
            den = squared * dot(swapped, swapped)
            num = abs(dot(selected, swapped)) + radius**2
            assert 25 * num**2 < 16 * den
            worst = max(worst, ceiling_cosine(num, den))
        before = [dot(weights, col) for col in zip(*concrete, strict=True)]
        weights[0], weights[-1] = weights[-1], weights[0]
        after = [dot(weights, col) for col in zip(*concrete, strict=True)]
        actual = ceiling_cosine(abs(dot(before, after)), dot(before, before)*dot(after, after))
        print(f"{name} 768 exchanges at arbitrary levels |cosine| <= 0.{worst:06}")
        print(f"{name} explicit exchange |cosine| rounded up 0.{actual:06}")


def check_shear(old_levels, new_levels):
    old = [matrix_row(i, variable(j)) for i, j in zip(IDS, old_levels, strict=True)]
    new = [matrix_row(i, variable(j)) for i, j in zip(IDS, new_levels, strict=True)]
    width = len(variable(1))
    m = len(old[0])
    private = m - 65
    changes = []
    for i, (a, b) in enumerate(zip(old, new, strict=True)):
        assert a[:1] == b[:1] and a[1+width:] == b[1+width:]
        assert a[private:-1] == [ELL*(j == i) for j in range(64)]
        changes.append([y-x for x, y in zip(a[1:1+width], b[1:1+width], strict=True)])
    squared = sum(dot(v, v) for v in changes)
    assert squared * 4096**2 <= ELL**2
    for theta in ([(j % 11)-5 for j in range(m)], [0]*(m-1) + [ELL]):
        # In common units, moved = ELL times (I-S)theta. The private
        # coordinates are the only ones S can change.
        moved = [ELL*x for x in theta]
        for i, dv in enumerate(changes):
            moved[private+i] -= dot(dv, theta[1:1+width])
        assert moved[0] + moved[1] == ELL*(theta[0] + theta[1])
        for a, b in zip(old, new, strict=True):
            assert dot(b, moved) == ELL*dot(a, theta)
        if theta[-1] == ELL:
            assert moved == [ELL*x for x in theta]
    return sum(any(v) for v in changes)


def logit_numerator(row, h, query, u, theta, eta, d, multiplier):
    # Multiply the offset-free logit by Q^3. A fixed offset drops out
    # of the centered difference for each of the three trainable blocks.
    if query:
        inner = Q*(theta[0] + theta[1])
    else:
        inner = dot(row, theta) - ELL*DELTA
    feature = [h[0]*Q + inner, h[1]*Q, h[2]*Q]
    return eta*d*multiplier*dot(u, feature)


def differentiate(levels):
    checked = 0
    labels = []
    confidences = set()
    for i, j in enumerate([*levels, 1], 1):
        query = i == 65
        row = matrix_row(1 if query else i, variable(j))
        m = len(row)
        h = [0, Q//2, 0] if query else head(i)
        u = [Q, 0, 0]
        theta = [0]*(m-1) + [ELL]
        eta = (-1)**i
        d = 1 + (i//2) % 2
        if not query:
            labels.append((1-eta)//2)
        for multiplier, magnitude in ((4, d), (2, 1)):
            # The logit's odds are (4d-1)^(-eta) for the confident version.
            odds = F(4*magnitude-1)**(-eta) if multiplier == 4 else F(1)
            prob = odds / (1 + odds)
            loss_slope = prob - (1-eta)//2
            assert loss_slope == F(eta, multiplier*magnitude)
            if multiplier == 4:
                confidences.add(max(prob, 1-prob))
            expected_theta = [Q, Q] + [0]*(m-2) if query else row.copy()
            expected_row = [0]*(m-1) + [0 if query else ELL]
            for block, expected in ((u, h), (theta, expected_theta), (row, expected_row)):
                for k, numerator in enumerate(expected):
                    block[k] += Q
                    plus = logit_numerator(row, h, query, u, theta, eta, magnitude, multiplier)
                    block[k] -= 2*Q
                    minus = logit_numerator(row, h, query, u, theta, eta, magnitude, multiplier)
                    block[k] += Q
                    assert (plus-minus)*eta == 2*Q**2*multiplier*magnitude*numerator
                    checked += 1
    assert sum(labels) == 32 and confidences == {F(3, 4), F(7, 8)}
    print("exact single-coordinate derivatives on 65 examples and both losses", checked)


def explicit_panel():
    # Only IDs 1 and 64 straddle the top-16 boundary.
    levels = [52, *range(55, 70), *range(1, 48), 53]
    top = lambda keys: frozenset(sorted(IDS, key=lambda i: -keys[i-1])[:16])
    assert top(levels) == HEAD - {1} | {64}
    low = [*levels[:-1], 51]
    high = [54, *levels[1:]]
    assert top(low) == top(high) == HEAD
    assert check_shear(levels, low) == check_shear(levels, high) == 1
    assert check_shear(levels, [1065-j for j in levels]) == 64
    exact_order = []
    other_order = []
    layerwise = []
    for i, j in zip(IDS, levels, strict=True):
        p = binary32(F(head(i)[1], 2*Q))
        t = binary32(F(3*j, Q))
        exact_order.append(binary32(binary32(binary32(p-p)+t)/1.5))
        other_order.append(binary32(binary32(binary32(p+t)-p)/1.5))
        layerwise.append(binary32(binary32(p+binary32(-p+t))/1.5))
        assert F.from_float(exact_order[-1]) == F(2*j, Q)
    assert top(exact_order) == top(levels) and top(other_order) == top(layerwise) == HEAD
    words = [pack(">f", other_order[i-1]).hex() for i in (1, 64)]
    assert words == ["31d55555", "31d40000"]
    assert [pack(">f", layerwise[i-1]).hex() for i in (1, 64)] == words
    print("two perfect neighbors differ from the failing panel at one ID each")
    print("one-row and 64-row shears preserve all coefficients and have distance <= 1/4096")
    print("binary32 reordered and layerwise dots swap IDs 1 and 64 at levels 52 and 53", *words)
    return levels


def checkpoint_boundary():
    # f(x,y) = x A theta + y b^T theta, with b=e1 and theta=e3.
    # Swapping the first two axes fixes the checkpoint function, while
    # the fixed direct query vector is outside the symmetry of this edit.
    theta = (0, 0, 1)
    b = (1, 0, 0)
    a = (1, 0, 0)
    changed = (0, 1, 0)
    assert dot(a, theta) == dot(changed, theta) == dot(b, theta) == 0
    query = (*b, 0, 0, 0)
    old = (*a, *theta)
    new = (*changed, *theta)
    assert dot(query, old) == 1 and dot(query, new) == 0
    assert dot(old, old) == dot(new, new) == 2
    print("orthogonal checkpoint edit outside the global symmetry changes query dot 1 to 0")


def exponent(x):
    e = x.numerator.bit_length() - x.denominator.bit_length()
    return e - (x < F(2)**e)


def nearest(x):
    """Nearest normal binary32 to a nonnegative rational in the range used here."""
    if x == 0:
        return x
    step = F(2)**(exponent(x)-23)
    return step*round(x/step)


def rounded_sqrt(x):
    step = F(2)**(exponent(x)//2-23)
    scaled_squared = x / step**2
    lo = isqrt(scaled_squared.numerator // scaled_squared.denominator)
    midpoint_squared = (lo + F(1, 2))**2
    return step*(lo + (scaled_squared > midpoint_squared or
                       (scaled_squared == midpoint_squared and lo % 2 == 1)))


def score_with_norm(i, j, reverse):
    coords = gradient(i, variable(j))
    if reverse:
        coords.reverse()
    squared = F(0)
    for value in coords:
        if value:
            squared = nearest(squared + nearest(F(value, Q)**2))
    norm = rounded_sqrt(squared)
    return squared, nearest(F(3*j, Q) / nearest(F(3, 2)*norm))


def rounded_variant(levels):
    u = F(1, 2**24)
    # Each dot-product power-of-two factor acts on an integer in Q units.
    assert all(head(i)[1] % 32 == 0 for i in IDS)
    assert max(head(i)[1]//32 for i in IDS) + 3*1064 < Q//2**11
    query_numerators = [1, 2, 32, 32, 15, 5, 1]
    assert sum(x*x for x in query_numerators) == 2304
    assert rounded_sqrt(F(2304, 1024)) == F(3, 2)
    width = len(variable(1))
    fixed_nnz = max(sum(bool(z) for z in gradient(i, [0]*width)) for i in IDS)
    variable_nnz = max(sum(bool(z) for z in variable(j)) for j in range(1, 1065))
    assert fixed_nnz + variable_nnz <= 79
    guard = ((1+u)/(1-u))**43
    assert guard < 1 + F(6, 10**6)
    assert (1-u)**-200 < 1 + F(12, 10**6)
    ordered_heads = sorted(IDS, key=lambda i: head(i)[1])
    def head_score_squared(i):
        a = head(i)[1]
        return F(a*a, a*a+DELTA**2)
    minimum, i, j = min((head_score_squared(j)/head_score_squared(i), i, j)
                        for i, j in zip(ordered_heads[:-1], ordered_heads[1:], strict=True))
    assert (i, j) == (15, 16)
    assert minimum == F(43428203193125, 43425557635877)
    assert (1+F(30, 10**6))**2 < minimum < (1+F(31, 10**6))**2
    assert 1+F(940, 10**6) < F(1064, 1063)
    print("rounded variant score factor spread below 6 ppm, head gap above 30 ppm")
    print("full gap above 940 ppm, maximum nonzero candidate norm summands",
          fixed_nnz + variable_nnz)
    for reverse in (False, True):
        scores = [score_with_norm(i, j, reverse)[1] for i, j in zip(IDS, levels, strict=True)]
        assert sorted(IDS, key=lambda i: scores[i-1]) == sorted(IDS, key=lambda i: levels[i-1])
    words = [[pack(">f", x).hex() for x in score_with_norm(1, 1, reverse)]
             for reverse in (False, True)]
    assert words == [["3f7fffff", "2f000001"], ["3f800000", "2f000000"]]
    print("rounded variant ID 1 level 1 (norm squared, score) forward", *words[0],
          "reverse", *words[1])


def split_points(r, b):
    def miss(n, t):
        # Positions of the sample, with the marked set held fixed.
        return F(comb(n-r, t), comb(n, t))
    return {s: (miss(16, s), miss(48, b-s))
            for s in range(max(0, b-48), min(16, b)+1)}


def dual_minorant(points, upper):
    """A lower bound on E[v] when E[x] <= upper, from affine minorants."""
    slopes = {F(0)}
    for (x1, v1), (x2, v2) in combinations(points, 2):
        if x1 != x2:
            slope = (v1-v2)/(x1-x2)
            if slope < 0:
                slopes.add(slope)
    def candidate(slope):
        intercept = min(v-slope*x for x, v in points)
        return slope*upper + intercept, slope, intercept
    best, slope, intercept = max(candidate(slope) for slope in slopes)
    assert slope <= 0 and all(slope*x + intercept <= v for x, v in points)
    return best


def alphabet_arithmetic():
    schedule = [0, 61, 41, 41, 35, 35, 25, 25, 25, 25, 25, 25, 24, 24, 24, 19, 12]
    endpoints = [10**6, 50000, 25065, 18254, 15114, 13648, 12888, 12280, 11620,
                 10901, 10118, 9265, 8335, 7320, 6207, 4987, 3557, -579]
    points = split_points(5, 30)
    for cost, u, expected in zip(schedule, endpoints[:-1], endpoints[1:], strict=True):
        eta = F(cost, 40000)
        graph = [(x, min(eta/x, y) if x else y) for x, y in points.values()]
        bound = dual_minorant(graph, F(u, 10**6))
        assert ceil(10**6 * (RISKLIMIT + eta - bound)) == expected
    print("234 levels, 17 rational affine minorants, final upper in millionths", endpoints[-1])
    single = split_points(1, 61)
    assert all(y == F(1, 16)-x/3 for x, y in single.values())
    penalty = max(x*y for x, y in single.values())
    lower = F(1, 16) - penalty - max(x for x, _ in single.values())/39
    assert penalty == F(1, 384) and lower == F(275, 4992) > RISKLIMIT
    print("70 levels, three weighted edges, worst risk at least", lower)
    for r, s, b, reference in ((5, 9, 31, F(1683, 39104)), (1, 16, 62, F(1, 24))):
        x, y = split_points(r, b)[s]
        assert x+y-x*y == reference < RISKLIMIT
    x, y = points[8]
    small = max(x + F(8, 16)*y, F(26, 48)*x + y) - x*y
    assert small == F(911, 20304) < RISKLIMIT and F(3, 64) < RISKLIMIT
    print("upper risks at caps 31 and 62", F(1683, 39104), F(1, 24))
    print("known alphabets through 73 and 65 levels", small, F(3, 64))


def conditional_example():
    # Bottom insider and top outsider are marked. Seeing middle insider 5
    # sends the second probe outside. All paths assure in this example.
    total = switched = no_marks = 0
    for inside, outside in product(permutations([3, 5, 7]), permutations([1, 2, 4])):
        total += 1
        if inside[0] == 5:
            switched += 1
            no_marks += outside[0] != 4
    joint = F(no_marks, total)
    conditioned = F(no_marks, switched)
    ordinary_weight = F(1, 2)
    assert joint == ordinary_weight*F(2, 3)**2 == F(2, 9)
    assert conditioned == F(2, 3) and conditioned != F(2, 3)**2
    print("36 labeled assignments, split 1+1, joint miss", joint, "conditional miss", conditioned)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    width = all_levels()
    levels = explicit_panel()
    checkpoint_boundary()
    differentiate(levels)
    check_exchanges(width, levels)
    rounded_variant(levels)
    conditional_example()
    alphabet_arithmetic()
