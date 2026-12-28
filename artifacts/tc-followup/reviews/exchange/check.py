"""Independent exact checks for the exchange, completion and finite-alphabet claims."""
from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import combinations, combinations_with_replacement
import json
from math import ceil, comb, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/tc-followup"
RISK = F(1, 20)


def inner(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def weighted_sum(weights, rows):
    return tuple(inner(weights, col) for col in zip(*rows, strict=True))


def power2(e):
    return F(1 << e) if e >= 0 else F(1, 1 << -e)


def binary_exponent(x):
    e = x.numerator.bit_length() - x.denominator.bit_length()
    return e - (abs(x) < power2(e))


def round_binary(x, precision):
    """Nearest-even rounding for the normal binary numbers used here."""
    assert precision in (24, 53)
    if not x:
        return F(0)
    e = binary_exponent(x)
    minimum, maximum = (-1022, 1023) if precision == 53 else (-126, 127)
    assert minimum <= e <= maximum
    step = power2(e - precision + 1)
    return round(x/step)*step


def floor_sqrt(x):
    return isqrt(x.numerator // x.denominator)


def sqrt_box(x, scale):
    i = floor_sqrt(x*scale**2)
    lo = F(i, scale)
    hi = F(i + (lo**2 < x), scale)
    assert lo**2 <= x <= hi**2
    return lo, hi


def quadratic_minimum(a, b, c):
    """Minimum of a + bu + cu² over the closed unit interval."""
    values = [a, a+b+c]
    if c > 0 and -2*c < b < 0:
        values.append(a-b*b/(4*c))
    return min(values)


def exchange():
    # All varying coordinates here are for unit scale. At scale s they multiply by s.
    y = list(range(1, 15)) + [-105, 256, 512]
    for j in range(1, 24):
        y.extend([-(768+23+j), 768+j])
    y.append(1553)
    y = tuple(F(value, 1024) for value in y)
    assert len({abs(value) for value in y}) == 64
    head = sorted(range(64), key=lambda i: abs(y[i]))
    assert head[:17] == list(range(17))
    assert sum(y[:15]) == 0 and sum(y) == F(7, 4)
    S, Fset = set(range(16)), set(range(15)) | {16}

    def centered(selection):
        return [F(i in selection, 16) - F(1, 64) for i in range(64)]

    rows_by_sign = []
    for sign in (1, -1):
        rows = [(yi, F(1, 16), 0, 0) for yi in y]
        rows[15] = (y[15], F(sign, 8), F(1, 8), F(1, 8))
        rows_by_sign.append(rows)
        query = (0, F(1, 2), 0, 0)
        A = [inner(row, query) for row in rows]
        B = [inner(row, row) for row in rows]
        assert min(A) >= -F(1, 16)
        assert max(B + [inner(query, query)]) == F(2415905, 1048576) < 3
        expected = head[:]
        if sign < 0:
            expected[15], expected[16] = expected[16], expected[15]
        minima = []
        for i, j in combinations(expected, 2):
            # Divide the difference of the two squared-key cross products by d=s².
            a = 2*(A[i]-A[j]) + B[j]-B[i]
            b = A[i]**2-A[j]**2 + 2*(A[i]*B[j]-A[j]*B[i])
            c = A[i]**2*B[j]-A[j]**2*B[i]
            minima.append(quadratic_minimum(a, b, c))
        assert len(minima) == 2016 and min(minima) > 0
        x, y_alt = (weighted_sum(centered(selection), rows) for selection in (S, Fset))
        assert x == tuple(-3*item for item in y_alt) and y_alt[2] == -F(1, 512)
        print(f"exchange sign {sign:+d}, 2016 strictly positive comparisons, minimum {min(minima)}")

        # Even a correctly rounded *final* cosine loses all strict scores here.
        d = F(1, 2**40)
        midpoint = 1-F(1, 2**25)
        all_head = [1/(1+d*yi**2) for yi in y]
        all_full = [(1+d*a)**2/((1+d*b)*(1+d/4)) for a, b in zip(A, B, strict=True)]
        assert all(midpoint**2 < score <= 1 for score in all_head+all_full)
        if sign == -1:
            assert 1+16*A[15] == 0 and all(1+16*A[i] > 0 for i in range(64) if i != 15)
    left, right = rows_by_sign
    assert [i for i in range(64) if left[i] != right[i]] == [15]
    assert all(r[0] == t[0] and inner(r, r) == inner(t, t) for r, t in zip(left, right, strict=True))
    print("s=2^-20, all 64 head and full mathematical cosines round to binary32 one in both settings")
    print("s=4, minus row 15 has zero query dot while all other query dots are positive")

    for t in (F(1), F(2)):
        rows = [(yi, 0, 0) for yi in y]
        rows[15] = (y[15], 1/(4*t), t/4)
        score_den = [1+inner(row, row) for row in rows]
        assert len(set(score_den)) == 64
        ranking = sorted(range(64), key=score_den.__getitem__)
        inversions = sum(ranking.index(i) > ranking.index(j) for i, j in combinations(head, 2))
        assert inversions == t-1
        u, v = (weighted_sum(centered(set(order[:16])), rows) for order in (head, ranking))
        assert any(v) and u == tuple((1 if t == 1 else -3)*q for q in v)
        print(f"scaling t={t}, row 15 squared length {score_den[15]}, inversions {inversions}")


def read_gram():
    # Decode the published decimal encodings, round each input to binary64, then
    # reproduce the stored group's left-to-right binary64 sums with exact rationals.
    path = ART / "selection/grams/openbook3-text.json.gz"
    raw = json.loads(gzip.decompress(path.read_bytes()), parse_float=F)
    assert raw["key"] == "openbook3" and raw["loss"] == "text" and raw["ids"] == list(range(68))
    selected = {"head", "attn4", "attn5"}
    assert selected.issubset(raw["groups"])
    full = [[F(0)]*68 for _ in range(68)]
    proxy = [[F(0)]*68 for _ in range(68)]
    pairs = combinations_with_replacement(range(68), 2)
    for (i, j), parts in zip(pairs, zip(*raw["grams"], strict=True), strict=True):
        whole = partial = F(0)
        for name, part in zip(raw["groups"], parts, strict=True):
            entry = round_binary(part, 53)
            whole = round_binary(whole+entry, 53)
            if name in selected:
                partial = round_binary(partial+entry, 53)
        full[i][j] = full[j][i] = whole
        proxy[i][j] = proxy[j][i] = partial
    return full, proxy


def rank(dots, squared_lengths):
    assert min(squared_lengths) > 0
    keys = [x*abs(x)/n for x, n in zip(dots, squared_lengths, strict=True)]
    assert len(set(keys)) == len(keys)
    return sorted(range(len(keys)), key=keys.__getitem__, reverse=True)


def bank_metric(H):
    # H = L diag(D) L^T. Transform a dot column by solving L u = d.
    size = len(H)
    L = [[F(i == j) for j in range(size)] for i in range(size)]
    D = []
    for j in range(size):
        divisor = H[j][j] - sum(L[j][k]**2*D[k] for k in range(j))
        assert divisor > 0
        D.append(divisor)
        for i in range(j+1, size):
            L[i][j] = (H[i][j]-sum(L[i][k]*L[j][k]*D[k] for k in range(j)))/divisor
    assert all(H[i][j] == sum(L[i][k]*D[k]*L[j][k] for k in range(size))
               for i in range(size) for j in range(size))

    def transform(d):
        u = []
        for j, value in enumerate(d):
            u.append(value-inner(L[j][:j], u))
        return u

    def metric(u, v):
        return sum(x*y/z for x, y, z in zip(u, v, D, strict=True))

    return transform, metric


def closing_triangle(segments, target):
    """Set all but two common weighted rows on one axis, close the rest in a plane."""
    a, b = 1, 20
    positive = {0, 5, 9, 13, 14, 15, 18, 23, 24, 28, 29, 30, 31, 32, 33, 35,
                36, 38, 39, 40, 42, 45, 46, 47, 51, 54, 55, 57, 60, 63}
    assert {a, b} <= segments.keys() and positive <= segments.keys()-{a, b}
    lower = upper = F(target)
    for i in segments.keys()-{a, b}:
        lo, hi = segments[i]
        if i in positive:
            lower, upper = lower-hi, upper-lo
        else:
            lower, upper = lower+lo, upper+hi
    direction = 1
    if upper < 0:
        direction, lower, upper = -1, -upper, -lower
    shortest = max(segments[a][1]-segments[b][0], segments[b][1]-segments[a][0], 0)
    longest = segments[a][0]+segments[b][0]
    assert shortest < lower <= upper < longest
    return a, b, direction, lower, upper


def completion():
    full, proxy = read_gram()
    n = [full[i][i] for i in range(64)]
    H = [row[64:] for row in full[64:]]
    D = [row[64:] for row in full[:64]]
    full_order = rank([row[0] for row in D], n)
    proxy_order = rank([proxy[i][64] for i in range(64)], [proxy[i][i] for i in range(64)])
    S, Fset = set(proxy_order[:16]), set(full_order[:16])
    assert S-Fset == {62} and Fset-S == {2}

    saved = json.loads((ART / "selection/results/paid.json").read_bytes())
    case = "openbook3-text-attention-single"
    receipt = saved["rows"][case]
    assert receipt["head"] == proxy_order[:16] and receipt["full"] == full_order[:16]
    assert receipt["core"]["exact"]["answer"] == "guaranteed" and receipt["split"]["box"] == "guaranteed"
    held = {k: r for k, r in saved["rows"].items()
            if k.endswith("-attention-single") and int(k.split("-")[0][-1]) >= 2}
    assert len(held) == 48 and all(r["good"] for r in held.values())
    counts = Counter(r["core"]["box"] for r in held.values())
    assert counts == {"guaranteed": 42, "adverse": 5, "unknown": 1}
    assert [k for k, r in held.items() if r["core"]["box"] == "unknown"] == [case]

    c, d = ([F(4*(i in sel)-1, 4) for i in range(64)] for sel in (S, Fset))
    def measured(v, w):
        return sum(v[i]*w[j]*full[i][j] for i in range(64) for j in range(64))

    xx, yy, xy = measured(c, c), measured(d, d), measured(c, d)
    assert min(xx, yy, xy) > 0 and 25*xy**2 > 16*xx*yy
    ml, mh = sqrt_box(xy**2/(xx*yy), 10**6)

    for i, row in enumerate(D):
        for j in (0, 2):
            radius2 = n[i]*H[j][j]/1024**2
            delta = floor_sqrt(F(9, 16)*radius2)
            assert delta**2 <= F(9, 16)*radius2 < (delta+1)**2
            row[j] += -delta if i in S|Fset else delta
    assert rank([row[0] for row in D], n) == full_order
    transform, metric = bank_metric(H)
    projected = [transform(row) for row in D]
    residual2 = [ni-metric(u, u) for ni, u in zip(n, projected, strict=True)]
    assert min(residual2) > 92647
    lengths = [sqrt_box(n2, 10**15) for n2 in residual2]
    segments = {i: (abs(c[i])*lo, abs(c[i])*hi) for i, (lo, hi) in enumerate(lengths) if c[i] == d[i]}
    total_lo = sum(lo for lo, hi in segments.values())
    assert len(segments) == 62 and total_lo > 26874
    assert all(hi < total_lo-lo for lo, hi in segments.values())
    a, b, direction, close_lo, close_hi = closing_triangle(segments, 116)

    vl, vh = lengths[62]
    wl, wh = lengths[2]
    xl, xh = 116+(3*vl+wl)/4, 116+(3*vh+wh)/4
    yl, yh = 116-(vh+3*wh)/4, 116-(vl+3*wl)/4
    assert xl > 0 > yh
    p, q = weighted_sum(c, projected), weighted_sum(d, projected)
    xx, yy, xy = metric(p, p), metric(q, q), metric(p, q)
    zl, zh = xy+xh*yl, xy+xl*yh
    assert zl > 0
    low_sq = zl**2/((xx+xh**2)*(yy+yl**2))
    high_sq = zh**2/((xx+xl**2)*(yy+yh**2))
    low, high = sqrt_box(low_sq, 10**9)[0], sqrt_box(high_sq, 10**9)[1]
    assert (low, high) == (F(799455638, 10**9), F(799455639, 10**9)) and high < F(4, 5)
    print(f"{case}, measured cosine in [{ml},{mh}], 64/64 full ranks preserved")
    print(f"common polygon contains [0,26874], target 116, closing IDs {a} and {b}, "
          f"direction {direction:+d}, required closing length in [{close_lo//1},{ceil(close_hi)}]")
    print(f"completed cosine in [{low},{high}], held full-box decisions 42 guaranteed and 6 adverse")
    a = F(299, 100)
    assert F(69-5, 77+3) == F(4, 5) and (a*a-1)/(a*a+1) < F(4, 5)
    print("four-row example, full midpoint (3,0), worst cosine 4/5 at opposite residuals")


def misses(k, r, s):
    return F(comb(k-s, r), comb(k, r))


def edge_splits(r, budget):
    return [(misses(16, r, s), misses(48, r, budget-s))
            for s in range(max(0, budget-48), min(16, budget)+1)]


def affine_lower(points, upper):
    # Every nonincreasing affine minorant gives E[v] >= slope*upper + intercept.
    slopes = {F(0)}
    for (x, v), (other_x, other_v) in combinations(points, 2):
        if x != other_x:
            slope = (v-other_v)/(x-other_x)
            if slope < 0:
                slopes.add(slope)
    certificates = []
    for slope in slopes:
        intercept = min(v-slope*x for x, v in points)
        assert all(v >= slope*x+intercept for x, v in points)
        certificates.append(slope*upper+intercept)
    return max(certificates)


def finite_alphabets():
    single = edge_splits(1, 61)
    assert all(y+x/3 == F(1, 16) for x, y in single)
    charge = max(x*y for x, y in single)
    assert charge == F(1, 384)
    bound = F(1, 16)-charge-max(x for x, y in single)/(3*(1+3+9))
    assert bound == F(275, 4992) > RISK
    print(f"70 levels, three-edge risk lower bound {bound}")

    schedule = [0, 61, 41, 41, 35, 35, 25, 25, 25, 25, 25, 25, 24, 24, 24, 19, 12]
    recall = edge_splits(5, 30)
    million = 10**6
    bounds = [million]
    for numerator in schedule:
        eta = F(numerator, 40000)
        points = [(x, min(y, eta/x) if x else y) for x, y in recall]
        lower = affine_lower(points, F(bounds[-1], million))
        bounds.append(ceil(million*(RISK+eta-lower)))
    assert bounds[-1] == -579 and min(bounds[:-1]) >= 0
    print("234 levels, dual affine upper bounds for one million times X_j", *bounds)
    for r, cap in ((5, 31), (1, 62)):
        risk = min(x+y-x*y for x, y in edge_splits(r, cap))
        assert risk <= RISK
        print(f"cap {cap}, clean sampled-strata upper risk {risk}")
    x, y = misses(16, 5, 8), misses(48, 5, 22)
    known = max(x+F(8, 16)*y, y+F(26, 48)*x)-x*y
    assert known == F(911, 20304) < RISK and F(3, 64) < RISK
    print(f"known distinct levels, 73-level recall upper risk {known}, 65-level exact upper risk 3/64")


def integer_row(i, level):
    scale = 2**24
    delta = scale//128
    a = 4*i+(delta if i <= 16 else 0)
    b = 5*level-3*(a//4)
    remaining = scale**2-a*a-delta*delta-b*b
    h = isqrt(remaining)
    balance = remaining-h*h
    sign = 1 if i % 2 == 0 else -1
    axes = (sign*h, 0) if i <= 16 else (0, sign*h)
    extra = []
    for bit in range(25):
        value = ((balance >> bit) & 1) << (bit//2)
        extra.extend([value]*(1+bit%2))
    row = (0, a, delta, b, *axes, *extra)
    assert sum(v*v for v in row) == scale**2 and 3*a+4*b == 20*level
    assert all(abs(v) <= scale for v in row)
    assert all(100*abs(v) < scale for v in (a, delta, b))
    assert ((scale-h)**2+balance)*2000**2 < scale**2
    return row


def round_root32(x):
    step = power2(binary_exponent(x)//2-23)
    k = floor_sqrt(x/step**2)
    halfway_squared = ((F(k)+F(1, 2))*step)**2
    return (k + (x > halfway_squared or (x == halfway_squared and k % 2 == 1)))*step


def binary32():
    # The largest reviewed prefix contains the other one. Integer checks cover every reply.
    grid = set()
    head_coordinates = []
    for i in range(1, 65):
        for level in range(1, 235):
            row = integer_row(i, level)
            grid.update(row)
        head_coordinates.append(F(row[1], 2**24))
    assert len(set(head_coordinates)) == 64 and min(head_coordinates[:16]) > max(head_coordinates[16:])
    for centered in (False, True):
        c = [F(i < 16)-(F(1, 4) if centered else 0) for i in range(64)]
        assert sum(map(abs, c)) <= 24 and inner(head_coordinates, c) > F(9, 100)
        assert sum(ci*(-1)**i for i, ci in enumerate(c[:16])) == 0
        assert sum(ci*(-1)**i for i, ci in enumerate(c[16:])) == 0
    assert (F(7, 5)+F(24, 2000))**2 < 2
    cosine_bound = F(24, 2000)/F(9, 100)+F(48, 100)/F(7, 5)
    assert cosine_bound == F(10, 21) < F(4, 5)
    for numerator in grid:
        x = F(numerator, 2**24)
        assert round_binary(x, 24) == x and round_binary(2*x, 24) == 2*x
    assert all(round_binary(3*a/4, 24) == 3*a/4 for a in head_coordinates)
    for j in range(1, 235):
        tau = F(j, 2**22)
        assert round_binary(5*tau/4, 24) == 5*tau/4 and round_binary(tau, 24) == tau
    print(f"234-level prefix, {64*234} exact unit rows, dimension {len(row)}, {len(grid)} distinct coordinate numerators")
    print(f"every single exchange, raw and centered absolute cosine below {cosine_bound}")

    def values(i, reverse):
        g = [F(v, 2**24) for v in integer_row(i, 1)]
        norm2 = 0
        for t in (reversed(g) if reverse else g):
            norm2 = round_binary(norm2+round_binary(t*t, 24), 24)
        num = round_binary(round_binary(F(3, 4)*g[1], 24)+g[3], 24)
        den = round_binary(F(5, 4)*round_root32(norm2), 24)
        return norm2, round_binary(num/den, 24)

    expected = F(1, 2**22)
    assert values(1, False) == (1-power2(-24), expected+power2(-45))
    assert values(1, True) == (1, expected)
    other = next(i for i in range(2, 65) if values(i, False) == (1, expected))
    print(f"level 1, ascending-coordinate binary32 gives row 1 key 2^-22+2^-45 and row {other} key 2^-22")
    print("reversing only the square-add order gives row 1 norm squared one and key 2^-22")


if __name__ == "__main__":
    assert __debug__
    exchange()
    completion()
    finite_alphabets()
    binary32()
