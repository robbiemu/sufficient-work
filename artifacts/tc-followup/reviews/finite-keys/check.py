"""Independent finite-oracle checks. Python 3.11, standard library, one thread."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, comb, factorial, isqrt, prod, sqrt
from struct import pack, unpack


RISK = F(1, 20)


def miss(population, marks, probes):
    if probes > population - marks:
        return F(0)
    return prod((F(population - marks - i, population - i)
                 for i in range(probes)), start=F(1))


def splits(k, n, r, cap):
    return {s: (miss(k, r, s), miss(n, r, cap - s))
            for s in range(max(0, cap - n), min(cap, k) + 1)}


def original_caps():
    for r, cap, steps in ((5, 30, 100), (1, 61, 6)):
        rows = splits(16, 48, r, cap)
        a = min(x + y for x, y in rows.values())
        debit = max(max(x, y) * max(0, a - max(x, y)) for x, y in rows.values())
        lower = F(steps - 1, steps) * a - debit
        coarse = F(steps - 1, steps) * a - (a * a / 4 if debit else 0)
        assert lower >= coarse > RISK
        printed = F(2422406483, 48382401600) if r == 5 else F(5, 96)
        assert coarse == printed
        next_rows = splits(16, 48, r, cap + 1)
        risk, s = min((x + y - x*y, s) for s, (x, y) in next_rows.items())
        assert risk <= RISK and (s, cap + 1 - s) == ((9, 22) if r == 5 else (16, 46))
        print(f"r={r} cap={cap} levels={64 + 2*r*steps} A={a} "
              f"coarse={coarse} refined={lower} next split={s}+{cap+1-s} risk={risk}")


def panel_chain(k, n, r, steps, marks, lo, hi):
    def inside(j, i):
        for h in range(j, steps):
            ids = marks[h][0]
            if i in ids:
                return n + 2*r*h + 1 + ids.index(i)
        return hi[i]

    def outside(j, i):
        for h in reversed(range(j)):
            ids = marks[h][1]
            if i in ids:
                return n + 2*r*h + r + 1 + ids.index(i)
        return lo[i-k]

    return [tuple(inside(j, i) if i < k else outside(j, i) for i in range(k+n))
            for j in range(steps+1)]


def policy(read, k, n, cap, seed):
    """A labelled, numerical, sometimes early-stopping decision, padded to cap."""
    unused = list(range(k+n))
    chosen = []
    state = seed + 1
    release = None
    for depth in range(cap):
        if release is None:
            pool = [i for i in unused if (i < k) == (state % 3 != 0)] or unused
            i = pool[(state//2) % len(pool)]
        else:
            i = unused[0]
        value = read(i)
        if value is None:
            return None
        chosen.append(i)
        unused.remove(i)
        state = (5*state + (i+2)*(value+1) + depth) % 127
        if release is None and state % 7 == 0:
            release = state % 2 == 0
    if release is None:
        release = state % 4 != 0
    return release, sum(i < k for i in chosen), frozenset(chosen)


def clean_stacks(k, n, r, cap, inside, outside, seeds):
    counts = Counter()
    total = 0
    for a, b, seed in product(permutations(inside[r:]), permutations(outside[:-r]), seeds):
        stacks = (iter(a), iter(b))
        total += 1
        result = policy(lambda i: next(stacks[int(i >= k)], None), k, n, cap, seed)
        if result is not None and result[0]:
            counts[result[1]] += 1
    return {s: F(count, total) for s, count in counts.items()}


def exact_label_audit(k, n, r, steps, caps):
    insider, outsider = range(k), range(k, k+n)
    choices = tuple(product(permutations(insider, r), permutations(outsider, r)))
    low = tuple(permutations(range(1, n+1)))
    high = tuple(permutations(range(n+2*r*steps+1, n+2*r*steps+k+1)))
    chains = 0
    tables = defaultdict(Counter)
    independent = defaultdict(Counter)
    edges = Counter()
    for marks, lo, hi in product(product(choices, repeat=steps), low, high):
        chains += 1
        ps = panel_chain(k, n, r, steps, marks, lo, hi)
        for j, (im, om) in enumerate(marks):
            left, right = ps[j:j+2]
            bad = left[:k] + right[k:]
            assert all(len(set(p)) == k+n for p in (left, right, bad))
            assert min(left[:k]) > max(left[k:]) and min(right[:k]) > max(right[k:])
            assert set(im) == {i for i in range(k+n) if bad[i] != right[i]}
            assert set(om) == {i for i in range(k+n) if bad[i] != left[i]}
            top = set(sorted(range(k+n), key=bad.__getitem__, reverse=True)[:k])
            assert set(insider)-top == set(im) and top-set(insider) == set(om)
            mi, mo = frozenset(im), frozenset(om)
            independent[j, "O", left][mo] += 1
            independent[j, "I", right][mi] += 1
            tables[j, tuple(sorted(bad[:k])), tuple(sorted(bad[k:]))][bad] += 1
            edges[j, left, right, bad, mi, mo] += 1
    for (_, side, _), counts in independent.items():
        assert len(counts) == comb(k if side == "I" else n, r)
        assert len(set(counts.values())) == 1
    for counts in tables.values():
        assert len(counts) == factorial(k)*factorial(n) and len(set(counts.values())) == 1

    seeds = range(3)
    identities = 0
    positive_intersections = 0
    for cap in caps:
        rows = splits(k, n, r, cap)
        events = defaultdict(Counter)
        for (j, left, right, bad, mi, mo), frequency in edges.items():
            for seed in seeds:
                for side, panel in (("left", left), ("right", right)):
                    yes, s, _ = policy(panel.__getitem__, k, n, cap, seed)
                    if yes:
                        events[j, side][s] += frequency
                yes, s, ids = policy(bad.__getitem__, k, n, cap, seed)
                if yes and ids.isdisjoint(mo):
                    events[j, "missO"][s] += frequency
                if yes and ids.isdisjoint(mi):
                    events[j, "missI"][s] += frequency
        for j, (s, (x, y)) in product(range(steps), rows.items()):
            assert events[j, "missO"][s] == y * events[j, "left"][s]
            assert events[j, "missI"][s] == x * events[j, "right"][s]
            identities += 2
        for (_, a, b), table in tables.items():
            z = clean_stacks(k, n, r, cap, a, b, seeds)
            hits = Counter()
            for panel, frequency in table.items():
                marked = set(a[:r] + b[-r:])
                for seed in seeds:
                    yes, s, ids = policy(panel.__getitem__, k, n, cap, seed)
                    if yes and all(panel[i] not in marked for i in ids):
                        hits[s] += frequency
            for s, (x, y) in rows.items():
                measured = F(hits[s], len(seeds)*sum(table.values()))
                assert measured == x*y*z.get(s, 0)
                positive_intersections += measured > 0
                identities += 1
    print(f"small k={k} n={n} r={r} L={steps} chains={chains} "
          f"conditional label tables={len(tables)} split identities={identities} "
          f"positive intersections={positive_intersections}")
    return positive_intersections


def adaptive_boundary():
    # If the first insider is marked, switch to an outsider. Otherwise stay inside.
    conditioned = []
    for a, b in product(permutations((10, 30)), permutations((0, 20))):
        panel = a+b
        second = 2 if panel[0] == 10 else 1
        if second == 2:
            conditioned.append(panel[0] != 10 and panel[second] != 20)
    assert len(conditioned) == 2 and not any(conditioned)
    print("adaptive 2+2 example: P(miss both | split 1+1)=0; fixed-split product=1/4")


def envelope(points, limit):
    """Smallest E[v] over distributions with E[x] <= limit, by support enumeration."""
    values = [v for x, v in points if x <= limit]
    for (a, u), (b, v) in combinations(sorted(points), 2):
        if a < limit < b:
            values.append(((b-limit)*u + (limit-a)*v)/(b-a))
    return min(values)


def shorter_chain():
    rows = splits(16, 48, 5, 30)
    schedule = [0, 61, 41, 41, 35, 35, 25, 25, 25, 25, 25, 25, 24, 24, 24, 19, 12]
    unit = 10**6
    bound = unit
    rounded = [bound]
    for cost in schedule:
        eta = F(cost, 40000)
        points = [(x, min(y, eta/x) if x else y) for x, y in rows.values()]
        assert all(0 <= v <= y and x*v <= eta for (x, v), (_, y) in zip(points, rows.values()))
        bound = ceil(unit*(RISK + eta - envelope(points, F(bound, unit))))
        rounded.append(bound)
    assert min(rounded[:-1]) >= 0 and rounded[-1] < 0
    print("new r=5 upper bounds on 10^6 E[x], rounded up:", *rounded)
    print("new r=5 contradiction at L=17, 234 levels")

    single = splits(16, 48, 1, 61)
    assert all(y == F(1, 16) - x/3 for x, y in single.values())
    penalty = max(x*y for x, y in single.values())
    # Combine the edge bounds with weights 1, 3, 9; the two interior terms cancel.
    assert penalty == F(1, 384) and max(x for x, y in single.values()) == F(3, 16)
    weighted = F(1, 16) - penalty - F(1, 13)*F(3, 16)/3
    assert weighted > RISK
    print(f"new r=1 weighted lower={weighted} at L=3, 70 levels")


def small_alphabet_boundary():
    # Among r displaced insiders and r winning outsiders, at least one lies
    # outside the d ambiguous levels if d < 2r. A probe can then flag it directly.
    def risk(k, n, r, s, t):
        x, y = miss(k, r, s), miss(n, r, t)
        return max(x + miss(k, 1, s)*y, miss(n, 1, t)*x + y) - x*y

    k, n, r, d = 3, 3, 2, 3
    keys = set(range(1, k+n+d+1))
    s, t = 2, 1
    sampled = tuple(product(combinations(range(k), s), combinations(range(n), t)))
    worst = 0
    bad = 0
    for inside in combinations(sorted(keys), k):
        for outside in combinations(sorted(keys-set(inside)), n):
            top = set(sorted(inside+outside)[-k:])
            if len(top.intersection(outside)) < r:
                continue
            bad += 1
            passes = 0
            for a, b in sampled:
                mi = min(inside[i] for i in a)
                mo = max(outside[i] for i in b)
                passes += n < mi and mo <= n+d and mo < mi
            worst = max(worst, F(passes, len(sampled)))
    assert worst <= risk(k, n, r, s, t)
    large = risk(16, 48, 5, 8, 22)
    assert large == F(911, 20304) < RISK and F(3, 64) < RISK
    print(f"known alphabet: {bad} small bad score sets, worst risk {worst}; "
          f"recall at most 73 levels, 30 probes, risk <= {large}; "
          f"exact/direction at most 65 levels, 61 probes, risk <= 3/64")


D = 2**24


def row(i, level):
    a = 4*i + (D//128 if i <= 16 else 0)
    d = D//128
    b = (5*(4*level) - 3*a)//4
    rest = D*D - a*a - d*d - b*b
    length = isqrt(rest)
    sign = -1 if i % 2 else 1
    axes = (sign*length, 0) if i <= 16 else (0, sign*length)
    leftover = rest - length*length
    assert 0 <= leftover < 2*D
    digits = []
    for place in range(12):
        leftover, digit = divmod(leftover, 4)
        small = 1 << place
        digits.extend((small*(digit % 2), small*(digit//2), small*(digit//2)))
    assert leftover in (0, 1)
    digits.append(leftover << 12)
    return (0, a, d, b, *axes, *digits)


def f32(x):
    return unpack(">f", pack(">f", x))[0]


def interval_norm_lower(box):
    return sum(max(0, lo, -hi)**2 for lo, hi in box)


def interval_dot_upper(box, other):
    lo = hi = 0
    for (a, b), (c, d) in zip(box, other, strict=True):
        products = (a*c, a*d, b*c, b*d)
        lo += min(products)
        hi += max(products)
    return max(abs(lo), abs(hi))


def scaled_box(bounds, coefficient):
    return [(min(coefficient*a, coefficient*b), max(coefficient*a, coefficient*b)) for a, b in bounds]


def gradient_audit():
    row_boxes = []
    coords = set()
    heads = []
    for i in range(1, 65):
        lo = hi = None
        for level in range(1, 1065):
            g = row(i, level)
            assert len(g) == 43 and sum(a*a for a in g) == D*D
            assert 3*g[1] + 4*g[3] == 5*4*level
            assert ((D - abs(g[4] or g[5]))**2 + sum(a*a for a in g[6:]))*2000**2 < D*D
            if lo is None:
                lo, hi = list(g), list(g)
            else:
                for j, value in enumerate(g):
                    if value < lo[j]:
                        lo[j] = value
                    if value > hi[j]:
                        hi[j] = value
            coords.update(g)
        row_boxes.append(list(zip(lo, hi, strict=True)))
        heads.append(F(g[1]*g[1], g[1]*g[1] + g[2]*g[2]))
    assert len(set(heads)) == 64 and min(heads[:16]) > max(heads[16:])
    coords.update(4*j for j in range(1, 1065))
    for value in coords:
        for factor in (1, 2, -1):
            assert F.from_float(f32(factor*value/D)) == F(factor*value, D)
    print(f"68096 exact rows, dimension 43, 64 strictly ranked heads; "
          f"{len(coords)} coordinate/key numerators checked in binary32")

    for name, c_in, c_out in (("raw", 1, 0), ("centered", 3, -1)):
        contributions = [scaled_box(box, c_in if i < 16 else c_out) for i, box in enumerate(row_boxes)]
        swapped = [scaled_box(box, c_out if i < 16 else c_in) for i, box in enumerate(row_boxes)]
        base = [(sum(a for a, b in col), sum(b for a, b in col)) for col in zip(*contributions, strict=True)]
        base_norm = interval_norm_lower(base)
        worst = F(0)
        for i, j in product(range(16), range(16, 64)):
            changed = [tuple(b[d]-old_i[d]-old_j[d]+new_i[d]+new_j[d] for d in (0, 1))
                       for b, old_i, old_j, new_i, new_j in
                       zip(base, contributions[i], contributions[j], swapped[i], swapped[j], strict=True)]
            assert all(lo <= hi for lo, hi in changed)
            norm = interval_norm_lower(changed)
            assert base_norm > 0 and norm > 0
            cosine_squared = F(interval_dot_upper(base, changed)**2, base_norm*norm)
            worst = max(worst, cosine_squared)
        assert worst < F(16, 25)
        scale_squared = worst * 10**12
        truncated = isqrt(scale_squared.numerator // scale_squared.denominator)
        up = truncated + (truncated**2 < scale_squared)
        print(f"{name}: 768 exchanges over all independent row levels, |cosine| <= 0.{up:06}")

    g = [z/D for z in row(1, 1)]
    words = []
    for order in (g, reversed(g)):
        squared = 0
        for z in order:
            squared = f32(squared + f32(z*z))
        dot = f32(f32(0.75*g[1]) + g[3])
        score = f32(dot / f32(1.25*f32(sqrt(squared))))
        words.append((pack(">f", squared).hex(), pack(">f", score).hex()))
    assert words == [("3f7fffff", "34800001"), ("3f800000", "34800000")]
    print(f"row 1, level 1 (norm squared, score) binary32 forward={words[0]} reverse={words[1]}")


if __name__ == "__main__":
    assert __debug__
    original_caps()
    assert exact_label_audit(2, 3, 1, 2, (2, 3, 4)) > 0
    assert exact_label_audit(2, 3, 2, 2, (1, 2, 3)) > 0
    adaptive_boundary()
    shorter_chain()
    small_alphabet_boundary()
    gradient_audit()
