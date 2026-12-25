"""Independent exact checks for signed-forest.md. Run with Python 3.11."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def subsets(values, limit=None):
    values = sorted(values)
    if limit is None:
        limit = len(values)
    for size in range(limit + 1):
        for subset in combinations(values, size):
            yield frozenset(subset)


def add(entries):
    gain, ok = 0, True
    for pair in entries:
        if pair is None:
            return None
        gain += pair[0]
        ok = ok and pair[1]
    return gain, ok


# Diagonal tables store a pair (axis, energy) for each observed slot.
# The reference search enumerates every rank and coordinate subspace.
# Noncoordinate maximizers are handled by taking the union of possible
# visible slots over all the maximizing coordinate subspaces. See review.md.
def all_ranks(k, first, dimension, row):
    second = row.keys() - first
    spaces = defaultdict(list)
    for axes in subsets(range(dimension), min(k, dimension)):
        seen = {c for c, (j, weight) in row.items() if weight and j in axes}
        gain2 = sum(row[c][1] for c in second & seen)
        spaces[gain2].append((len(axes), seen))
    best = spaces[max(spaces)]
    answers = {}
    for active in subsets(row):
        by_rank = defaultdict(list)
        for rank, seen in best:
            if not seen & (second - active):
                by_rank[rank].append(seen)
        candidates = []
        for rank, choices in by_rank.items():
            if rank == k and not (active & second) <= set().union(*choices):
                continue
            gains = [sum(row[c][1] for c in seen & active & first) for seen in choices]
            value = max(gains)
            visible = set().union(*(seen for seen, g in zip(choices, gains, strict=True)
                                    if g == value))
            candidates.append((value, rank < k or active <= visible))
        answers[active] = max(candidates, default=None)
    return answers


def full_search(k, first, classes, small):
    tables = [(frozenset(row), all_ranks(k, first, d, row)) for d, row in classes]
    slots = set(small).union(*(s for s, _ in tables))
    opts = []
    for active in subsets(slots):
        if any(small[c] for c in small.keys() - first - active):
            continue
        bonus = sum(small[c] for c in small.keys() & active & first)
        entry = add([table[active & s] for s, table in tables] + [(bonus, True)])
        if entry is not None:
            opts.append(entry)
    return max(opts, default=None)


# Independent implementation of the optimized procedure for this family.
# Sort axes by (second energy, active first energy) in descending order.
def ordered_axes(k, first, dimension, row, active, free):
    scores = [[0, 0] for _ in range(dimension)]
    allowed = set(range(dimension))
    for c, (axis, weight) in row.items():
        if c not in first:
            scores[axis][0] += weight
            if weight and c not in active and c not in free:
                allowed.discard(axis)
        elif c in active or c in free:
            scores[axis][1] += weight
    target = sum(sorted((s[0] for s in scores), reverse=True)[:k])
    order = sorted(allowed, key=lambda j: scores[j], reverse=True)
    options = []
    for rank in (min(dimension, k - 1), k):
        if len(order) < rank or sum(scores[j][0] for j in order[:rank]) != target:
            continue
        value = sum(scores[j][1] for j in order[:rank])
        if rank < k:
            options.append((value, True))
            continue
        cutoff = scores[order[k - 1]]

        def possible(c, stages):
            j, weight = row[c]
            return weight and j in allowed and scores[j][:stages] >= cutoff[:stages]

        if all(possible(c, 1) for c in active - first):
            options.append((value, all(possible(c, 2) for c in active)))
    return max(options, default=None)


def messages(k, first, classes, small):
    neighbors = defaultdict(set)
    for i, (_, row) in enumerate(classes):
        for c in row:
            neighbors[c].add(i)
    forced = {c for c in small if small[c]}
    free = {c for c, group in neighbors.items() if len(group) == 1} - forced
    shared = neighbors.keys() - free - forced
    visited = set()
    calls = 0

    def fold(i, parent=None):
        nonlocal calls
        assert i not in visited
        visited.add(i)
        dimension, row = classes[i]
        keys = row.keys() & shared
        children = {}
        for c in sorted(keys - {parent}):
            below = [fold(j, c) for j in sorted(neighbors[c] - {i})]
            children[c] = [add(t[bit] for t in below) for bit in (False, True)]
        best = [None, None]
        for chosen in subsets(keys):
            calls += 1
            active = (forced & row.keys()) | chosen
            local = ordered_axes(k, first, dimension, row, active, free)
            option = add([local] + [msg[c in chosen] for c, msg in children.items()])
            bit = parent in chosen
            if option is not None and (best[bit] is None or option > best[bit]):
                best[bit] = option
        return best

    roots = [fold(i)[0] for i in range(len(classes)) if i not in visited]
    assert calls == sum(2 ** len(row.keys() & shared) for _, row in classes)
    return add(roots + [(sum(small[c] for c in forced & first), True)])


def compare(k, first, classes, small):
    exact = full_search(k, first, classes, small)
    assert messages(k, first, classes, small) == exact
    if exact is None:
        return None
    energy = sum(small[c] for c in first & small.keys())
    energy += sum(row[c][1] for _, row in classes for c in first & row.keys())
    return energy - exact[0], exact[1]


def count(results):
    counts = Counter(None if result is None else result[1] for result in results)
    return counts[True], counts[False], counts[None]


def original_instances():
    for j, a, b, c, h, t in product(range(3), [1, 3], *([range(2)] * 4)):
        classes = [
            (3, dict(a=(1, a), c=(2, 1), b=(1, j), h=(0, 4), i=(2, 1))),
            (3, dict(c=(2, c), d=(1, 1), r=(0, 1))),
            (3, dict(e=(1, 1), f=(2, 1), b=(1, b))),
        ]
        yield classes, dict(i=h, c=t)


def diagonal_checks():
    original, reverse = [], []
    for classes, small in original_instances():
        original.append(compare(2, set("acdef"), classes, small))
        reverse.append(compare(2, set("bhir"), classes, small))
    assert count(original) == (29, 35, 32)
    print("96 original diagonal cases, attained / approached / infeasible", count(original))
    print("96 with tasks exchanged, same categories", count(reverse))

    rng = Random(40977)
    more = []
    for k, r, step in product(range(1, 4), range(1, 6), range(8)):
        pattern = ("ABab", "ACcd", "ADef" if step % 2 else "DEae")
        classes = []
        for i, names in enumerate(pattern):
            d = (r + 2*i - 1) % 5 + 1
            row = {c: (rng.randrange(d), rng.choice((0, 1, 1, 2))) for c in names}
            classes.append((d, row))
        slots = sorted(set("".join(pattern)))
        small = {} if k == 1 else {c: rng.randrange(2) for c in rng.sample(slots, 3)}
        first = {c for c in slots if c.isupper()}
        more.append(compare(k, first, classes, small))
    print("120 mixed dimensions, k = 1..3, r = 1..5, same categories", count(more))

    # k=1 makes the kernel mode a zero-dimensional space.
    rows = [(1, dict(A=(0, 1), b=(0, 1))), (1, dict(C=(0, 1), b=(0, 0)))]
    assert compare(1, set("AC"), rows, {}) == (1, True)
    assert compare(1, {"b"}, rows, {}) == (0, False)
    rows[1][1]["d"] = (0, 1)
    assert compare(1, set("AC"), rows, {}) is None
    assert compare(1, set("bd"), rows, {}) == (0, False)
    assert compare(3, set("AC"), [], dict(A=1, C=0, b=4)) == (0, True)
    print("rank-zero kernel jump, swapped nonattainment, infeasibility and empty forest checked")


def strict_threshold():
    pairs = ["Ab", "Cb", "Af"]
    targets = [(1, 1), (1, 0), (0, 1)]
    encoders = [{}, {}]
    for i, (pair, means) in enumerate(zip(pairs, targets, strict=True), 1):
        for j, (c, mean) in enumerate(zip(pair, means, strict=True)):
            observation = F(mean, i)
            assert encoders[j].setdefault(observation, c) == c and i*observation == mean

    def loss(u, v, masses):
        return tuple(sum(p * (w*v[pair[j]] - mean[j])**2
                         for w, pair, mean, p in zip(u, pairs, targets, masses, strict=True))
                     for j in range(2))

    for a, b in [(F(1, 4), F(1, 4)), (F(1, 3), F(1, 5))]:
        masses = (1 - a - b, a, b)
        classes = [(1, {c: (0, mass*q*q) for c, q in zip(pair, means, strict=True)})
                   for pair, means, mass in zip(pairs, targets, masses, strict=True)]
        assert compare(1, set("AC"), classes, {}) == (a, False)
        assert compare(1, set("bf"), classes, {}) == (b, False)
        for denominator in (2, 3, 7, 13, 29):
            t = F(1, denominator)
            v = dict(A=1, C=1/t, b=1, f=1/t)
            assert loss([1, 0, t], v, masses) == (a + b*t*t, 0)
            assert loss([1, t, t], v, masses) == (b*t*t, a*t*t)
            assert loss([1, t, 0], v, masses) == (0, b + a*t*t)
        print(f"three scalar rows, unattained jump {a} and strict zero-price threshold {b}")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def repeated_rows():
    # Two classes of two scalar output rows each. The first private word
    # has two columns. Both rows of the second class need a zero on b.
    x = [(1, 2), (2, 1), (1, 0), (0, 1)]
    masses = (F(1, 8), F(3, 8), F(1, 4), F(1, 4))
    noise = F(1, 7)
    z = ((-1, 0), (0, 1))
    draws = []
    for i, mass in enumerate(masses):
        for delta in (-noise, noise):
            if i < 2:
                y = ((1 + delta, 0), (0, 1 + delta))
                draws.append((i, mass/6, y, (F(-1, 3), F(2, 3)), "a", "b"))
                draws.append((i, mass/3, y, (F(2, 3), F(-1, 3)), "a", "c"))
            else:
                draws.append((i, mass/2, z, (delta, 0), "z", "b"))
    assert sum(p for _, p, *_ in draws) == 1
    encoders = [{}, {}, {}]
    for i, _, y1, y2, a, b in draws:
        for encoder, observation, index in zip(encoders, (x[i], y1, y2), (i, a, b), strict=True):
            assert encoder.setdefault(observation, index) == index
    assert [len(set(e.values())) for e in encoders] == [4, 2, 2]

    def losses(t):
        s = t or F(1)
        u = [(1/s, 0), (0, 1), (int(bool(t)), 0), (0, 1)]
        v1 = dict(a=((s, 2), (2*s, 1)), z=z)
        v2 = dict(b=(s, 0), c=(0, 1))
        d1 = d2 = 0
        for i, mass, y1, y2, a, b in draws:
            for src, book in zip(y1, v1[a], strict=True):
                d1 += mass * (dot(x[i], src) - dot(u[i], book))**2
            d2 += mass * (dot(x[i], y2) - dot(u[i], v2[b]))**2
        return d1, d2

    r1, r2 = 5*noise**2/2, noise**2/4
    assert losses(0) == (r1 + F(1, 4), r2)
    for denominator in (2, 3, 8, 17, 64):
        t = F(1, denominator)
        assert losses(t) == (r1, r2 + t*t/4)
    print(f"four shared indices, two-column first words, residuals {r1}, {r2}, jump 1/4")


def limiting_price():
    # A single cell with equally probable X=e_1,e_2 and no transmitted bits.
    # The columns store the two possible scalar Y_t values for each task.
    y = [(2, 0), (F(6, 5), F(8, 5))]
    for j in range(17):
        w = (12, j)
        n = dot(w, w)
        words = [F(dot(w, col), 2*n) for col in y]
        losses = [sum((v*w[i] - (col[a] if a == i else 0))**2
                      for a, i in product(range(2), repeat=2)) / 2
                  for col, v in zip(y, words, strict=True)]
        assert losses == [2 - n*v*v for v in words]
        if j == 16:
            assert losses == [F(41, 25), 1]
            assert dot((-j, 12), y[1]) == 0 and dot((-j, 12), y[0]) != 0
            continue
        price = F(25*12*j, (48 - 3*j)*(36 + 4*j))
        eigenvalue = 2 - losses[0] + price*(2 - losses[1])
        for i in range(2):
            image = (y[0][i]*words[0] + price*y[1][i]*words[1]) * n / 2
            assert image == eigenvalue*w[i]
        assert 2*eigenvalue >= 1 + price
    print("nonparallel means, 16 exact price certificates and the endpoint with no finite price")


if __name__ == "__main__":
    diagonal_checks()
    strict_threshold()
    repeated_rows()
    limiting_price()
