"""Exact small proxies for noisy grid dictionaries. Run python3 -B on this file.

At these sizes the proof would scan the full list. Force one panel split
with a nearly uniform translate list, evaluate nomination sets directly,
replace graph verification by full distances, and inject marking errors.
No asymptotic sampler, disperser or arithmetic timing is tested here.
"""
from collections import Counter
from random import Random

assert __debug__
rng = Random(624837)
stats = Counter()


def perm(n):
    return rng.sample(range(n), n)


def sign():
    return rng.choice((-1, 1))


def factor(t):
    a, b = perm(t), perm(t)
    u, v = [sign() for _ in a], [sign() for _ in b]
    switch = t >= 16 and sign() == 1
    H = [[u[i]*v[j]*(-1)**((x & y).bit_count()+int(switch and x < 4 and y % 4 == 0))
          for j, y in enumerate(b)] for i, x in enumerate(a)]
    assert all(sum(x*y for x, y in zip(h, k)) == t*int(i == j)
               for i, h in enumerate(H) for j, k in enumerate(H))
    return H


def exercise(t, errors, ordered):
    d = t*t
    P, Q = [factor(t) for _ in range(t)], [factor(t) for _ in range(t)]
    cols = [divmod(j, t) for j in (range(d) if ordered else perm(d))]
    rows = [divmod(i, t) for i in perm(d)]
    T = [p for p in rows if p[0] == 0][:t-errors]
    T += [next(p for p in rows if p[0] == y) for y in range(1, errors+1)]
    if not ordered:
        rng.shuffle(T)
    rs, cs = {p: sign() for p in rows}, [sign() for _ in cols]

    def entry(p, j):
        y, a = p
        b, v = cols[j]
        return rs[p]*cs[j]*P[y][a][b]*Q[b][y][v]

    words = [sum((entry(p, j) < 0) << i for i, p in enumerate(T)) for j in range(d)]

    def same(j, k):
        h = (words[j] ^ words[k]).bit_count()
        ok = min(h, t-h) <= errors
        assert ok == (cols[j][0] == cols[k][0])
        return ok

    # Each center represents 64 copies of the full group of shifts and an
    # extra zero shift. Use multiplicities instead of materializing this.
    H = t//2
    total = H*(64*t+1)
    rho_den = 32*t  # Conservative discrepancy tolerance for either regime.
    threshold_num = 32*errors+1

    def dictionary(reps):
        D = []
        for j in reps:
            if not any(same(j, k) for k in D):
                D.append(j)
        pairs = [words[j] ^ words[k] for i, j in enumerate(D) for k in D[:i]]
        centers = perm(t)
        first, second = 0, 0

        def potential(a, b):
            z = [2*((x & a).bit_count() - (x & b).bit_count()) for x in pairs]
            return sum(24+12*y*y+y**4 for y in z)

        for i in range(0, t, 4):
            u, v = [sum(1 << j for j in centers[k:k+2]) for k in (i, i+2)]
            if potential(first | v, second | u) < potential(first | u, second | v):
                u, v = v, u
            first, second = first | u, second | v
        assert first ^ second == (1 << t)-1
        for panel in (first, second):
            for x in pairs:
                changes = 64*H*x.bit_count()+(x & panel).bit_count()
                assert abs(2*(t*changes-total*x.bit_count()))*rho_den <= t*total
        stats["dictionaries"] += 1
        return D, (first, second)

    def select_panel(panels, load):
        panel = min(panels, key=lambda a: sum(1 << load[i] for i in range(t) if (a >> i) & 1))
        for i in range(t):
            load[i] += (panel >> i) & 1
        assert max(load) <= 3*H
        return panel

    def verified(j, D, panel):
        nominated = []
        for k in D:
            x = words[j] ^ words[k]
            h = 64*H*x.bit_count()+(x & panel).bit_count()
            if min(h, total-h)*rho_den <= threshold_num*total:
                nominated.append(k)
        assert len(nominated) * (t-4*errors) <= 4*t
        stats["nominations"] += len(nominated)
        matches = [k for k in nominated if same(j, k)]
        assert matches == [k for k in D if same(j, k)]
        return matches

    loads = {m: [0]*t for m in (1 << j for j in range(t.bit_length()))}
    cache, chosen = {}, []
    initial, charge = 0, 0
    for i in range(t):
        active = []
        for m in loads:
            if not i & m:
                continue
            start = i - i % (2*m)
            if (start, m) not in cache:
                cache[start, m] = dictionary(chosen[start:start+m])
            D, panels = cache[start, m]
            active.append((D, select_panel(panels, loads[m])))
        C = list(range(i*t, (i+1)*t))
        old = {cols[j][0] for j in chosen}
        initial += sum(cols[j][0] in old for j in C)
        while len(C) > 1:
            n = len(C)
            flags = [any(verified(j, D, A) for D, A in active) for j in C]
            assert flags == [cols[j][0] in old for j in C]
            if rng.randrange(10) == 0:
                u = rng.randrange(n)
                flags[u] = not flags[u]
                stats["injected errors"] += 1
                charge += t//n
            h = n//2
            C = C[:h] if sum(flags[:h]) <= sum(flags[h:]) else C[h:]
        chosen.append(C[0])

    D, panels = dictionary(chosen)
    m = len(D)
    assert (t-m)*t <= initial+charge and initial <= m*t
    assert m >= t//2
    stats["representatives"] += m
    lists, load = {k: [] for k in D}, [0]*t
    for i in range(t):
        A = select_panel(panels, load)
        for j in range(i*t, (i+1)*t):
            for k in verified(j, D, A):
                lists[k].append(j)
    assert all(len(S) == t for S in lists.values())

    # Exercise robust count reduction with deliberately spoiled candidates
    # and the maximum permitted integer number of unreliable estimates.
    for k in D[:len(D)//2]:
        lists[k] = lists[k][:t//4]
    while len(D) > 1:
        b = (len(D)-1)//8
        estimates = {k: len(lists[k]) for k in D}
        for k in sorted(D, key=estimates.get)[:b]:
            estimates[k] = t+1
            stats["inflated estimates"] += 1
        D = sorted(D, key=estimates.get, reverse=True)[:len(D)//2]
        assert 2*sum(len(lists[k]) >= 3*t//4 for k in D) >= len(D)
    pure = [j for j in lists[D[0]] if same(j, D[0])]
    assert len(pure) > t//2
    stats["majorities"] += 1


for t in (8, 16, 32):
    for errors in sorted({t//8, t//4-1}):
        for trial in range(6):
            exercise(t, errors, trial == 0)
print(dict(sorted(stats.items())))
