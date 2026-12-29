"""Run python3 -B artifacts/hs-transcripts/stopping_check.py.

Finite fixtures for stopping.md and sensitivity.md. Selection approximates
the exact-real model with binary64. A separate rational check covers every
free-entry completion of the transcript for the actual input numbers.
"""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from math import ceil, exp, fsum, hypot, log, log1p, sqrt


def logcosh(t):
    return abs(t) + log1p(exp(-2 * abs(t))) - log(2)


def forecast(weights, k, tilt, threshold):
    """Log suffix products keep individual cosh factors from overflowing."""
    suffix = [0.] * (k + 1)
    suffix[k] = log(2) - tilt * threshold
    for j in reversed(range(k)):
        suffix[j] = suffix[j + 1] + logcosh(tilt * weights[j])
    return lambda j, c: exp(suffix[j] + logcosh(tilt * c))


def profile(w, limit, mode):
    """One normalized support. j counts signed coordinates of this member."""
    n = len(w)
    tail = [0.] * (n + 1)
    for j in reversed(range(n)):
        tail[j] = tail[j + 1] + w[j]
    feasible = forecast(w, n, limit, limit)

    if mode == "general":
        blocks = []
        k = 0
        while k < n:
            end = min(n, max(1, 2 * k))
            margin = limit - tail[k]
            reserve = None
            if margin > 0 and k:
                tilt = margin / fsum(t*t for t in w[:k])
                candidate = forecast(w, k, tilt, margin)
                if candidate(0, 0) < 1:
                    reserve = candidate
            blocks.append((k, end, reserve))
            k = end

        def cost(j, c, before):
            # Prepaid remainder plus outstanding reserves. At a checkpoint
            # compare signs before replacing its reserve by a prepayment.
            return fsum(max(0, end - j) if k < j or (k == j and not before)
                        else (end - k) * (reserve(j, c) if reserve else 1)
                        for k, end, reserve in blocks)

        stops = {end for _, end, _ in blocks}
        budget = cost(0, 0, False)
    elif mode == "equal":
        assert min(w) == max(w)
        h = ceil((n - limit * sqrt(n)) / 2)

        def cost(j, c, before):
            plus = (j + round(c / w[0])) // 2
            return 2 * (max(0, h - plus) + max(0, h - (j - plus)))

        stops = range(1, n + 1)
        budget = 4 * h
    else:
        k = n.bit_length() - 1
        assert mode == "dense" and n == 2**k and k > 0
        assert min(w[:k]) == max(w[:k]) and 0 < tail[0] - limit < 2*w[0]
        g = [0.] * (k + 1)
        g[k] = n - k
        for j in reversed(range(1, k)):
            g[j] = 1 + g[j + 1] / 2
        g[0] = 1 + g[1]
        assert g[0] < 5

        def cost(j, c, before):
            if j > k:
                return n - j
            return g[j] if abs(c) + tail[j] > limit else 0

        stops = {*range(1, k + 1), n}
        budget = 5

    def score(j, c, scale, before=False):
        if not before and j in stops and abs(c) + tail[j] <= limit:
            return None
        assert before or j < n
        return feasible(j, c) + cost(j, c, before) / scale

    return budget, score


def select(bank, read, mode="general", order=None):
    """Probe read(row, column) only for live pairs. Share replies across members."""
    m, d = len(bank), len(bank[0])
    order = list(range(d) if order is None else order)
    assert len(order) == d and set(order) == set(range(d))
    limit = sqrt(2 * log(4 * m * d))
    users = [[] for _ in range(d)]
    budget = 0
    for x in bank:
        assert len(x) == d
        support = [q for q in order if x[q]]
        norm = hypot(*x)
        u = [x[q] / norm for q in support]
        if fsum(map(abs, u)) <= limit:
            continue
        if mode == "dense":
            assert m == 1 and len(u) == d
        allowance, score = profile(list(map(abs, u)), limit, mode)
        budget += d * allowance
        live = [(p, 0.) for p in range(d)]
        for j, q in enumerate(support, 1):
            users[q].append((live, score, j, u[j - 1]))

    scale = 4 * budget
    signs, replies, charged = [1] * d, {}, 0
    for q in order:
        updates = []
        for live, score, j, u in users[q]:
            for p, c in live:
                if (p, q) not in replies:
                    replies[p, q] = read(p, q)
                    assert replies[p, q] in (-1, 1)
                delta = replies[p, q] * u
                plus = score(j, c + delta, scale, True)
                minus = score(j, c - delta, scale, True)
                old = score(j - 1, c, scale)
                assert (plus + minus)/2 + 1/scale <= old + 1e-12
                updates.append((plus - minus, live, p, score, j, c, delta))
            live.clear()
        # On a tie take +1. Only the changed pairs enter this comparison.
        if fsum(change[0] for change in updates) > 0:
            signs[q] = -1
        charged += len(updates)
        for _, live, p, score, j, c, delta in updates:
            c += signs[q] * delta
            after = score(j, c, scale)
            if after is not None:
                assert after <= score(j, c, scale, True) + 1e-12
                live.append((p, c))
    assert len(replies) <= charged <= 3 * budget
    return signs, replies, charged, budget


def certify(bank, signs, replies):
    """Exact squared inequalities using a lower bound from correctly rounded ln."""
    d = len(signs)
    assert set(signs) <= {-1, 1}
    lower = 2 * Fraction(Decimal(4 * len(bank) * d).ln().next_minus())
    for x in bank:
        v = [Fraction(t)*s for t, s in zip(x, signs, strict=True)]
        cap = lower * sum(t*t for t in v)
        fixed, free = [0] * d, [sum(map(abs, v))] * d
        for (p, q), a in replies.items():
            fixed[p] += a * v[q]
            free[p] -= abs(v[q])
        assert all((abs(c) + r)**2 <= cap for c, r in zip(fixed, free))


def walsh(p, q):
    return (-1)**((p & q).bit_count() % 2)


def run(label, bank, mode, read=walsh, order=None):
    signs, replies, charged, budget = select(bank, read, mode, order)
    certify(bank, signs, replies)
    print(f"{label}  probes={len(replies)}  charges={charged}  budget={budget:.6f}")
    return replies


def check_profiles():
    assert not run("zero", [[0], [1]], "general")
    d = 64
    n = int(2 * log(4*d)) + 1
    assert not run("below", [[1]*(n-1) + [0]*(d-n+1)], "equal")
    sparse = [[1]*n + [0]*(d-n)]
    replies = run("sparse", sparse, "equal")
    assert 2*d <= len(replies) <= 12*d
    for p in range(d):
        observed = [q for q in range(d) if (p, q) in replies]
        assert observed == list(range(len(observed))) and len(observed) <= n
    halves = [[(-1)**q if q//32 == b else 0 for q in range(d)] for b in (0, 1)]
    replies = run("disjoint", halves, "equal")
    h = ceil((32 - sqrt(2 * log(8*d)*32))/2)
    assert 4*d*h <= len(replies) <= 24*d*h
    bank = [[(1 + q % 3)*(-1)**q if q < 33 else 0 for q in range(d)],
            [q % 7 - 3 for q in range(d)], [0]*d]
    run("overlap", bank, "general", lambda p, q: walsh(p, q*q % d), reversed(range(d)))

    # All partial observations on the first active width at d=8.
    for seen in product((-1, 0, 1), repeat=7):
        worst = max(abs(sum(seen) + sum(rest))
                    for rest in product((-1, 1), repeat=seen.count(0)))
        assert (worst**2 <= 14 * log(32)) == (1 in seen and -1 in seen)
    print("sparse partial rows", 3**7)


def matching_leaf(d, head, tail, x, read):
    replies = {}
    survivors = []
    for p in range(d):
        for q in head:
            replies[p, q] = read(p, q)
            if replies[p, q] != replies[p, head[0]]:
                break
        else:
            survivors.append(p)
    assert survivors == [0, d-1]
    signs, sums = [1]*d, {-1: 0., 1: 0.}
    for q in tail:
        a = replies[0, q] = read(0, q)
        b = replies[d-1, q] = read(d-1, q)
        signs[q] = -a if sums[a*b] > 0 else a
        sums[a*b] += a * signs[q] * x[q]
    assert len(replies) == 5*d - 4 - 2*len(head)
    assert all(a == walsh(p, q) for (p, q), a in replies.items())
    certify([x], signs, replies)
    return replies


def block_entry(p, q, n, private):
    a, y = divmod(p, 2*n)
    b, l = divmod(q, 2*n)
    u, z = (y ^ (y >> 1)) & 1, y >> 1
    v, j = l & 1, (l >> 1) ^ (l & 1)
    if b not in private:
        return walsh(a, b) * walsh(y, l)
    inner = (-1)**v * private[b][z][j] if u else walsh(z, j)
    return walsh(a, b) * inner


def check_layout():
    # All order-two Hadamards independently in each of four private blocks.
    # These finite checks do not impose the asymptotic size condition on g.
    d, n = 32, 2
    k = d.bit_length() - 1
    head = [1 << i for i in range(k)]
    tail = [q for q in range(d) if q.bit_count() != 1]
    blocks = [b for b in range(d//(2*n)) if b.bit_count() > 1]
    assert all(q//(2*n) not in blocks for q in head)
    w = [1 + (q//4 in blocks and q%4 == 0)/n for q in range(d)]
    limit = sqrt(2*log(4*d))
    for label, weights in [("uniform", [1]*d), ("two-level", w)]:
        a0 = (limit - sqrt(k) + 1/sqrt(k)) / sum(weights[q] for q in tail)
        x = [1/sqrt(k) if q in head else a0*weights[q] for q in range(d)]
        assert sum(x) > limit*hypot(*x)
        replies = run(label, [x], "dense", walsh, head + tail)
        assert sum(q.bit_count() != 1 for _, q in replies) == 2*len(tail)
    # The all-positive table forces a change of sign on the second column.
    aligned = run("aligned", [x], "dense", lambda p, q: 1, head + tail)
    assert len(aligned) == 2*d
    tau = matching_leaf(d, head, tail, x, walsh)
    rows = list(product((-1, 1), repeat=n))
    tables = [(r, s) for r, s in product(rows, repeat=2)
              if sum(a*b for a, b in zip(r, s)) == 0]
    assert len(tables) == 8 and len(blocks) == 4
    for choices in product(tables, repeat=len(blocks)):
        private = dict(zip(blocks, choices))
        assert all(block_entry(p, q, n, private) == a for (p, q), a in tau.items())
    # Check the full changed table independently by Hamming distances.
    changed = dict(zip(blocks, tables[:4]))

    def read(p, q):
        return block_entry(p, q, n, changed)

    words = [sum((read(p, q) < 0) << q for q in range(d)) for p in range(d)]
    assert all((words[p] ^ words[r]).bit_count() == d//2 for p in range(d) for r in range(p))
    assert any(read(p, q) != walsh(p, q) for p, q in product(range(d), repeat=2))
    assert matching_leaf(d, head, tail, x, read) == tau
    run("changed", [x], "dense", read, head + tail)
    print("Walsh leaf", len(tau), "replies preserved by", len(tables)**len(blocks), "tables")
    return tables


def check_spacing(tables):
    # Raw responses in units of 1/n for block b=3 and outer row zero.
    n = 2
    count = 0
    for mask in product((-1, 1), repeat=2*n):
        plus, minus = mask[::2], mask[3::-2]  # inverse dual coordinates
        for support in product((0, 1), repeat=n):
            for z in range(n):
                p = 2*z + (1 ^ (z & 1))
                values = []
                for table in tables:
                    target = sum(t*a*s for t, a, s in zip(table[z], plus, support))
                    base = sum(t*(a-b) for t, a, b in zip(table[z], plus, minus))
                    raw = sum(mask[l] * block_entry(p, 12+l, n, {3: table})
                              * (n + (l%2 == 0)*support[l//2]) for l in range(2*n))
                    assert raw == n * base + target
                    if plus == minus and not any(support):
                        assert raw == 0
                    values.append((target, raw))
                for (a, r), (b, s) in product(values, repeat=2):
                    if a != b:
                        assert abs(r - s) >= 2
                        count += 1
    assert count == 3328
    print("separated responses", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_profiles()
    check_spacing(check_layout())
