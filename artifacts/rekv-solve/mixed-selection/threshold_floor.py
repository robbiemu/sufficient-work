"""An all-budget lower floor for the per-page threshold at exact box centroids."""

import itertools
import json
import math
import random
from fractions import Fraction
from hashlib import sha256


def floor_path(n, cap, opened, suffix):
    """All per-head planes use identical per-head units. Scores have units of value."""
    heads = range(len(n))
    pages = range(len(n[0]))
    assert all(
        cap[h][i] >= opened[h][i] > 0 and n[h][i] >= 0 for h in heads for i in pages
    )
    assert all(v >= 0 for v in suffix)
    totals = [sum(cap[h]) + suffix[h] for h in heads]
    keys = [sorted(pages, key=lambda i: (n[h][i], -i)) for h in heads]
    live = set(pages)
    while live:
        best = None
        for h in heads:
            while keys[h][-1] not in live:
                keys[h].pop()
            i = keys[h][-1]
            key = (Fraction(n[h][i], totals[h]), -i)
            if best is None or key > best:
                best = key
        score, neg_id = best
        i = -neg_id
        yield i, score
        live.remove(i)
        for h in heads:
            totals[h] -= cap[h][i] - opened[h][i]


def verify():
    rng = random.Random(261128171)
    cases = budgets = 0
    for _ in range(100):
        P, H = rng.randrange(1, 9), rng.randrange(1, 5)

        def sample(limit, H=H, P=P):
            return [[rng.randrange(1, limit) for _ in range(P)] for _ in range(H)]

        cap, n = sample(100), sample(50)
        opened = [[rng.randrange(1, v + 1) for v in row] for row in cap]
        price = [rng.randrange(1, 4) for _ in range(P)]
        x = n, cap, opened, [1] * H
        best = [None] * sum(price)
        for mask in itertools.product([False, True], repeat=P):
            if all(mask):
                continue
            cost = sum(v for v, j in zip(price, mask) if j)
            bound = max(
                Fraction(
                    max(n[h][i] for i in range(P) if not mask[i]),
                    1 + sum((opened if mask[i] else cap)[h][i] for i in range(P)),
                )
                for h in range(H)
            )
            if best[cost] is None or best[cost] > bound:
                best[cost] = bound
            cases += 1
        path = list(floor_path(*x))
        costs = list(itertools.accumulate(price[p] for p, _ in path))
        for b in range(sum(price)):
            f = min(s for (p, s), spent in zip(path, [0] + costs) if spent <= b)
            assert f == min(v for v in best[: b + 1] if v is not None)
            budgets += 1
    return {"exhaustive_proper_sets": cases, "additive_budgets": budgets}


def lower_float(r):
    f = float(r)
    if Fraction(f) > r:
        f = math.nextafter(f, -math.inf)
    assert Fraction(f) <= r
    return f


def ints(arrays):
    # Convert nonnegative binary64 dyadics to a common integer unit.
    ds = [[float(x).as_integer_ratio() for x in a] for a in arrays]
    unit = max(d for a in ds for p, d in a)
    assert all(p >= 0 and unit % d == 0 for a in ds for p, d in a)
    return [[p * (unit // d) for p, d in a] for a in ds], unit


def measure(n, cap, opened, suffix, vmax):
    path = list(floor_path(n, cap, opened, suffix))
    alpha, at = min((score, j) for j, (_, score) in enumerate(path))

    def forced(tau):
        return next((j for j, (_, score) in enumerate(path) if score <= tau), len(path))

    return {
        "alpha_lo": lower_float(alpha),
        "alpha_num": alpha.numerator,
        "alpha_den": alpha.denominator,
        "norm_alpha_lo": lower_float(alpha / Fraction(vmax)),
        "min_prefix": at,
        "tau01_forced": forced(Fraction(1, 100)),
        "tau10_forced": forced(Fraction(1, 10)),
        "order_sha256": sha256(json.dumps([p for p, s in path]).encode()).hexdigest(),
    }


def directed(data):
    """Compute enclosures for the literal Eq.4 coordinate box with true means."""
    from decimal import Context, Decimal

    import numpy as np
    from kv_cert_intervals import box_scores, down, exp_bounds, norm_bounds, scores, up
    from kv_refinekv_rescore import AHI, ALO, LN2_HI, LN2_LO

    ctx = Context(prec=80)
    l2 = ctx.ln(Decimal(2))
    assert (
        Decimal.from_float(LN2_LO)
        < ctx.next_minus(l2)
        < ctx.next_plus(l2)
        < Decimal.from_float(LN2_HI)
    )
    q, h = data.q, data.header
    s0, s1 = scores(q, h.key)
    eta = up(up(norm_bounds(q)[1][:, None] * h.key_error) / down(math.sqrt(q.shape[1])))
    s0, s1 = down(s0 - eta), up(s1 + eta)
    low, high = box_scores(q, h.minimum, h.maximum)
    d0 = np.maximum(0, np.maximum(down(high[0] - s1), down(s0 - low[1])))
    d1 = np.maximum(0, np.maximum(up(high[1] - s0), up(s1 - low[0])))
    assert np.all(d0 <= d1)
    e = data.exponent
    lower, upper = down(e * LN2_LO), up(e * LN2_HI)
    pl, ph = exp_bounds(down(d0 - upper), up(d1 - lower))
    nl, nh = exp_bounds(down(-d1 - upper), up(-d0 - lower))
    one = up(np.ldexp(np.ones_like(d0), -e))
    cm1 = np.maximum(0, down(down(0.5 * down(pl + nl)) - one))
    ch = up(0.5 * up(ph + nh))
    _, nh = exp_bounds(-d1, -d0)
    tanh = np.maximum(0, down(down(1 - nh) / up(1 + nh)))
    a0, a1 = data.coeff[ALO], data.coeff[AHI]
    alo = np.maximum(0, down(down(a0 * h.value_lo.max()) * cm1))
    blo = np.maximum(0, down(down(a0 * h.value_lo) * tanh))
    thi = up(a1 * ch)
    # Real original page mass never exceeds true cap by the centered chord bound.
    ohi = data.raw.mass[2]
    anum, bnum, cap, opened, suffix = [], [], [], [], []
    for head in range(data.heads):
        (a, b, t, o, f), _unit = ints(
            (alo[head], blo[head], thi[head], ohi[head], data.suffix.mass[2, head])
        )
        a = [v << int(k) for v, k in zip(a, e[head])]
        t = [v << int(k) for v, k in zip(t, e[head])]
        o = [min(u, v) for u, v in zip(o, t)]
        anum.append(a)
        bnum.append(b)
        cap.append(t)
        opened.append(o)
        suffix.append(sum(f))
    full = [[a + b for a, b in zip(u, v)] for u, v in zip(anum, bnum)]
    return {
        "margin": measure(anum, cap, opened, suffix, data.vhi),
        "both": measure(full, cap, opened, suffix, data.vhi),
    }
