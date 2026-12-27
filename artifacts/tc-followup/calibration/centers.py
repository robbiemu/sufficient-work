"""Check BF16 inputs, form exact residual blocks and reconstruct the five packets."""
from hashlib import sha256
from time import perf_counter
import json
import numpy as np

import dyadic as dy
from block_search import five


def alt(a):
    """A8 with divisor 128. Check the half-step and integer decisions without a division."""
    c = np.max(np.abs(a), axis=1)
    u = np.where(c == 0, 128., c)
    h = np.clip(u/128, dy.FP16_MIN, dy.FP16_MAX).astype(np.float16)
    d = h.astype(np.float64)
    prev = np.nextafter(h, np.float16(0)).astype(np.float64)
    with np.errstate(over="ignore"):
        after = np.nextafter(h, np.float16(np.inf)).astype(np.float64)
    even = h.view(np.uint16) % 2 == 0
    lo, hi = (prev+d)*64, (d+after)*64
    assert ((d == dy.FP16_MIN) | (u > lo) | ((u == lo) & even)).all()
    assert ((d == dy.FP16_MAX) | (u < hi) | ((u == hi) & even)).all()
    q = np.rint(a / d[:, None]).clip(-127, 127)
    lo, hi = (q-.5)*d[:, None], (q+.5)*d[:, None]
    assert ((q == -127) | (lo < a) | ((lo == a) & (q % 2 == 0))).all()
    assert ((q == 127) | (hi > a) | ((hi == a) & (q % 2 == 0))).all()
    ticks = np.ldexp(d, 24).astype(np.int64)
    assert np.array_equal(d, np.ldexp(ticks.astype(float), -24))
    return q.astype(np.int8), ticks, dict(zeros=int((c == 0).sum()),
        ties=int(((a == lo)|(a == hi)).sum()), saturated=int((abs(a) > 127*d[:, None]).sum()),
        gram_bits=16+a.shape[1]*8)


def side(z):
    words, scales, reports = zip(*z)
    hashes = [dy.code_id(q, s) for q, s in zip(words, scales)]
    return words, scales, dict(counts=reports, hashes=hashes)


def activations(raw):
    x = dy.checked(raw)
    assert len(x) == 64
    return x, side([dy.quantize(x, 127, 127), alt(x)])


def weights(raw):
    w = dy.checked(raw)
    assert len(w) % 64 == 0
    return w, side([dy.quantize(w, 7, j) for j in (7, 8)])


def costs(oracle, e, raw, sw, sx):
    m = len(oracle)
    assert oracle.shape == (m, 64) and -266 <= e <= -48
    assert raw.shape == (2, m, 2, 64) and raw.dtype == np.int32
    sums = np.empty((m//64, 8, 2, 2), dtype=object)
    for j in range(2):
        for k in range(2):
            z = raw[j, :, k].astype(object) * sw[j].astype(object)[:, None]
            z *= sx[k].astype(object)[None, :]
            z *= 1 << (-48-e)
            errors = (oracle-z)**2
            sums[:, :, j, k] = errors.reshape(m//64, 64, 8, 8).sum(axis=(1, 3))
    return (sums*(1 << (532+2*e))).tolist()


def dense_ref(w, x):
    # Every binary64 multiply-add is exact under this shape bound.
    assert w[0].shape[1]*7*127 < 1 << 53
    a = np.vstack(w).astype(float) @ np.vstack(x).astype(float).T
    return a.reshape(2, len(w[0]), 2, 64)


def raw_check(w, x, y, e):
    # Recover independent entries in common BF16 units. Python integers only.
    def convert(v):
        z = float(v).as_integer_ratio()
        assert (1 << 133) % z[1] == 0
        return z[0]*((1 << 133)//z[1])

    for j in sorted({0, 63, len(w)//2, len(w)-1}):
        u = list(map(convert, w[j]))
        for i in [0, 7, 32, 63]:
            assert sum(t*convert(v) for t, v in zip(u, x[i], strict=True)) == y[j, i] << (266+e)


def changes(first, second):
    assert first.shape == second.shape
    return int(np.count_nonzero(first != second)), first.size


def rule(name, w, x, plan):
    # The dense baseline has no selection or posting-list overhead.
    if name in ("dense", "activation", "weight"):
        return name, {}
    assert name == "guard"
    tests = {}
    for mode, p, q in plan:
        assert mode in ("weight", "activation") and 0 <= p <= q and q > 0
        n, total = changes(*(w if mode == "weight" else x))
        tests[mode] = (n, total)
        if n*q <= p*total:
            return mode, tests
    return "dense", tests


def measure(wraw, xraw, kernel, policy, bank, cache, baseline_pin, plan):
    """Run one method, with a private cache for all consumers within the layer."""
    t = perf_counter()
    if bank not in cache:
        cache[bank] = activations(xraw)
        new = True
    else:
        new = False
    x, (qx, sx, ax) = cache[bank]
    t1 = perf_counter()
    w, (qw, sw, aw) = weights(wraw)
    t2 = perf_counter()
    y, e, meta = dy.exact_target(w, x)
    t3 = perf_counter()
    use, tests = rule(policy, qw, qx, plan)
    t4 = perf_counter()
    products = kernel.run(qw, qx, use)
    t5 = perf_counter()
    table = costs(y, e, products, sw, sx)
    t6 = perf_counter()
    report = five(table, *w.shape)
    assert report["hashes"][0] == baseline_pin
    t7 = perf_counter()
    assert np.array_equal(dense_ref(qw, qx), products)
    raw_check(w, x, y, e)
    check = sha256(products.astype("<i4", copy=False).tobytes()).hexdigest()
    price = sha256(json.dumps(table, separators=(",", ":")).encode()).hexdigest()
    end = perf_counter()
    timing = dict(activation=t1-t, weight=t2-t1, original=t3-t2, decision=t4-t3,
                  kernel=t5-t4, losses=t6-t5, packets=t7-t6, direct_check=end-t7,
                  through=t7-t, total=end-t)
    result = dict(product=check, table=price, x=ax, w=aw, arithmetic=meta, unit=e, packets=report)
    # The complete change census is a diagnostic outside the method's clock. It cannot be used
    # by the rule above. Charge it separately even when the rule had to count the same entries.
    diag = dict(weight=changes(*qw), activation=changes(*qx))
    report = dict(method=policy, actual=use, tests=tests, cache_miss=new,
                  census_s=perf_counter()-end, seconds=timing)
    return result, report, diag, table, (y, e)
