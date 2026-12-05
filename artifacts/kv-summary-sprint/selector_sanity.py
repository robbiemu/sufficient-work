"""Checks for the matched policy replay's tie, fallback, and emission paths."""
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import policy_replay_v2 as policy


def check_rounding():
    expected = np.array([1., 1. + 1/128, 1. + 2/128], dtype=np.float64)
    mid = 1. + 1/256
    tiny = 2.**-134
    cases = np.array([mid, np.nextafter(mid, np.inf), np.nextafter(mid, -np.inf),
                      1. + 3/256, tiny, np.nextafter(tiny, np.inf), -tiny])
    want = np.r_[expected[0], expected[1], expected[0], expected[2], 0., 2*tiny, -0.]
    np.testing.assert_array_equal(policy.emit_bf16(cases), want)
    np.testing.assert_array_equal(np.signbit(policy.emit_bf16(cases)), np.signbit(want))


def check_heap():
    rng = np.random.default_rng(7613)
    values = [(float(x), i) for i, x in enumerate(rng.integers(-16, 16, 255))]
    stats = Counter()
    heap = policy.BinaryHeap(values[:127], stats)
    for row in values[127:]:
        heap.push(row)
    got = [heap.pop(heap.get(0)) for _ in values]
    assert got == sorted(values)


def check_group():
    q, k, v, prefix = policy.fixture(2, "blurred")
    group = policy.Group(policy.Header.build(k, v, prefix), q, k, v, prefix)
    r = policy.Reader(group, "every")
    order, _ = r.rank(initial=True)
    ctrl, _, initial = policy.run_policy(group, "every")
    np.testing.assert_array_equal(initial, order)
    selectors = [(policy.LazySelector, "lazy", "lazy_full_fallback_batches"),
                 (policy.VectorEnvelopeSelector, "vector_envelope", "vector_full_fallback_batches")]
    for cls, mode, counter in selectors:
        def fail(*args):
            raise policy.HeapFallback("forced verification fallback")
        with patch.object(cls, "select", fail):
            got, _, _ = policy.run_policy(group, mode)
        assert got["fallback_reasons"] == {"forced verification fallback": 1}
        assert got["policy"][counter] == 19
        for field in ("batch_sha256", "output_sha256", "issued_per_head"):
            assert got[field] == ctrl[field]


def check_synthetic_paths():
    rng = np.random.default_rng(583002)
    checks = 0
    for case in range(40):
        heads, pages = 6, 129
        coeff = np.zeros((10, heads, pages))
        coeff[policy.RA] = np.ldexp(rng.integers(1, 32, (heads, pages)).astype(float),
                                     rng.integers(-12, 8, (heads, pages)))
        coeff[policy.RB] = np.ldexp(rng.integers(1, 32, (heads, pages)).astype(float),
                                     rng.integers(-12, 8, (heads, pages)))
        # Exact zero and populated score ties exercise the ID cutoff.
        coeff[policy.RA:policy.RB+1, :, 8:20] = coeff[policy.RA:policy.RB+1, :, 7:8]
        coeff[policy.RA:policy.RB+1, :, 44:65] = 0.
        e = rng.integers(0, 24, (heads, pages))
        e[:, 8:20] = e[:, 7:8]
        data = SimpleNamespace(heads=heads, npages=pages, coeff=coeff, exponent=e)
        readers = [SimpleNamespace(data=data, closed=np.ones(pages, dtype=bool),
                                   ledger=Counter()) for _ in range(2)]
        t = rng.uniform(1., 2., heads)
        z = rng.uniform(1., 2., heads)
        scale = rng.integers(5, 20, heads)
        initial = t, z, scale
        planes = policy.score_planes(data, np.arange(pages), initial)
        selectors = [policy.LazySelector(readers[0], initial, Counter()),
                     policy.VectorEnvelopeSelector(readers[1], initial, planes, Counter())]
        for step in range(10):
            t = t - .03 * rng.random(heads)
            z = z + .03 * rng.random(heads)
            if case >= 20 and step == 1:
                # The vector rule permits arbitrary denominator motion.
                # Force the heap's charged monotonicity fallback.
                z = z / 2.
            current = t, z, scale
            live = np.flatnonzero(readers[0].closed)
            scores = policy.score_planes(data, live, current).max(axis=0)
            take = 6
            want = live[np.lexsort((live, -scores))][:take]
            for at, (reader, selector) in enumerate(zip(readers, selectors)):
                if selector is not None:
                    try:
                        args = (reader, len(live) if at == 0 else live, take, current)
                        got = selector.select(*args)
                    except policy.HeapFallback as exc:
                        assert at == 0 and ("increased" in str(exc) or "75%" in str(exc))
                        selectors[at] = None
                    else:
                        np.testing.assert_array_equal(got, want)
                        checks += 1
                reader.closed[want] = False
    assert checks > 575, checks
    return checks


if __name__ == "__main__":
    check_rounding()
    check_heap()
    check_group()
    checked = check_synthetic_paths()
    print(f"BF16 midpoint and subnormal checks, packed heap, forced fallback, and {checked} exact synthetic rank batches passed.")
