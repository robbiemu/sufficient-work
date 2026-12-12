"""Pre-seal calls, extreme native words and page replacement at scaled lengths."""
from collections import Counter
import json
from unittest.mock import patch

import numpy as np

from bounds import Access, Bounds
from calibrate import BANK, PHASES
from check_reader import bf16, PHASE
from deferred import DeferredRun
import dyadic_index as index
from inputs import decode, prior
from issue import Run
from ordinary import certify

SEED = 2026121117


def edge_cases():
    # Include the smallest subnormals, largest finite values and both signs of
    # zero. Every row has the same value, so the exact mean is known for any Q/K.
    words = np.array([0, 1, 0x8001, 0x7f7f, 0xff7f, 0x3f80, 0xbf80, 0x8000], "<u2")
    value = np.tile(words, 16)
    query = np.zeros((4, 128), "<u2")
    query[:, 0] = words[1:5]
    q = decode(query)
    short = Counter()
    for n in (1, 2, 31, 63, 64, 65, 127, 128, 129, 191, 192, 193, 319, 320, 321, 448):
        k = np.zeros((n, 128), "<u2")
        v = np.tile(value, (n, 1))
        w = index.Writer(n, BANK.read_bytes(), (PHASE,))
        for pos in range(n):
            w.append(k[pos:pos+1], v[pos:pos+1])
        for reader in (Run, DeferredRun):
            r = reader(w, q, PHASE, SEED+n)
            assert np.isfinite(r.output).all() and np.all(r.output == decode(value))
            assert r.log["regions"] == (w.m//w.width if w.m else 0)
            extra = certify(r)
            assert 0 <= extra["whole_skips"] <= r.log["regions"]
            if n < 192:
                assert r.log["dense_reason"] == "empty pool" and extra["whole_skips"] == 0
                assert r.log["traffic"]["V_B"] == r.log["traffic"]["K_terms_B"]["raw_keys"] == 256*n
                assert r.log["random"]["random_bits"] == 0
            short[extra["reason"]] += 1

    failed = {}
    n = 320
    for name, word in (("max", 0x7f7f), ("negative_max", 0xff7f), ("min", 1), ("missing_phase", 0)):
        keys = np.zeros((n, 128), "<u2")
        keys[1, 0] = word
        w = index.Writer(n, BANK.read_bytes(), (PHASE,))
        w.append(keys, np.tile(value, (n, 1)))
        r = Run(w, q, PHASE if word else -1, SEED+n)
        assert not r.log["issued"] and r.log["random"]["random_bits"] == 0
        assert r.log["traffic"]["V_B"] == r.log["traffic"]["K_terms_B"]["raw_keys"] == 256*n
        assert np.all(r.output == decode(value))
        assert all(x == 0. for x in certify(r)["upper"])
        failed[name] = r.log["dense_reason"]
    return dict(short_calls=dict(short), recovery=failed)


def small_layout(n):
    """Move the real merge and page-doubling branches into a 2,112-row test."""
    z = max(0, n-64)
    width = 4 if z < 256 else 128 if z < 512 else 256 if z < 1024 else 512
    page = max(128, width)
    return z//page*page, width, page


def compare_published(w, cold):
    assert cold.disabled is w.disabled is None
    assert (cold.m, cold.max_k, cold.max_v) == (w.m, w.max_k, w.max_v)
    pages, regions = w.m//w.page, w.m//w.width
    for a, b, count in [(w.rails, cold.rails, pages), (w.balls, cold.balls, pages),
                        *[(w.stages[t], cold.stages[t], w.m) for t in range(2)],
                        *[(w.nodes[p], cold.nodes[p], regions) for p in PHASES]]:
        assert a[:count].tobytes() == b[:count].tobytes()


def all_bounds(w, q):
    # The checker may open every row. Use the same exact reference as the
    # paid path, then compare each cap to the native integer-dot enclosure.
    ids = np.arange(1, w.m)
    dots = prior.exact_dots(q, decode(w.k[:w.n]))
    origins = dots[:, np.r_[0, w.m:w.n]].max(axis=1)
    lower, upper = prior.enclose_weights(dots[:, ids], origins)
    for phase in PHASES:
        b = Bounds(Access(w), q, origins, phase)
        assert (b.lo[:, ids//w.width] <= lower).all() and (b.hi[:, ids//w.width] >= upper).all()
        codes = None
        for t in range(2):
            codes, lo, hi = b.refine(ids, t, codes)
            assert (lo <= lower).all() and (hi >= upper).all()
    return 4*len(ids)*3*len(PHASES)


def page_changes():
    # First verify the unaltered address calculation on both sides of five
    # full-size transitions. Only the small test below allocates backing arrays.
    for exponent in (24, 26, 28, 30, 32):
        before = index.layout((1 << exponent)+63)
        after = index.layout((1 << exponent)+64)
        assert before[0] < after[0] and after[2] == 2*before[2]
    rng = np.random.default_rng(SEED)
    n = 2112
    k = bf16(rng.integers(-8, 9, size=(n, 128))/4.)
    v = bf16(rng.integers(-8, 9, size=(n, 128))/16.)
    q = rng.integers(-4, 5, size=(4, 128))/16.
    w = index.Writer(n, BANK.read_bytes(), PHASES)
    total = 0
    rebuilt = []
    with patch.object(index, "layout", small_layout):
        for end in (192, 320, 448, 576, 832, 1088, 1600, 2112):
            w.append(k[w.n:end], v[w.n:end])
            seal = w.seals[-1]
            if seal["rebuild"]:
                assert seal["rebuild_K_B"] == seal["old_pool"]*256
                assert seal["prefix_write_B"] == w.m*64
                assert seal["rail_write_B"] == w.m//w.page*512
                rebuilt.append(dict(width=w.width, old_keys_B=seal["rebuild_K_B"]))
            cold = index.Writer(end, BANK.read_bytes(), PHASES)
            cold.append(k[:end], v[:end])
            compare_published(w, cold)
            total += all_bounds(w, q)
            r = Run(w, q, PHASE, SEED+end)
            s = Run(cold, q, PHASE, SEED+end)
            assert r.log == s.log and certify(r) == certify(s)
    assert len(rebuilt) == 2 and len(w.seals) == 8
    return dict(rebuilds=rebuilt, bounds=total, checkpoints=len(w.seals))


if __name__ == "__main__":
    print(json.dumps(dict(edges=edge_cases(), scaled=page_changes()), indent=2, sort_keys=True))
