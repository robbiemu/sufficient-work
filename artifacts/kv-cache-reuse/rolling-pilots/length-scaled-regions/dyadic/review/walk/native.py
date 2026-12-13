"""Reconstruct detailed calls from BF16 operands and the published cap producer.

This checker uses the writer and live numerical bounds as inputs. It does not
use the issuing controller, mark generator, split reader, walk or aggregator.
Run from the repository root with assertion-enabled Python.
"""
import argparse
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import random
import sys

import numpy as np


LENGTHS = (16384, 32768, 65536)
TIMES = (0, 127, 255, 383)
CASES = tuple(f"{kind}-{n}" for kind in ("pg19", "ruler") for n in LENGTHS)
EXTRAS = {"ruler-32768": [354], "ruler-65536": [65]}
PANEL = Path("artifacts/kv-cache-reuse/rolling-generalization/capture-manifests/raw/smollm3")
FULL = 1 << 64
DIVISORS = (512, 896, 1280, 1792, 2560)


def digest(data):
    return hashlib.sha256(data if isinstance(data, bytes) else data.tobytes()).hexdigest()


def ids(mask, size=8):
    return digest(np.flatnonzero(mask).astype(f"<u{size}"))


def packed(mask):
    return digest(np.packbits(mask, bitorder="little"))


def read_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def decoded(words):
    assert words.dtype == np.dtype("<u2")
    assert ((words & 0x7f80) != 0x7f80).all()
    return (words.astype("<u4") << 16).view("<f4").astype(float)


def inputs(case, raw, nested, evidence):
    if case == "nested":
        path = nested / "nested.npz"
        meta = load(evidence / "nested.json")
        assert read_file(path) == meta["archive_sha256"]
        assert meta["model_files_sha256"] == load(PANEL / "pg19-65536/manifest.json")["checkpoint_sha256"]
        with np.load(path, allow_pickle=False) as z:
            q, k, v, tokens = [z[name] for name in ("q", "k", "v", "tokens")]
        assert [digest(x) for x in (q, k, v, tokens)] == [
            meta["array_sha256"][t] for t in ("q", "k", "v", "tokens")]
        assert q.shape == (3, 384, 4, 128) and k.shape == v.shape == (65472, 128)
        assert tokens.shape == (65472,) and tokens.dtype == "<u4"
        text = []
        carry = 0
        for j, window in enumerate(meta["windows"]):
            start, end = LENGTHS[j]-448, LENGTHS[j]-64
            assert window["nominal"] == LENGTHS[j] and window["visible"] == end
            assert window["query_begin"] == start
            assert window["source_count"] == start - j*384
            assert digest(k[:end]) == window["k_sha256"] and digest(v[:end]) == window["v_sha256"]
            assert digest(q[j]) == window["q_sha256"]
            assert tokens[start:end].tolist() == window["generated_ids"]
            text.append(tokens[carry:start])
            carry = end
        assert digest(np.concatenate(text)) == meta["stream_sha256"]
        return q, k, v, meta["archive_sha256"]
    manifest = PANEL / case / "manifest.json"
    spec = load(manifest)
    assert read_file(manifest) == read_file(raw / case / "manifest.json")
    path = raw / case / "layer_17.npz"
    source = spec["layer_file_sha256"][path.name]
    assert read_file(path) == source
    with np.load(path, allow_pickle=False) as z:
        q, k, v, positions = [z[name] for name in ("q", "k", "v", "query_positions")]
    n = int(case.split("-")[1])
    assert positions.tolist() == spec["query_positions"] == list(range(n-448, n-64))
    assert q.shape == (384, 16, 128) and k.shape == v.shape == (n-64, 4, 128)
    for name, x in zip("qkv", (q, k, v), strict=True):
        assert digest(x) == spec["operand_sha256_le_u16"]["17"][name]
    return q[:, :4].copy(), k[:, 0].copy(), v[:, 0].copy(), source


def ints(x):
    # Shift into an integer grid and strip common factors of two.
    _, exponent = np.frexp(x)
    power = 8 - int(exponent[x != 0].min())
    scaled = np.ldexp(x, power)
    assert np.max(np.abs(scaled)) < 2.**62
    y = scaled.astype(np.int64)
    assert np.array_equal(scaled, y)
    z = int(np.bitwise_or.reduce(np.abs(y).ravel()))
    strip = (z & -z).bit_length() - 1
    return y >> strip, power - strip


def asc(x):
    return np.nextafter(x, np.inf)


def desc(x):
    return np.nextafter(x, -np.inf)


class Bits:
    """Read successive most significant halves of independent purchased words."""
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.pending = []
        self.bought = self.gaps = self.mark = 0

    def take(self, k, gaps=False):
        if gaps:
            self.gaps += k
        else:
            self.mark += k
        result = 0
        for _ in range(k // 32):
            if not self.pending:
                value = self.rng.getrandbits(64)
                self.bought += 64
                self.pending = [value & 0xffffffff, value >> 32]
            result = (result << 32) + self.pending.pop()
        return result

    def point(self, left, right):
        # Python integer division rounds the two endpoints directly to binary64.
        block, total = 0, 0
        while True:
            increment = 32 if total else 64
            block = (block << increment) + self.take(increment)
            total += increment
            lo = (left << total) + (right-left)*block
            scale = FULL << total
            y = lo / scale
            if y == (lo+right-left) / scale:
                self.block, self.size = block, total
                return y
            assert total <= 256


def marks(seed, upper, width, levels, stops, lanes=None):
    """Linear enumeration of exact rational gap survivals within each short region."""
    size = width*upper.shape[1]
    source = Bits(seed)
    out = np.zeros(size)
    closed = [0]*upper.shape[1]
    purchased = []
    for j in range(max(stops)+1):
        live = np.flatnonzero(np.asarray(stops) >= j)
        cap = asc(upper[live] / desc(levels[live, j, None])).max(axis=0)
        new, gaps = [], bytearray()
        for region, c in enumerate(cap):
            here = closed[region]
            there = min(FULL, math.ceil(float(c)*FULL))
            if there <= here:
                continue
            begin = max(1, region*width)
            free = [i for i in range(begin, (region+1)*width) if out[i] == 0]
            if there == FULL:
                new.extend((i, here, there) for i in free)
            else:
                while free:
                    t = source.take(64, True)
                    if lanes is not None:
                        gaps.extend(t.to_bytes(8, "big"))
                    # Invert the exact survival powers sequentially. No retry at
                    # this precision on the detailed cases. Require separation.
                    for length in range(1, len(free)+1):
                        lhs, rhs = (FULL-there)**length * FULL, (FULL-here)**length
                        assert abs(t-lhs//rhs) > 64
                        if lhs < t*rhs:
                            new.append((free[length-1], here, there))
                            free = free[length:]
                            break
                    else:
                        break
            closed[region] = there
        if lanes is not None:
            lanes.stage(gaps)
        for row, lo, hi in new:
            out[row] = source.point(lo, hi)
            if lanes is not None:
                lanes.point(row, lo, hi, source)
        purchased.append(out != 0)
    bill = dict(gap_bits=source.gaps, mark_bits=source.mark, random_bits=source.bought,
                unused_reservoir_bits=32*len(source.pending), proposals=int(purchased[-1].sum()))
    assert bill["gap_bits"] + bill["mark_bits"] + bill["unused_reservoir_bits"] == bill["random_bits"]
    for row in np.flatnonzero(out == 0):
        out[row] = source.point(closed[row//width] if row else 0, FULL)
    return out, purchased, bill, source.bought - bill["random_bits"]


def inversion(count, log):
    """Poisson inversion with a mean-to-observed ratio as the search variable."""
    if count == 0:
        return 0., log
    def cross(edge):
        here = 1.
        for _ in range(64):
            mid = (here + edge) / 2
            if count*(mid-1-math.log(mid)) >= log:
                edge = mid
            else:
                here = mid
        return count*edge
    return cross(0.), cross(4+4*log/count)


def observed_guard(known, light, values, weights, product, tau, limit, word):
    """Independent numerical check of stop decisions, without outward rounding."""
    mass = math.fsum(weights[known])
    core = weights[known] @ values[known]
    center = core / mass
    count = len(light)
    trial = mass + tau * count
    energy = np.square(values[known]).sum(1) @ weights[known]
    norms = np.square(values[light]).sum(1)
    low, high = inversion(count, math.log(4800))
    stat = math.log(2400)
    energy += max(norms @ product, tau*limit**2*inversion(norms.sum()/limit**2, stat)[0])
    r = limit + np.linalg.norm(center)
    variance = np.square(values[light] - center).sum(1) @ (1-product/tau) / r**2
    mu = min(high, inversion(min(count, variance), stat)[1])
    a, b = 0., 1.
    def excess(y):
        return (1+y)*math.log1p(y) - y
    while mu*excess(b) < math.log(1600):
        b *= 2
    for _ in range(72):
        x = (a+b)/2
        if mu*excess(x) >= math.log(1600):
            b = x
        else:
            a = x
    radius = tau*r*mu*b
    rounding = np.linalg.norm(core + tau*values[light].sum(0) - word.astype(float)*trial)
    endpoints = [mass + max(product.sum(), tau*low), mass + tau*high]
    return max((rounding + radius + np.linalg.norm(center-word)*abs(d-trial)) /
               math.sqrt(energy*d) for d in endpoints)


class Lanes:
    """Supplemental reconstruction of a paired byte stream from eager draws.

    The initial 8 bits and every continuation used here occupy whole bytes.
    This checker never calls the deferred implementation or its encoder.
    """
    def __init__(self, m):
        self.bands = []
        self.left = np.ones(m)
        self.right = np.ones(m)
        self.opened = np.zeros(m, bool)
        self.tails = {}
        self.wire = bytearray()
        self.gap_bytes = 0

    def stage(self, gaps):
        self.bands.append((gaps, bytearray()))

    def point(self, row, a, b, source):
        encoded = source.block.to_bytes(source.size//8, "big")
        self.bands[-1][1].append(encoded[0])
        x = a*256 + (b-a)*encoded[0]
        self.left[row] = x / (FULL*256)
        self.right[row] = (x+b-a) / (FULL*256)
        self.tails[row] = encoded[1:]

    def buy(self, mask):
        for row in np.flatnonzero(mask & ~self.opened):
            self.wire.extend(self.tails[row])
        self.opened |= mask

    def step(self, j, seen, tape, low, caps, queried, native):
        gaps, first = self.bands[j]
        self.gap_bytes += len(gaps)
        self.wire.extend(gaps)
        self.wire.extend(first)

        def maybe(end, upper):
            word = np.where(self.opened, tape, end)
            cut = desc(low*np.maximum(0., desc(word)))
            return (upper >= cut).any(0)

        # First resolve only words whose endpoint tests disagree. Then
        # resolve every possible raw-key trial that remains after stage two.
        a, b = maybe(self.left, caps[0]), maybe(self.right, caps[0])
        assert not (b & ~a).any()
        self.buy(seen & (a ^ b))
        assert np.array_equal(queried, seen & maybe(self.left, caps[0]))
        self.buy(queried & maybe(self.left, caps[1]))
        assert np.array_equal(native, queried & maybe(self.left, caps[1]))

    def final(self, bill):
        mark = (len(self.wire)-self.gap_bytes)*8
        self.wire.extend(bytes(-len(self.wire)%8))
        total = len(self.wire)*8
        full = int(self.opened.sum())
        assert len(self.tails) == bill["proposals"] and self.gap_bytes*8 == bill["gap_bits"]
        assert total <= bill["random_bits"] and 0 <= total-mark-bill["gap_bits"] < 64
        return dict(full=full, partial=len(self.tails)-full, mark_bits=mark,
                    deferred_bits=total, wire_sha256=digest(bytes(self.wire)))


def paired_receipt(rows):
    """Bind every reconstructed wire, count, output and address without duplicating the deposit."""
    data = [json.dumps(row, sort_keys=True, separators=(",", ":")) for row in rows]
    return dict(calls=len(data), rows_sha256=digest(("\n".join(data)+"\n").encode()),
                **{k: sum(row[k] for row in rows) for k in (
                    "proposals", "partial", "full", "gap_bits", "mark_bits", "eager_bits",
                    "deferred_bits", "deferred_joint_B")})



class Split:
    """Rebuild BF16 affine cells, lossless rank extents and line requests."""
    def __init__(self, words):
        cutoff = ((len(words)-64)//128)*128
        pages = decoded(words[:cutoff]).reshape(-1, 128, 128)
        self.low, self.high = pages.min(1), pages.max(1)
        self.code = np.zeros(pages.shape, dtype=np.uint8)
        # Do not call the repository rank helper. Count all encodings in
        # each closed three-bit cell, including both encodings of zero.
        positive = decoded(np.arange(0x7f80, dtype="<u2"))
        symbols = np.r_[-positive[::-1], positive]
        bits = np.array([max(0, n-1).bit_length() for n in range(len(symbols)+1)])
        def wall(i):
            return (self.low*(16-i) + self.high*i)/16
        for b in range(1, 16):
            self.code += pages >= wall(b)[:, None, :]
        counts = np.empty((len(pages), 128, 8), dtype=int)
        for b in range(8):
            x, y = wall(2*b), wall(2*b+2)
            left, right = x if b == 0 else desc(x), y if b == 7 else asc(y)
            counts[:, :, b] = np.searchsorted(symbols, right, "right") - np.searchsorted(symbols, left)
        ranks = counts[np.arange(len(pages))[:, None, None], np.arange(128), self.code//2]
        assert (ranks >= 1).all()
        row_bytes = (bits[ranks].sum(axis=2)+7)//8
        assert 0 <= row_bytes.min() <= row_bytes.max() <= 256
        self.padded = ((row_bytes.sum(axis=1)+127)//128)*128
        row_end = row_bytes.cumsum(axis=1) + np.r_[0, self.padded.cumsum()[:-1]][:, None]
        self.start, self.end = (row_end-row_bytes).ravel(), row_end.ravel()
        self.lengths = self.padded.cumsum()

    def gates(self, query, origin, tau, tape):
        m = len(tape)
        yes = np.ones(m, bool)
        yes[0] = False
        # Compare the affine support in log space. Require clear separation
        # from each threshold despite the directed control's wider envelope.
        threshold = origin[:, None] + np.log(tau[:, None]) + np.log(tape)
        masks = []
        min_gap = math.inf
        for depth in (2, 3, 4):
            cut = np.empty((4, m))
            for page in range(0, m//128, 24):
                sl = slice(page, min(m//128, page+24))
                coeff = (self.code[sl] >> (4-depth)) * (2.**-depth)
                span = (self.high[sl] - self.low[sl])[:, None, :]
                low = self.low[sl, None, :] + span*coeff
                high = low + span*(2.**-depth)
                value = (np.maximum(query, 0.) @ high.reshape(-1, 128).T +
                         np.minimum(query, 0.) @ low.reshape(-1, 128).T) / math.sqrt(128)
                cut[:, 128*sl.start:128*sl.stop] = value
            delta = (cut - threshold).max(0)
            min_gap = min(min_gap, float(np.min(np.abs(delta[yes]))))
            yes = yes & (delta >= 0.)
            masks.append(yes)
        assert min_gap > 1.e-10, min_gap
        return masks, min_gap

    def lines(self, n, stages, dense):
        third, fine, reveal = stages
        m = len(reveal)
        exact = np.ones(m, bool) if dense else reveal.copy()
        exact[0] = True
        rank = np.zeros(self.lengths[m//128-1]//128, bool)
        for begin, end in zip(self.start[:m][exact], self.end[:m][exact], strict=True):
            if begin < end:
                rank[begin//128:(end+127)//128] = True
        if dense:
            assert rank.all()
        return dict(base_B=np.arange(36*m//128),
                    directory_B=np.arange((8*(m//128+1)+127)//128),
                    tail_B=np.arange(2*m, 2*n),
                    third_B=np.unique(np.flatnonzero(third | exact)//8),
                    fine_B=np.unique(np.flatnonzero(fine)//8),
                    checkpoint_directory_B=np.unique(np.flatnonzero(exact)//512),
                    rank_B=np.flatnonzero(rank), retained_id_B=np.empty(0))

    def price(self, n, q, origin, tape, tau, values, complete, detail):
        stages, gap = self.gates(q, origin, tau, tape)
        sparse = self.lines(n, stages, False)
        lines = self.lines(n, stages, True) if complete else sparse
        hashes = {k: digest(v.astype("<u4")) for k, v in sparse.items()}
        if detail:
            saved = detail["split"]
            report = saved["sparse"]
            assert [int(t.sum()) for t in stages] == [
                report["third_stage_rows"], report["fourth_stage_rows"], report["proposal_rows"]]
            known = stages[-1].copy()
            known[0] = True
            assert report["exact_sealed_mask_sha256"] == packed(known)
            assert report["exact_sealed_rows"] == int(known.sum())
            assert report["value_ids_sha256"] == ids(values, 4)
            assert report["V_B"] == int(values.sum())*256
            for dense in (False, True):
                bill = saved["fallback"] if dense else report
                chosen = self.lines(n, stages, True) if dense else sparse
                if not dense or complete:
                    assert bill["line_ids_sha256"] == {k: digest(v.astype("<u4")) for k, v in chosen.items()}
                terms = {k: len(v)*128 for k, v in chosen.items()}
                assert bill["K_terms"] == terms and bill["K_B"] == sum(terms.values())
                assert bill["joint_B"] == bill["V_B"] + bill["K_B"]
                if dense == complete:
                    assert saved["K_terms"] == terms and saved["K_B"] == bill["K_B"]
                    assert saved["V_B"] == bill["V_B"] and saved["joint_B"] == bill["joint_B"]
        return sum(map(len, lines.values()))*128, hashes, gap


def check_levels(stops, weights, values, levels, tape, request, detail):
    """Reconstruct candidate masks and stops from full BF16 scores and the tape."""
    m, n = len(tape), len(values)
    count = len(request)
    first = np.full((4, m), count, "<u2")
    hot = first.copy()
    out = np.empty((4, 128), "<f4")
    selected = np.zeros(n, bool)
    selected[0] = selected[m:] = True
    core = selected.copy()
    vmax = np.linalg.norm(values[:m], axis=1).max()
    sequence, passed = [], []
    limit = np.ones(4, bool)
    margin, stop_gap, control_gap = math.inf, math.inf, 0.
    for j, raw in enumerate(request):
        if detail:
            step = detail["reader"]["attempts"][j]
            assert j == step["level"] and np.flatnonzero(limit).tolist() == step["active"]
            assert step["active"] == [c["head"] for c in step["checks"]]
        for idx, h in enumerate(np.flatnonzero(limit)):
            t = levels[h, j]
            ratios = weights[h, :m] / t
            margin = min(margin, float(np.min(abs(ratios[1:]/tape[1:] - 1))),
                         float(np.min(abs(ratios[1:]-1))))
            hit, heavy = ratios >= tape, ratios >= 1.
            hit[0] = heavy[0] = False
            assert not np.any(hit & ~raw[:m])
            sequence.append([j, int(h), ids(hit), ids(heavy)])
            first[h, hit] = np.minimum(first[h, hit], j)
            hot[h, heavy] = np.minimum(hot[h, heavy], j)
            selected[:m] |= hit
            fixed = core.copy()
            fixed[:m] |= heavy
            fixed_ids = np.flatnonzero(fixed)
            light = np.flatnonzero(hit & ~heavy)
            weights_h = weights[h].copy()
            # Reorder by chronological address, not by retained/light groups.
            weights_h[~fixed] = 0
            weights_h[light] = t
            all_rows = np.flatnonzero(weights_h)
            wt = weights_h[all_rows].astype(np.longdouble)
            x = ((wt @ values[all_rows].astype(np.longdouble))/wt.sum()).astype("<f4")
            first_products = levels[h, first[h, light]]*tape[light]
            ratio = observed_guard(fixed_ids, light, values, weights[h], first_products, t, vmax, x)
            stop_gap = min(stop_gap, abs(ratio-.05))
            if detail:
                note = step["checks"][idx]
                assert note["hits"] == int(hit.sum()) and note["heavy"] == int(heavy.sum())
                assert sequence[-1][2:] == [note["hit_sha256"], note["heavy_sha256"]]
                control_gap = max(control_gap, abs(ratio-note["rms_upper"]))
                assert (ratio <= .05) == note["passed"]
            assert (ratio <= .05) == (stops[h] == j)
            if ratio <= .05:
                out[h] = x
                limit[h] = False
                passed.append(ratio)
        if detail:
            assert int(selected.sum())*256 == step["traffic"]["V_B"]
    assert margin > 1.e-11 and stop_gap > 1.e-8 and control_gap < 1.e-8
    assert bool(limit.any()) == (None in stops)
    if detail:
        result, split, observed = detail["reader"], detail["split"], detail["population"]
        assert result["issued"] == (not limit.any()) == (not split["fallback"]["taken"])
        assert split["first_entry_sha256"] == digest(first) and split["first_heavy_entry_sha256"] == digest(hot)
        assert split["hit_mask_sha256"] == digest(first < count)
        assert split["heavy_mask_sha256"] == digest(hot < count)
        assert split["hits_by_head"] == (first < count).sum(1).tolist()
        assert split["heavy_by_head"] == (hot < count).sum(1).tolist()
        assert split["reached_requests"] == [x+1 if x is not None else 5 for x in stops]
        assert split["reached_entry_sentinel"] == count
        assert observed["reached_head_levels"] == len(sequence)
        assert observed["verified_candidate_words"] == 128*len(sequence) and observed["verified_output_words"] == 512
    return selected, sequence, out, (.00541 if limit.any() else max(passed)), dict(
        checked=len(sequence), min_event_gap=margin, min_stop_gap=stop_gap, max_guard_delta=control_gap)
def dense_words(dots, shift, values):
    # Use the archive's directed lower exponential endpoint, followed by
    # independent integer accumulation and nearest-even midpoint checks.
    from inputs import iv
    delta = (dots-dots.max(1)[:, None]).astype(object) << shift
    lo, hi = iv.exp_bounds(*iv.shifted_dot_bounds(delta, np.zeros(4, dtype=object), 128))
    assert (hi < lo*(1025/1024)).all()
    a = np.ldexp(lo, len(values).bit_length()+24).astype("i8")
    v, power = ints(values)
    assert power > 0
    numer = np.zeros((4, 128), object)
    for start in range(0, len(values), 1024):
        sl = slice(start, start+1024)
        numer += a[:, sl].astype(object) @ v[sl].astype(object)
    out = np.zeros((4, 128), "<f4")
    for h in range(4):
        den = sum(map(int, a[h])) << power
        for i, num in enumerate(numer[h]):
            ideal = Fraction(num, den)
            point = np.float32(ideal)
            near = [np.nextafter(point, np.float32(direction)) for direction in (-np.inf, np.inf)]
            out[h, i] = min([point, *near], key=lambda x: (abs(Fraction(float(x))-ideal), int(x.view("u4"))%2))
    return out


class Cache:
    """Audit-only dense operands. No future row enters a checked prefix."""
    def __init__(self, k, v):
        self.key, self.exponent = ints(decoded(k))
        self.value = decoded(v)

    def score(self, q, n):
        qi, a = ints(q)
        ki = self.key[:n]
        bound = np.abs(qi).astype(object) @ np.abs(ki).max(axis=0).astype(object)
        assert max(bound) < 1 << 62
        return qi @ ki.T, 266-a-self.exponent


def call(writer, q, codec, cache, detail, compact, paired=None):
    from bounds import Access, Bounds
    from inputs import iv
    n, m, width = writer.n, writer.m, writer.width
    assert m == ((n-64)//128)*128 and width == (4 if m < 16384 else 8)
    values = cache.value[:n]
    ret = np.r_[0, m:n]
    dots, shift = cache.score(q, n)
    best = dots[:, ret].max(1)
    origin = np.ldexp(best.astype(float), shift-266)/math.sqrt(128)
    weights = np.exp(np.ldexp((dots-best[:, None]).astype(float), shift-266)/math.sqrt(128))
    phase = min(writer.targets, key=lambda i: abs(n-1-i))
    box = Bounds(Access(writer), q, best.astype(object) << shift, phase)
    # The sink and suffix are shifted by their actual paid maximum.
    delta = np.ascontiguousarray(dots[:, ret]-best[:, None]).astype(object) << shift
    retained = iv.exp_bounds(*iv.shifted_dot_bounds(delta, np.zeros(4, dtype=object), 128))[0]
    penalty = 2.**((len(ret)-1).bit_length()-49)
    starts = [Fraction(float(desc(r.sum()*(1-penalty)))) for r in retained]
    lo = np.repeat(box.lo, width, axis=1)[:, 1:]
    hi = np.repeat(box.hi, width, axis=1)[:, 1:]
    assert np.all(lo <= weights[:, 1:m]) and np.all(hi >= weights[:, 1:m])
    paid = weights[:, ret].sum(1)
    assert np.allclose(paid, list(map(float, starts)), rtol=1.e-11, atol=0.)
    # No sampled row needs half the regional lower sum to raise this grid.
    assert np.all(lo.sum(1) < paid*.999)
    assert any(max(x) > float(s)/2**23 for x, s in zip(box.hi, starts))
    levels = np.array([[float(d/k) for k in DIVISORS] for d in starts])
    seed = 2026121117 + n - 65216
    if detail:
        result, split, observed = detail["reader"], detail["split"], detail["population"]
        assert n == result["visible"] == split["visible"] and m == result["pool"] == split["pool"]
        assert ret[dots[:, ret].argmax(1)].tolist() == result["origin_rows"]
        assert phase == result["phase"] and width == result["width"] and seed == result["seed"]
        grid = result["grid"]
        assert grid["divisors"] == list(DIVISORS) and not grid["terminal_enabled"]
        assert result["call_risk"] == "1/20" and result["head_level_risk"] == "1/400"
        assert starts == list(map(Fraction, grid["start_fraction"])) == list(map(Fraction, grid["paid_D_lo"]))
        assert np.allclose(paid+lo.sum(1), grid["lower"], rtol=1.e-11, atol=0.)
        assert np.allclose(paid+hi.sum(1), grid["upper"], rtol=1.e-11, atol=0.)
        stops = result["stops"]
    else:
        stops = [None if x == "-" else int(x) for x in compact["levels"].split("/")]
    complete = None in stops
    visits = [s if s is not None else 4 for s in stops]
    tau = levels[np.arange(4), visits]
    lanes = Lanes(m) if paired is not None else None
    tape, fresh, bill, extra = marks(seed, box.hi, width, levels, visits, lanes)
    if detail:
        assert split["terminal_tau"] == tau.tolist()
        assert digest(tape) == observed["complete_mark_sha256"]
        assert all(result["random"][k] == v for k, v in bill.items())
        assert packed(fresh[-1]) == observed["proposal_mask_sha256"]
        assert extra == observed["checker_random"]["random_bits"]
        assert result["random"]["gap_retries"] == result["random"]["mark_interval_calls"] == 0
    caps = np.zeros((2, 4, m))
    for i in range(1, m, 4096):
        idx = np.arange(i, min(i+4096, m))
        code = None
        for t in range(2):
            code, bottom, top = box.refine(idx, t, code)
            assert (bottom <= weights[:, idx]*(1+1.e-12)).all()
            assert (top >= weights[:, idx]*(1-1.e-12)).all()
            caps[t][:, idx] = top
    second, raw = np.zeros(m, bool), np.zeros(n, bool)
    raw[ret] = True
    requests = []
    pages, regions = m//128, m//width
    invariant = dict(descriptor=128, shared_bank=128*128*2+256, phase=2688, rails=512*pages,
                     balls=128*((pages+31)//32), nodes=16*regions)
    for j, seen in enumerate(fresh):
        live = np.flatnonzero(np.asarray(visits) >= j)
        cut = desc(desc(levels[live, j, None]) * desc(tape))
        next_read = seen & (caps[0, live] >= cut).any(0)
        exact = next_read & (caps[1, live] >= cut).any(0)
        if lanes is not None:
            lanes.step(j, seen, tape, desc(levels[live, j, None]), caps[:, live], next_read, exact)
        second |= next_read
        raw[:m] |= exact
        requests.append(raw.copy())
        a, b = [x.reshape(-1, 4).any(1) for x in (seen, second)]
        terms = dict(invariant, prefix_1=128*int(a.sum()), prefix_2=128*int(b.sum()), raw_keys=256*int(raw.sum()))
        if detail:
            step = result["attempts"][j]
            assert step["exact_trials"] == int(exact.sum()) and step["cumulative"] == int(seen.sum())
            assert terms == step["traffic"]["K_terms_B"] and sum(terms.values()) == step["traffic"]["K_B"]
    census, sequence, out, guard, stats = check_levels(stops, weights, values, levels, tape, requests, detail)
    split_k, split_hash, gap = codec.price(n, q, origin, tape, tau, census, complete, detail)
    skipped = ~seen.reshape(-1, width).any(1)
    if complete:
        if detail:
            assert result["dense_reason"] == "grid exhaustion"
            assert result["sunk"] == result["attempts"][-1]["traffic"]
        out = dense_words(dots, shift, values)
        raw[:] = census[:] = True
    assert not np.any(census & ~raw)
    addresses = dict(K_rows=ids(raw), V_rows=ids(census), code_1_rows=ids(seen), code_2_rows=ids(second),
                     code_1_lines=ids(a), code_2_lines=ids(b))
    transcript = digest(json.dumps([sequence, addresses, split_hash], sort_keys=True).encode())
    terms["raw_keys"] = int(raw.sum())*256
    k, v = sum(terms.values()), int(census.sum())*256
    source = ((bill["random_bits"]+1023)//1024)*128
    z = weights.sum(1)
    center = (weights @ values) / z[:, None]
    rms = np.sqrt((weights @ np.square(values).sum(1)) / z)
    error = np.linalg.norm(center-out, axis=1) / rms
    mass = weights[:, ~raw].sum(1)/z
    unread = hi[:, ~raw[1:m]].sum(1)
    cap = unread / (unread + weights[:, raw].sum(1))
    assert np.all(mass <= cap) and np.all(error <= .05)
    if detail:
        final = result["traffic"]
        assert result["regions_without_prefix"] == skipped.sum()
        assert final["address_sha256"] == addresses
        assert final["K_terms_B"] == terms and final["K_B"] == k and final["V_B"] == split["V_B"] == v
        assert final["joint_B"] == k+v and final["norm_B"] == split["norm_B"] == 128
        assert result["joint_plus_source_B"] == k+v+source
        assert detail["margin_B"] == split_k-k and detail["margin_with_source_B"] == split_k-k-source
        assert out.tobytes() == bytes.fromhex("".join(result["output_hex"]))
        assert digest(out) == result["output_sha256"]
        assert np.allclose(error, observed["realized_rms_upper"], rtol=0, atol=1.e-10)
        assert np.allclose(mass, observed["unread_key_mass"], rtol=0, atol=1.e-12)
        assert np.allclose(cap, result["k3"]["upper"], rtol=0, atol=1.e-12)
        assert result["k3"]["passed"] == (max(cap) <= .025)
    if compact:
        fields = dict(visible=n, pool=m, phase=phase, issued=int(not complete), regions=regions,
                      levels="/".join("-" if s is None else str(s) for s in stops),
                      K_B=k, V_B=v, norm_B=128, joint_B=k+v, split_K_B=split_k,
                      split_V_B=v, split_norm_B=128, split_joint_B=split_k+v,
                      raw_K_B=terms["raw_keys"], prefix_1_B=terms["prefix_1"], prefix_2_B=terms["prefix_2"],
                      coarse_B=sum(invariant.values()), skipped=int(skipped.sum()), k3_passed=int(max(cap)<=.025),
                      reached=len(sequence), proposals=bill["proposals"], random_bits=bill["random_bits"],
                      output_sha256=digest(out), mark_sha256=digest(tape), transcript_sha256=transcript,
                      with_source_B=k+v+source)
        for field, expected in fields.items():
            assert compact[field] == expected, (n, field, expected, compact[field])
        stats["max_guard_delta"] = max(stats["max_guard_delta"], abs(guard-compact["guard"]))
        assert stats["max_guard_delta"] < 1.e-8
        assert abs(max(cap)-compact["missed_mass_bound"]) < 1.e-12
        assert abs(max(mass)-compact["missed_mass_observed"]) < 1.e-12
        assert abs(max(error)-compact["error"]) < 1.e-10
    if lanes is not None:
        paired_row = lanes.final(bill)
        padded = -(-paired_row["deferred_bits"]//1024)*128
        paired.append(dict(nominal=compact["nominal"], offset=compact["offset"], visible=n, seed=seed,
                           eager_bits=bill["random_bits"], gap_bits=bill["gap_bits"],
                           proposals=bill["proposals"], deferred_joint_B=k+v+padded,
                           issued=not complete, output_sha256=digest(out), address_sha256=addresses, **paired_row))
    return dict(issued=not complete, output=digest(out), complete_mark_sha256=digest(tape),
                paid_bits=bill["random_bits"], completion_bits=extra, min_split_log_gap=gap,
                skipped_regions=int(skipped.sum()), skipped_excluding_sink=int(skipped[1:].sum()),
                k3_pass=bool(max(cap)<=.025), joint_B=k+v, split_B=split_k+v, **stats)


def run(a, case, sources):
    from dyadic_index import Writer
    folder = a.reader / "evidence"
    q, k, v, source = inputs(case, a.raw, a.nested, folder)
    codec, cache = Split(k), Cache(k, v)
    sizes = LENGTHS if case == "nested" else (int(case.split("-")[1]),)
    phases = tuple(n-448+t for n in sizes for t in TIMES)
    bank = (a.reader / "prefill-bank.bin").read_bytes()
    writer = Writer(len(k), bank, phases)
    saved = []
    result = dict(source=source, rank_page_B=codec.padded.tolist(), calls=saved)
    total = 384*len(sizes)
    checks, exceptions = [], []
    paired = [] if a.source_out else None
    if a.walk:
        stem = f"{case}-0-{total}"
        meta = load(a.walk / (stem+".json"))
        assert not meta["scheduled"] and meta["case"] == case and meta["source"] == source
        assert meta["bank"] == digest(bank)
        file = a.walk / (stem+".jsonl")
        data = file.read_bytes() if file.is_file() else gzip.decompress(file.with_suffix(".jsonl.gz").read_bytes())
        compact = [json.loads(record) for record in data.splitlines()]
        assert len(compact) == total
        result["jsonl_sha256"] = digest(data)
    for j in range(total):
        offset = j % 384
        nominal = sizes[j//384]
        n = nominal-447+offset
        # Advance the true native frontier at every boundary including gaps.
        while writer.n < n:
            end = min(n, 64+writer.m+128) if writer.n else n
            writer.append(k[writer.n:end], v[writer.n:end])
        detail = None
        if case != "nested" and (offset in TIMES or offset in EXTRAS.get(case, [])):
            at = folder / f"{case}-{offset}.json"
            detail = load(at)
            assert detail["case"] == case and detail["offset"] == offset
            assert detail["bank_sha256"] == digest(bank) and detail["layer_sha256"] == source
            assert writer.lifecycle() == detail["writer"]
        if (not a.walk and not detail) or not a.start <= j < a.end:
            continue
        short = compact[j] if a.walk else None
        if short:
            assert offset == short["offset"] and nominal == short["nominal"]
        if j%32 == 0 or detail:
            print(case, j, flush=True)
        question = q[j//384, offset] if case == "nested" else q[offset]
        try:
            answer = call(writer, decoded(question), codec, cache, detail, short, paired)
        except Exception:
            print("Failed at", case, j, flush=True)
            raise
        checks.append(answer)
        if answer["skipped_regions"] != answer["skipped_excluding_sink"]:
            missing = dict(cursor=j, nominal=nominal, offset=offset, visible=n,
                           width=writer.width, issued=answer["issued"],
                           no_prefix=answer["skipped_regions"], whole=answer["skipped_excluding_sink"])
            exceptions.append(missing)
            print("Retained sink in no-prefix region", missing, flush=True)
        if detail:
            saved.append(dict(receipt_sha256=read_file(at), offset=offset, **answer))
    if a.walk:
        result["reconstruction"] = dict(
            calls=len(checks), dense=sum(not r["issued"] for r in checks),
            min_event_gap=min(r["min_event_gap"] for r in checks),
            min_split_log_gap=min(r["min_split_log_gap"] for r in checks),
            min_stop_gap=min(r["min_stop_gap"] for r in checks),
            max_guard_delta=max(r["max_guard_delta"] for r in checks),
            zero_without_prefix=sum(r["skipped_regions"] > r["skipped_excluding_sink"] for r in checks),
            sparse_whole_skips=sum(r["skipped_excluding_sink"] for r in checks if r["issued"]),
            **{key: sum(r[key] for r in checks)
               for key in ["joint_B", "split_B", "checked", "paid_bits", "completion_bits"]})
    if exceptions:
        result["retained_sink_exceptions"] = exceptions
    if a.source_out:
        assert len(paired) == total
        for j in range(0, total, 384):
            key = f"{case}-source-{j}-{j+384}"
            sources[key] = paired_receipt(paired[j:j+384])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("reader", "raw", "nested", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--walk", type=Path, help="check every deposited call")
    parser.add_argument("--case", choices=(*CASES, "nested"))
    parser.add_argument("--source-out", type=Path, help="also reconstruct the deferred wire digests")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--end", type=int, default=1152)
    args = parser.parse_args()
    sys.path.insert(0, str(args.reader.resolve()))
    jobs = [args.case] if args.case else [*CASES, "nested"]
    if args.source_out and (not args.walk or args.start != 0 or args.end != 1152):
        parser.error("The paired check requires --walk with complete histories")
    sources = {}
    result = {case: run(args, case, sources) for case in jobs}
    if args.source_out:
        args.source_out.write_text(json.dumps(sources, indent=2, sort_keys=True)+"\n")
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")
    print("Verified", list(result))
