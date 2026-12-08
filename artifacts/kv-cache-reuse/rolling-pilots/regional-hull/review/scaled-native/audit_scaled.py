"""Dense observer for the fixed four-head changed-grid reader. Run from the repo root."""
import argparse
import bisect
from contextlib import ExitStack
from fractions import Fraction
from functools import partial
import hashlib
from itertools import accumulate
import json
import math
from pathlib import Path
import random
import sys
from unittest.mock import patch

import numpy as np


def digest(rows):
    return hashlib.sha256(np.asarray(rows, dtype="<u8").tobytes()).hexdigest()


def crossed(observed, code):
    """Check every prefix using the exact untruncated integer martingale product."""
    product = 1
    for time, sample in enumerate(observed, 1):
        product *= 2**40 + code * 2**20 - sample
        if product >= 80 << (40 * time):
            return True
    return False


class Recorder:
    def __init__(self, source):
        self.source = source
        self.prefix = self.bits = 0

    def getrandbits(self, size):
        word = self.source.getrandbits(size)
        self.prefix = (self.prefix << size) + word
        self.bits += size
        return word


def check_gap(remaining, level, rng, original):
    proxy = Recorder(rng)
    gap, used = original(remaining, level, proxy)
    assert used == proxy.bits
    p, width, radix = proxy.prefix, proxy.bits, 1 << level
    # The continuous uniform prefix cell must fit entirely between the
    # unrounded survival cutpoints, with right censoring at 'remaining'.
    assert ((p + 1) << (level * gap)) <= ((radix - 1)**gap << width)
    if gap < remaining:
        assert (p << (level * (gap + 1))) >= ((radix - 1)**(gap + 1) << width)
    return gap, used


def dense_error(h, values, word, low, high):
    """Sum directed residual boxes in 1024-row blocks over the whole native cache."""
    iv, gate = h.iv, h.gate
    norm_squared = gate.positive_lo(iv.norm_bounds(values)[0]**2)
    den = gate.pslo(low)
    energy = gate.pslo(gate.positive_lo(low * norm_squared))
    lo_sum, hi_sum = [], []
    for start in range(0, len(values), 1024):
        end = min(start + 1024, len(values))
        diff = values[start:end] - word
        lower, upper = gate.vector_sum(low[start:end], high[start:end], iv.down(diff), iv.up(diff))
        lo_sum.append(lower)
        hi_sum.append(upper)
    lo = iv.sum_bounds(lo_sum, axis=0)[0]
    hi = iv.sum_bounds(hi_sum, axis=0)[1]
    radius = gate.box_norm(lo, hi)
    return gate.upper_ratio(radius, den, energy), den, energy, radius


def observe(scaled, original_solve, proofs, h, xg, store, book, phase, q, k, v, m, n, seed, target, trials, floor_record):
    bins, uniforms, looks, gaps, marks = [], [], [], [], []
    purchased_keys = set()
    old_gap, old_hit, old_conf = xg.next_gap, xg.hit_mask, scaled.upper_confidence
    class CapturedKeys(h.walker.KeyReads):
        def read(self, ids):
            wanted = list(map(int, ids))
            purchased_keys.update(wanted)
            return super().read(wanted)
    class CapturedBin(scaled.Bin):
        def __init__(self, *args):
            super().__init__(*args)
            bins.append(self)
    class CapturedRandom(scaled.CountedBits):
        def randrange(self, total):
            index = super().randrange(total)
            uniforms.append(index)
            return index
    def gap(remaining, level, rng):
        g, bits = check_gap(remaining, level, rng, old_gap)
        gaps.append((remaining, g))
        return g, bits
    def hit(dot, pivot, theta, u):
        mask = old_hit(dot, pivot, theta, u)
        assert theta == 0
        marks.append((u.prefix, u.size, mask.copy()))
        return mask
    def conf(samples):
        bound = old_conf(samples)
        looks.append((tuple(samples), bound))
        return bound
    with ExitStack() as patches:
        for owner, name, value in [(h.walker, "KeyReads", CapturedKeys), (scaled, "Bin", CapturedBin), (scaled, "CountedBits", CapturedRandom),
                                   (scaled, "upper_confidence", conf), (xg, "next_gap", gap),
                                   (xg, "hit_mask", hit)]:
            patches.enter_context(patch.object(owner, name, value))
        y, receipt = original_solve(h, xg, store, book, phase, q, k, v, m, n, seed, target, trials, floor_record)
    assert receipt["fallback"] is None
    iv, gate = h.iv, h.gate
    keys, values = scaled.native(k[:n]), scaled.native(v[:n])
    raw = np.concatenate([d for _, d in iv.iter_bf16_dots(q, keys)], axis=1)
    pivot = raw.max(axis=1)
    assert list(np.argmax(raw, axis=1)) == receipt["pivot"]
    low, high = iv.exp_bounds(*iv.shifted_dot_bounds(raw, pivot, q.shape[1]))
    high = np.minimum(1., high)
    core = np.frombuffer(book, dtype="<u4").astype(int)
    retained = np.r_[core, np.arange(m, n)]
    omitted = np.ones(m, dtype=bool)
    omitted[core] = False
    dense_cap = np.zeros(m, dtype="i8")
    visited = 0
    for part in bins:
        assert part.a == visited
        size = part.n + len(part.h)
        caps = np.full(size, part.uniform, dtype="i8")
        caps[part.h] = 0
        if part.tail is not None:
            caps = np.diff(np.r_[0, part.tail])
        assert caps.min(initial=0) >= 0
        assert sum(map(int, caps)) == part.mass
        current = 0
        for coord, cap in enumerate(caps):
            if cap:
                # All offsets for a row form one contiguous interval.
                assert part.pick(current) == part.pick(current + int(cap) - 1) == part.a + coord
                assert part.cap(part.a + coord) == cap
            current += int(cap)
        dense_cap[visited:visited+size] = caps
        visited += size
    assert visited == m and not dense_cap[core].any()
    Q = max(40, 2*m.bit_length())
    flat = list(accumulate(map(int, dense_cap)))
    assert float(Fraction(flat[-1], 1 << Q)) == receipt["cap_total"]
    reference_rng = random.Random(seed + 982451653)
    rows = []
    for stored in uniforms:
        index = reference_rng.getrandbits(flat[-1].bit_length())
        while index >= flat[-1]:
            index = reference_rng.getrandbits(flat[-1].bit_length())
        assert stored == index
        rows.append(bisect.bisect_right(flat, index))
    assert digest(rows) == receipt["audit_row_sha256"]
    assert len(set(rows)) == receipt["audit_unique"]
    proposals = [m - remaining + i for remaining, i in gaps if i < remaining]
    assert len(proposals) == len(marks) == receipt["bernoulli_proposals"]
    assert len(gaps) == receipt["geometric_calls"]
    hits = [[] for _ in q]
    for row, (word, bits, mask) in zip(proposals, marks, strict=True):
        for hd, included in enumerate(mask):
            if included:
                assert Fraction(word+1, 1 << bits) <= Fraction(low[hd, row])
                hits[hd].append(row)
            else:
                assert Fraction(word, 1 << bits) >= Fraction(high[hd, row])
    assert list(map(digest, hits)) == receipt["hit_sha256"]
    score = q @ keys[retained].T / math.sqrt(128)
    weights = np.exp(score - (q*keys[np.argmax(raw, axis=1)]).sum(1)[:, None] / math.sqrt(128))
    core_word = ((weights @ values[retained]) / weights.sum(1)[:, None]).astype("<f4")
    if all(not x for x in hits):
        assert np.array_equal(y, core_word)
    assert set(retained) | set(rows) | set(proposals) <= purchased_keys
    assert len(purchased_keys) == receipt["raw_K_rows"]
    assert receipt["paid_K_B"] == sum(receipt["paid_metadata"].values()) + len(book) + len(floor_record) + 256*len(purchased_keys)
    assert receipt["paid_V_B"] == 256*receipt["raw_V_rows"]
    assert receipt["raw_V_rows"] == len(set(retained) | set(rows) | set().union(*map(set, hits)))
    outcome = dict(pool=m, visible=n, charged_K_B=receipt["paid_K_B"], charged_V_B=receipt["paid_V_B"],
                   marked=len(proposals), hits=[len(z) for z in hits], integer_address_draws=len(rows),
                   directed_dense_original_RMS=[], directed_omitted_plus_retained=[], largest_cap_ratio=[],
                   direct_exact_product_checks=0)
    scales = np.ldexp(dense_cap.astype("f8"), -Q)
    for hd in range(len(q)):
        denom = receipt["used_sqrt_ZE_lower"][hd]
        err, zlb, elb, _ = dense_error(h, values, y[hd].astype("f8"), low[hd], high[hd])
        assert Fraction(denom)**2 <= Fraction(zlb)*Fraction(elb)
        assert err <= receipt["output_bound"][hd] <= .05
        outcome["directed_dense_original_RMS"].append(err)
        _, _, _, r = dense_error(h, values[retained], y[hd].astype("f8"), low[hd, retained], high[hd, retained])
        assert iv.up(r/denom) <= receipt["retained_word_bound"][hd]
        distance = iv.distance_upper(values[:m], y[hd].astype("f8"))
        ratios = iv.up(iv.up(high[hd, :m]*distance)/denom)
        assert np.all(ratios[omitted] <= scales[omitted])
        physical = float(iv.up(receipt["retained_word_bound"][hd] + gate.pshi(ratios[omitted])))
        assert physical <= receipt["output_bound"][hd]
        outcome["directed_omitted_plus_retained"].append(physical)
        outcome["largest_cap_ratio"].append(float((ratios[omitted]/scales[omitted]).max()))
        observations = [min(2**40, math.ceil(Fraction(float(ratios[i]))*(1 << (Q+40))/int(dense_cap[i]))) for i in rows]
        for j, nt in enumerate(receipt["audit_stages"]):
            original, bound = looks[4*j + hd]
            assert tuple(observations[:nt]) == original
            b = int(bound * 2**20)
            assert crossed(original, b) and not crossed(original, b-1)
            exact_ceiling = Fraction(receipt["retained_word_bound"][hd]) + bound*Fraction(flat[-1], 1 << Q)
            rounded = receipt["audit_stage_bounds"][j][hd]
            assert Fraction(math.nextafter(rounded, -math.inf)) < exact_ceiling <= Fraction(rounded)
            outcome["direct_exact_product_checks"] += 2
    proofs.append(outcome)
    return y, receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("pilot", "repo", "raw", "config", "hull", "growth", "out"):
        parser.add_argument(arg, type=Path)
    a = parser.parse_args()
    sys.path.insert(0, str(a.pilot))
    import scaled_audit as scaled
    proofs = []
    scaled.solve = partial(observe, scaled, scaled.solve, proofs)
    sys.argv = [str(a.pilot/"scaled_audit.py"), *map(str, (a.repo, a.raw, a.config, a.hull, a.growth, a.out/"observer-replay.normal.json"))]
    scaled.main()
    (a.out/"independent.json").write_text(json.dumps(proofs, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
