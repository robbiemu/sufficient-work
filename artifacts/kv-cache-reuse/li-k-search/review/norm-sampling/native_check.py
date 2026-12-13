"""Reconstruct the frozen scalar decisions and occupancy from native BF16 bit patterns."""
from bisect import bisect_left, bisect_right
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import accumulate
import json
from math import isqrt
from pathlib import Path
from random import Random
import sys

import numpy as np

from bounds import A, C2, COMMON, ETA, K, KAPPA, ZERO, atanh_log, ceil, floor, norm_code, rounding

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
SUBJECT = BASE / "norm-sampling"
CAPTURE = BASE / "native-screen" / "capture"
LOG_UP = F(5075174, 10**6)
LOG_LO = F(50751738, 10**7)
T = F(499, 10000)
LD = np.longdouble


def compact(words):
    """Lift native significands to a common integer shift in units of 2^-133."""
    raw = words.astype(np.int64)
    exponent = (raw >> 7) & 255
    assert np.all(exponent != 255)
    mantissa = (raw & 127) + (exponent != 0)*128
    powers = np.maximum(0, exponent-1)
    used = mantissa != 0
    shift = int(powers[used].min()) if np.any(used) else 0
    assert int(powers.max())-shift+8 < 63
    ints = np.where((raw >> 15) == 0, mantissa, -mantissa) << np.maximum(0, powers-shift)
    return ints, shift


@cache
def cap_grid(octaves):
    """Enclose the true logs, including sufficient slack to establish the author's 40-bit bins."""
    ln2lo, ln2hi = atanh_log(F(1, 3))
    sub = [atanh_log(F(j, 256-j)) for j in range(64)]
    # The production kernel uses a shorter lower series. Its entire error fits below this bound.
    terms = 22 + octaves.bit_length()
    z = F(1, 3)
    kernel_err = (octaves+1)*2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    scale = 1 << 40
    thresholds, amplitudes = [], []
    for index in range(octaves*64+1):
        octave, j = divmod(index, 64)
        if index:
            al, ah = octave*ln2lo+sub[j][0], octave*ln2hi+sub[j][1]
            original_floor = floor((al-kernel_err)*scale)
            assert original_floor == floor(ah*scale)
            x = original_floor + scale//8192
            gap_cut = isqrt((C2*x*x) >> 80)
            # sqrt(C2) is bracketed by adjacent integers, enough to check the advertised outward band.
            assert F(gap_cut, isqrt(C2)+1) >= ah
            assert F(gap_cut, isqrt(C2)) <= al+F(1, 4096)
            thresholds.append(gap_cut)
        if index < octaves*64:
            amplitudes.append((128-j) << (octaves-octave))
    assert all(a < b for a, b in zip(thresholds, thresholds[1:]))
    return thresholds, amplitudes


def compressed_gaps(keys, key_shift, query, query_shift):
    bound = int(np.max(np.abs(keys)))*sum(abs(int(q)) for q in query)
    if bound < 1 << 62:
        dots = keys @ query
    else:
        dots = keys.astype(object) @ query.astype(object)
    maximum = int(np.max(dots))
    return [(maximum-int(x)) << (key_shift+query_shift) for x in dots]


def ordinary_count(radius_squared, tolerance):
    """Solve the sufficient inequality by squaring both nonnegative sides, without taking sqrt."""
    def smallest(log_bound):
        def enough(count):
            rem = count*tolerance**2/(2*log_bound) - 1-tolerance/3
            return rem >= 0 and rem**2 >= radius_squared*tolerance**2/9
        lo, hi = 0, 1
        while not enough(hi):
            hi *= 2
        while hi-lo > 1:
            mid = (lo+hi)//2
            if enough(mid):
                hi = mid
            else:
                lo = mid
        return hi
    ans = smallest(LOG_UP)
    assert ans == smallest(LOG_LO)
    return ans


def align(x):
    return (x+127)//128*128


def checked_close(value, published):
    value, published = LD(value), LD(published)
    assert abs(value-published) < LD("4e-12")*max(1, abs(value), abs(published)), (value, published)


def layout(codes, weights, energy, published):
    n = len(codes)
    sizes = (n.bit_length()+273, n.bit_length()+529, n.bit_length()+262)
    w, e, s = [(v+7)//8 for v in sizes]
    entries = [0, *range(64, n, 64), n]
    def pack(rows, width):
        sums = [0, *accumulate(rows)]
        return b"".join(sums[i].to_bytes(width, "little") for i in entries)
    cb = np.asarray(codes, dtype="<u2").tobytes()
    wb, eb = pack(weights, w), pack(energy, e)
    data = {"code_sha256": sha256(cb).hexdigest(), "code_bytes": len(cb),
            "norm_prefix_sha256": sha256(wb).hexdigest(), "norm_prefix_bytes": len(wb),
            "energy_prefix_sha256": sha256(eb).hexdigest(), "energy_prefix_bytes": len(eb),
            "prefix_entries": len(entries), "norm_prefix_word_bytes": w, "energy_prefix_word_bytes": e,
            "signed_coordinate_prefix_word_bytes": s, "energy_prefix_aligned_B": align(len(eb)),
            "norm_codes_plus_prefix_aligned_B": align(len(wb))+align(len(cb)),
            "signed_128coord_prefix_aligned_B": align(128*s*len(entries)),
            "writer_initial_native_value_input_B": n*256,
            "maximum_positive_code": max(c for c in codes if c != ZERO), "minimum_positive_code": min(c for c in codes if c != ZERO),
            "contains_zero": ZERO in codes}
    assert data == published
    return {k: data[k] for k in ("norm_codes_plus_prefix_aligned_B", "energy_prefix_aligned_B", "signed_128coord_prefix_aligned_B")}


def coarse_powers(gaps, level):
    lo, hi = atanh_log(F(1, 3), terms=128)
    cuts = []
    for j in range(level+1):
        # The fixed 1/16 log-score shift lies inside the categorical cap proof's 1/8 window.
        shift = j*lo + F(1, 16)
        end = isqrt(floor(C2*shift*shift))
        assert end == isqrt(floor(C2*(j*hi+F(1, 16))**2))
        cuts.append(end)
    return [max(0, bisect_left(cuts, x)-1) for x in gaps]


def head(gaps, weights, energy, vals, ref):
    n = len(gaps)
    assert all(s > 0 for s in weights)
    octaves = n.bit_length()+24
    bounds, amps = cap_grid(octaves)
    indices = [bisect_left(bounds, gap) for gap in gaps]
    c = [amps[i] if i < len(amps) else 0 for i in indices]
    sum_c = sum(c)
    mlo_sq = F(sum(v*w for v, w in zip(c, energy)), sum_c)/(KAPPA*(1+ETA))
    clo_sq = F(sum(v*w*w for v, w in zip(c, weights)), sum_c*128**2)/(K**2*KAPPA*(1+ETA))
    assert mlo_sq >= 1 and clo_sq >= 1
    umax_sq = F(max(weights)**2, 128**2)
    exact_n, code_n = ordinary_count(umax_sq/mlo_sq, T), ordinary_count(umax_sq/clo_sq, T)
    m0 = max(F(1), F(min(weights), 128)/K)
    ext_n = ordinary_count(umax_sq/m0**2, T)
    dyadic_n = 1 << (ordinary_count(umax_sq/m0**2, F(49999, 10**6))-1).bit_length()
    assert dyadic_n <= 65536
    counts = (exact_n, code_n, ext_n, dyadic_n)
    assert counts == tuple(ref[k] for k in ("ordinary_bernstein_draws_with_energy", "ordinary_bernstein_draws_with_code_energy",
                                            "ordinary_bernstein_draws_with_writer_extrema", "ordinary_dyadic_draws_with_writer_extrema"))
    span = 0
    while min(weights)*(1 << span) < max(weights):
        span += 1
    fine_cuts = (2*n.bit_length()+span+40)*65536
    occupied = len({i for i in indices if i < len(amps)})
    for k, v in (("true_tilt_positive_norm_exponent_span", span), ("quantized_score_cut_count_excluding_max", len(bounds)),
                 ("quantized_occupied_cells", occupied), ("fine_scalar_uniform_log_grid_cut_upper", fine_cuts)):
        assert v == ref[k]
    physical = np.ldexp(np.asarray(gaps, dtype=LD), -266)/np.sqrt(LD(128))
    cap = np.asarray(c, dtype=LD)/LD(1 << (octaves+7))
    w = np.exp(-physical)
    p = w/w.sum()
    norm = np.ldexp(np.asarray(weights, dtype=LD), -140)
    r2 = np.sum(vals*vals, axis=1)
    r = np.sqrt(r2)
    mean = p @ vals
    mean2 = mean @ mean
    rms2 = p @ r2
    rms = np.sqrt(rms2)
    pc = cap/cap.sum()
    moment = p @ norm
    tilt = w*norm / np.sum(w*norm)
    qt = cap*norm/np.sum(cap*norm)
    powers = coarse_powers(gaps, n.bit_length()+span)
    proposal_ratio = np.sum(np.exp2(-np.asarray(powers, dtype=LD))*norm) / np.sum(w*norm)
    dlow = np.ldexp(np.asarray(bounds, dtype=LD), -266)/np.sqrt(LD(128))
    lookup = np.minimum(indices, len(bounds)-1)
    distance = np.min(np.minimum(abs(dlow[lookup]-physical), abs(dlow[np.maximum(0, lookup-1)]-physical)))
    scores = {"rms": rms, "mean_norm": np.sqrt(mean2), "first_norm_moment": p @ r, "rounded_first_norm_moment": moment,
              "max_norm_over_rms": r.max()/rms, "ordinary_centered_second_moment_over_rms2": 1-mean2/rms2,
              "tilted_centered_second_moment_over_rms2": (moment*(p @ (r2/norm))-mean2)/rms2,
              "true_tilt_expected_proposals_per_accept": proposal_ratio,
              "scalar_energy_rms_lower": np.ldexp(np.sqrt(LD(mlo_sq.numerator)/LD(mlo_sq.denominator)), -133),
              "code_energy_rms_lower": np.ldexp(np.sqrt(LD(clo_sq.numerator)/LD(clo_sq.denominator)), -133),
              "writer_min_lower": np.ldexp(LD(m0.numerator)/LD(m0.denominator), -133),
              "writer_max_upper": norm.max(), "writer_only_max_upper_over_min_lower": LD(max(weights))/(128*float(m0)),
              "quantized_retained_original_mass": np.sum(p[cap > 0]), "quantized_omitted_original_mass": np.sum(p[cap == 0]),
              "quantized_score_bias_over_original_rms": np.linalg.norm(pc @ vals-mean)/rms,
              "minimum_observed_distance_to_nonmax_score_cut": distance, "maximum_original_score_gap": physical.max()}
    laws = {"ordinary": (p, 18585), "tilted": (tilt, 4608), "quantized_tilt": (qt, 8192),
            "ordinary_code_energy": (p, code_n), "ordinary_writer_extrema": (p, ext_n),
            "ordinary_dyadic_writer_extrema": (p, dyadic_n)}
    hits = {k: -np.expm1(draw*np.log1p(-law)) for k, (law, draw) in laws.items()}
    for k in ("ordinary", "tilted", "quantized_tilt"):
        scores[k+"_expected_distinct"] = np.sum(hits[k])
    for k, v in scores.items():
        checked_close(v, ref[k])
    rec = {"counts_exact_code_extrema_dyadic": counts, "direct_cuts": len(bounds), "fine_cuts": fine_cuts,
           "occupied": occupied, "omitted_mass": float(scores["quantized_omitted_original_mass"]),
           "direct_bias_over_rms": float(scores["quantized_score_bias_over_original_rms"]),
           "relative_variance_reduction": float(1 - scores["tilted_centered_second_moment_over_rms2"] /
                                               scores["ordinary_centered_second_moment_over_rms2"]),
           "expected_proposals_per_accept": float(proposal_ratio)}
    return hits, laws, rec, (c, powers)


def fine_scale(gaps, weights):
    n = len(weights)
    def lower(channel):
        span = 0
        while min(channel)*(1 << span) < max(channel):
            span += 1
        H = n.bit_length()+span+20
        bits = 2*H+22
        totals = Counter()
        for z, scalar in zip(gaps, channel):
            x = (z << 16)**2
            j = isqrt(x//C2)
            j += (j*j*C2 < x)
            if j <= H*65536:
                totals[max(1, j)] += scalar
        with localcontext() as ctx:
            ctx.prec = max(100, bits+5)
            answer = 0
            for j, total in totals.items():
                exponent = -Decimal(j)/65536
                # Decimal.exp rounds to nearest. Its preceding decimal gives a lower endpoint.
                coeff = floor(F(exponent.exp().next_minus())*(1 << bits))
                answer += total*coeff
        return F(answer, 1 << bits)
    return lower(weights)/lower([1]*n)/(1 << 140)


def issued_examples(words, q, v, vshift, gaps, norm, c, powers):
    sys.path[:0] = [str(BASE/"projection"), str(BASE/"alternatives")]
    from observer import audit
    from chain_replay import ticks_for_exponential
    unit_root = isqrt(128 << 768)
    row_array = np.empty(len(c), dtype=[("key","<u2",128),("value","<u2",128)])
    row_array["key"] = words["key_words"][:len(c)]
    row_array["value"] = words["value_words"][:len(c)]
    maxpow = max(powers)
    coarse = [1 << (maxpow-r) for r in powers]
    out = {}
    for name, caps, L, seed in (("exact_tilt", coarse, 4608, 2026121201), ("direct_tilt", c, 8192, 2026121202)):
        scaled = [r*s for r, s in zip(caps, norm)]
        prefix = list(accumulate(scaled))
        rng = Random(seed)
        scalar = fine_scale(gaps, norm) if name == "exact_tilt" else F(sum(scaled), sum(caps) << 140)
        counts = Counter()
        attempts = 0
        @cache
        def w_interval(i, bits):
            return ticks_for_exponential(gaps[i], bits, unit_root, 384)
        successes = 0
        while successes < L:
            attempts += 1
            i = bisect_right(prefix, rng.randrange(prefix[-1]))
            if name == "exact_tilt":
                b = 32
                rb = rng.getrandbits(b)
                while True:
                    precision = b+maxpow+4
                    low, hi = w_interval(i, precision)
                    step = 1 << (precision-b-powers[i])
                    if (rb+1)*step <= low:
                        accept = True
                        break
                    if rb*step >= hi:
                        accept = False
                        break
                    rb = (rb << 16) + rng.getrandbits(16)
                    b += 16
                if not accept:
                    continue
            successes += 1
            counts[i] += 1
        factors = []
        for i, multiplicity in counts.items():
            unit, remainder = divmod(COMMON*128, norm[i])
            assert remainder == 0
            factors.append(unit*multiplicity)
        signed = np.asarray(factors, dtype=object) @ v[list(counts)].astype(object)
        dtype_words = np.asarray([rounding(scalar*F(int(x) << vshift, L*COMMON)) for x in signed], dtype="<u4")
        original = audit(row_array, q, dtype_words, tolerance=F(1, 20))
        out[name] = {"draws": L, "proposals": attempts, "seed": seed, "distinct": len(counts),
                     "fp32_sha256": sha256(dtype_words.tobytes()).hexdigest(),
                     "original_rms_error_upper": original["RMS_error_ratio_upper"]}
    return out


def run():
    manifest = json.loads((CAPTURE/"manifest.json").read_text())
    published = json.loads((SUBJECT/"native-receipt.json").read_text())
    assert (manifest["layers"], manifest["kv_group"], manifest["query_heads"], manifest["head_dimension"]) == ([0,13,27], 0, [0,1], 128)
    assert sha256((CAPTURE/"manifest.json").read_bytes()).hexdigest() == published["manifest_sha256"]
    calls = []
    for layer, original in zip((0, 13, 27), published["layers"], strict=True):
        path = CAPTURE / f"layer-{layer:02d}.npz"
        info = manifest["captures"][path.name]
        assert layer == original["layer"] and info["file_sha256"] == sha256(path.read_bytes()).hexdigest()
        with np.load(path, allow_pickle=False) as arr:
            words = {k: arr[k] for k in arr.files}
        for name, arr in words.items():
            assert sha256(arr.tobytes()).hexdigest() == info["arrays"][name]["sha256"]
        assert words["query_positions"].tolist() == [4096, 4097, 16384, 16385]
        keys, ks = compact(words["key_words"])
        queries, qs = compact(words["query_words"])
        vi, vs = compact(words["value_words"])
        vf = np.ldexp(vi.astype(LD), vs-133)
        en = [int(x) << (2*vs) for x in np.sum(vi.astype(object)**2, axis=1)]
        all_codes, all_weights = zip(*(norm_code(e) for e in en))
        for pos, (step, ref) in enumerate(zip(words["query_positions"], original["calls"], strict=True)):
            n = int(step)+1
            assert n == ref["rows"] and ref["source_KV_B"] == n*512
            s, e = all_weights[:n], en[:n]
            rec = {"layer": layer, "rows": n, "layout_B": layout(all_codes[:n], s, e, ref["scalar_layout"]), "heads": []}
            all_hits, all_laws = [], []
            for h in (0, 1):
                gaps = compressed_gaps(keys[:n], ks, queries[pos, h], qs)
                hits, laws, result, (c, powers) = head(gaps, s, e, vf[:n], ref["heads"][h])
                rec["heads"].append(result)
                all_hits.append(hits)
                all_laws.append(laws)
                if (layer, n, h) == (0, 4097, 0):
                    q = [int(x) << qs for x in queries[pos,h]]
                    rec["illustrative_issued_words"] = issued_examples(words, q, vi[:n], vs, gaps, s, c, powers)
            totals = {}
            for name, source in ref["shared"].items():
                first, second = [u[name] for u in all_hits]
                union = np.sum(first + second - first*second)
                code_bytes = align(2*n) if name in ("ordinary_code_energy", "tilted", "quantized_tilt") else 0
                extrema_bytes = 128 if "extrema" in name else 0
                total = union*256 + n*256 + code_bytes + extrema_bytes
                assert source["draws_per_head"] == [u[name][1] for u in all_laws]
                assert (source["full_score_key_B"], source["writer_extrema_read_B"], source["full_norm_code_B"]) == (n*256, extrema_bytes, code_bytes)
                for value, key in ((union,"expected_distinct_values"), (union*256,"expected_native_value_B"),
                                   (total,"expected_full_keys_plus_scalar_data_plus_staged_values_B"), (total/(512*n),"ratio_to_dense_KV")):
                    checked_close(value, source[key])
                totals[name] = float(total)
            rec["expected_source_B"] = totals
            calls.append(rec)
    heads = [h for c in calls for h in c["heads"]]
    options = ("ordinary_code_energy", "ordinary_writer_extrema", "ordinary_dyadic_writer_extrema")
    wins = {s:sum(c["expected_source_B"][s] < c["expected_source_B"]["tilted"] for c in calls) for s in options}
    advantages = [dict(layer=c["layer"], rows=c["rows"], bytes=c["expected_source_B"]["ordinary_code_energy"]-c["expected_source_B"]["tilted"])
                  for c in calls if c["expected_source_B"]["tilted"] < c["expected_source_B"]["ordinary_code_energy"]]
    layer27 = [c for c in calls if c["layer"] == 27]
    more_raw = [c["rows"] for c in layer27
                if c["expected_source_B"]["tilted"]-align(2*c["rows"]) > c["expected_source_B"]["ordinary"]]
    return {"calls": calls, "summary": {"layer27_prefixes_with_higher_staged_tilt_bytes_than_ordinary18585": more_raw,
             "heads": len(heads), "calls": len(calls), "ordinary_lower_source_bytes_calls": wins,
             "exact_tilt_lower_than_code_energy_calls": advantages,
             "exact_energy_count_range": [min(h["counts_exact_code_extrema_dyadic"][0] for h in heads),max(h["counts_exact_code_extrema_dyadic"][0] for h in heads)],
             "exact_energy_below_4608": sum(h["counts_exact_code_extrema_dyadic"][0] < 4608 for h in heads),
             "fine_cut_range": [min(h["fine_cuts"] for h in heads),max(h["fine_cuts"] for h in heads)],
             "direct_cut_counts": sorted({h["direct_cuts"] for h in heads}), "np_longdouble_significand_bits": np.finfo(LD).nmant + 1}}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
