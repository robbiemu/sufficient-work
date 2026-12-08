"""Rebuild native grids, shared tapes, masks, addresses, words and checks.

Imports no candidate or repository code. The separately recorded subject
trace serves only as comparison evidence. Native scores use exact bounded
int64 contraction and MPFR outward exponentials.
"""
from argparse import ArgumentParser
import ctypes
from fractions import Fraction
from hashlib import blake2b, sha256
import json
import math
from pathlib import Path
import struct

import numpy as np


DIVISORS = {"mass-one": (1536,), "mass-sparse": (512, 896, 1280, 1792, 2560)}
LENGTHS = (16384, 32768, 65536)
DIMENSION = 128
ROW_BYTES = 256
LINE_BYTES = 128
WIDTH = 16


def read_json(path):
    return json.loads(path.read_bytes())


def hash_array(array):
    return sha256(array.tobytes()).hexdigest()


def ids_hash(ids):
    return hash_array(np.asarray(ids, dtype="<u4"))


def read_bf16(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def integer_operands(words):
    exponents = ((words & 0x7FFF) >> 7)[(words & 0x7FFF) != 0]
    assert exponents.min() > 0 and exponents.max() < 255
    shift = max(0, 134 - int(exponents.min()))
    values = read_bf16(words)
    integers = np.ldexp(values, shift).astype(np.int64)
    assert np.array_equal(values, np.ldexp(integers.astype(float), -shift))
    return integers, shift


def exact_dot(query_words, key_ints, key_shift):
    query_ints, query_shift = integer_operands(query_words)
    largest_magnitude = int(np.abs(key_ints).max())
    assert int(np.abs(query_ints).max()) * largest_magnitude * DIMENSION < 2**62
    return query_ints @ key_ints.T, -(query_shift + key_shift)


def mpfr_reader(path):
    library = ctypes.CDLL(str(path))
    integers = np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")
    floats = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    library.weight_bounds.argtypes = [integers, ctypes.c_size_t, ctypes.c_long, floats, floats]
    library.weight_bounds.restype = None

    def bounds(difference, scale):
        integer = np.ascontiguousarray(difference, dtype=np.int64)
        lo, hi = np.empty(integer.shape), np.empty(integer.shape)
        library.weight_bounds(integer, integer.size, scale, lo, hi)
        assert np.all((lo > 0) & (lo <= hi) & np.isfinite(hi))
        return lo, hi

    return bounds


def clock_tape(length, position, pool):
    preimage = json.dumps(["smollm3", "pg19", length, 17, 0, position, 0],
                          separators=(",", ":")).encode()
    seed = (0x4B3307, *struct.unpack("<4I", sha256(preimage).digest()[:16]))
    key = np.random.SeedSequence(seed).generate_state(4).astype("<u4").tobytes()

    def word(start, length, tag):
        address = struct.pack("<QQB", start, length, tag)
        bits = int.from_bytes(blake2b(address, key=key, digest_size=8).digest(), "little")
        return ((bits >> 12) + 0.5) * 2.0**-52

    marks = np.empty(pool)
    roots = []
    start = 0
    while start < pool:
        size = 1 << ((pool - start).bit_length() - 1)
        roots.append((start, size, -math.log1p(-word(start, size, 0)) / size))
        start += size
    while roots:
        start, size, minimum = roots.pop()
        if size == 1:
            marks[start] = -math.expm1(-minimum)
            continue
        child_width = size // 2
        other_minimum = minimum + -math.log1p(-word(start, size, 2)) / child_width
        first_right = word(start, size, 1) >= 0.5
        roots.extend(((start, child_width, other_minimum if first_right else minimum),
                      (start + child_width, child_width, minimum if first_right else other_minimum)))
    return marks, list(seed)


def original_rank(phase, key, calibration, frequency):
    samples = []
    for values, anchor_positions in calibration:
        rotation = np.exp(1j * (phase - anchor_positions[:, None]) * frequency)
        rotated = values * rotation[:, None, :]
        samples.append(np.concatenate((rotated.real, rotated.imag), axis=2))
    template = np.concatenate(samples, axis=0).mean(0) / math.sqrt(DIMENSION)
    scores = template @ key.T
    unnorm = np.exp(scores - scores.max(axis=1, keepdims=True))
    peak = (unnorm / unnorm.sum(axis=1, keepdims=True)).max(axis=0)
    return np.sort(np.argsort(-peak, kind="stable")[:1024])


def compare(low, high, threshold_lo, threshold_hi):
    sure, maybe = low >= threshold_hi, high >= threshold_lo
    assert np.array_equal(sure, maybe), "ambiguous native comparison"
    return sure


def cuts(tau_lo, tau_hi, marks):
    low_mark = np.maximum(0.0, np.nextafter(marks, -math.inf))
    high_mark = np.minimum(1.0, np.nextafter(marks, math.inf))
    cut_low = np.nextafter(np.asarray(tau_lo)[..., None] * low_mark, -math.inf)
    cut_high = np.nextafter(np.asarray(tau_hi)[..., None] * high_mark, math.inf)
    return cut_low, cut_high


def original_split(ledger, unshifted, scale, marks, weights):
    pool, visible = ledger["pool"], ledger["visible"]
    wlo, whi = weights(unshifted[:, :pool] - unshifted.max(axis=1)[:, None], scale)
    first_entry = np.full(wlo.shape, 161, dtype="<u2")
    final_heavy = np.empty(wlo.shape, dtype=bool)
    for head, stop in enumerate(ledger["stops"]):
        for j in range(stop + 1):
            tau = 2.0 ** (-j / 4.0)
            lo, hi = np.nextafter(tau, -math.inf), np.nextafter(tau, math.inf)
            target = Fraction(1, 2**j)
            assert Fraction(lo)**4 < target < Fraction(hi)**4
            hits = compare(wlo[head], whi[head], *cuts(lo, hi, marks))
            first_entry[head, hits & (first_entry[head] == 161)] = j
        final_heavy[head] = compare(wlo[head], whi[head], lo, hi)
    union = (first_entry < 161).any(axis=0)
    expected = dict(first_entry_sha256=hash_array(first_entry), heavy_sha256=hash_array(final_heavy),
                    union_sha256=hash_array(union))
    assert expected == ledger["transcript"]
    terms = ledger["split"]["terms"]
    split_k = sum(terms.values())
    assert all(value % LINE_BYTES == 0 for value in terms.values())
    assert terms["tail_B"] == (visible - pool) * ROW_BYTES
    assert split_k == ledger["split"]["query_K_B"]
    split_v = (union.sum().item() + visible - pool) * ROW_BYTES
    assert union.sum() == ledger["split"]["sampled_rows"]
    assert split_v == ledger["common"]["V_B"] and ledger["common"]["norm_read_B"] == LINE_BYTES
    return dict(K_B=split_k, K_terms=terms, V_B=split_v, V_pool_rows=union.sum().item(),
                original_mask_hashes=expected)


def poisson_endpoint(count, spend_log, upper):
    if count == 0:
        return spend_log if upper else 0.0

    def outside(mean):
        return mean - count + count * (math.log(count) - math.log(mean)) > spend_log

    low, high = (count, count + spend_log + 1) if upper else (0.0, count)
    while upper and not outside(high):
        high *= 2
    for _ in range(80):
        midpoint = (low + high) / 2
        if outside(midpoint) == upper:
            high = midpoint
        else:
            low = midpoint
    return high if upper else low


def vector_radius(variance, bound, spend_log):
    if variance == 0:
        return 0.0

    def outside(radius):
        u = radius * bound / variance
        return variance / bound**2 * ((1 + u) * math.log1p(u) - u) > spend_log

    lo, hi = 0.0, math.sqrt(2 * variance * spend_log) + spend_log * bound
    while not outside(hi):
        hi *= 2
    for _ in range(80):
        mid = (lo + hi) / 2
        if outside(mid):
            hi = mid
        else:
            lo = mid
    return hi


def independent_guard(known_w, known_v, light_v, first_product, tau, value_cap, x, levels):
    energy_log, count_log, vector_log = (math.log(multiplier * (80 * levels))
                                         for multiplier in (6, 12, 4))
    known_d = math.fsum(known_w)
    center = (known_w @ known_v) / known_d
    known_q = known_w @ np.einsum("ij,ij->i", known_v, known_v)
    count = len(light_v)
    mu_lo = poisson_endpoint(count, count_log, False)
    mu_hi = poisson_endpoint(count, count_log, True)
    d_lo = known_d + max(tau * mu_lo, math.fsum(first_product))
    d_hi = known_d + tau * mu_hi
    v2 = np.einsum("ij,ij->i", light_v, light_v)
    q_lo = known_q + max(first_product @ v2, tau * value_cap**2 *
                         poisson_endpoint(math.fsum(v2) / value_cap**2, energy_log, False))
    radius = value_cap + np.linalg.norm(center)
    centered = light_v - center
    dist2 = np.einsum("ij,ij->i", centered, centered)
    var_observed = math.fsum((1.0 - first_product / tau) * dist2) / radius**2
    mu_var = min(mu_hi, poisson_endpoint(min(count, var_observed), energy_log, True))
    b = vector_radius(tau**2 * radius**2 * mu_var, tau * radius, vector_log)
    sampled_mass = known_d + tau * count
    residual = np.linalg.norm(known_w @ (known_v - x) + tau * (light_v - x).sum(axis=0))
    center_distance = np.linalg.norm(x - center)
    return max((residual + b + abs(sampled_mass - d) * center_distance) / math.sqrt(d * q_lo)
               for d in (d_lo, d_hi))


def weight_sum_exact(x):
    return sum((Fraction(float(item)) for item in x), Fraction(0))


def check_case(row, transcript, caps, origin_rows, weight_lo, weight_hi, weights, values, tape,
               rank, split):
    pool, visible = row["pool"], row["visible"]
    is_rank = row["arm"] == "rank:1024:16"
    retained_pool = rank if is_rank else np.array([0])
    retained = np.r_[retained_pool, np.arange(pool, visible)]
    assert ids_hash(retained_pool) == row["core_ids_sha256"]
    assert len(retained) == row["retained_rows"]
    assert all(0 == head_origin or pool <= head_origin < visible for head_origin in origin_rows)

    mass_words = row["paid_D_lo"]
    for h, mass in enumerate(mass_words):
        mpfr_dlo = weight_sum_exact(weight_lo[h, retained])
        assert Fraction(mass) <= mpfr_dlo
        assert math.isclose(mass, float(mpfr_dlo), rel_tol=1e-11)
    divisors = DIVISORS[row["grid"]]
    exact_taus = [[Fraction(mass) / div for div in divisors] for mass in mass_words]
    taus = np.array([[float(x) for x in tau] for tau in exact_taus])
    tlo, thi = np.nextafter(taus, -math.inf), np.nextafter(taus, math.inf)
    assert all(Fraction(tlo[h, j]) < x < Fraction(thi[h, j])
               for h, grid in enumerate(exact_taus) for j, x in enumerate(grid))
    assert taus[:, 0].tolist() == row["initial_tau"]
    assert (taus > 0).all() and (np.diff(taus, axis=1) < 0).all()

    outside = np.ones(pool, bool)
    outside[retained_pool] = False
    wlo = weight_lo[:, :pool]
    whi = weight_hi[:, :pool]
    exact_cap_low = np.where(outside, wlo, 0.0).reshape(4, -1, WIDTH).max(axis=-1)
    exact_cap_high = np.where(outside, whi, 0.0).reshape(4, -1, WIDTH).max(axis=-1)
    assert np.all((caps > 0) == (exact_cap_high > 0))
    # All non-tie row maxima in this replay have a width-small outward pad.
    assert np.all(caps <= np.nextafter(exact_cap_high * (1.0 + 2.0**-40), math.inf))
    assert np.all(caps >= exact_cap_high)
    assert np.all(exact_cap_low <= exact_cap_high)
    cap_count = np.count_nonzero(caps[0]).item()
    cap_bytes = -(-(32 * cap_count) // LINE_BYTES) * LINE_BYTES
    rank_bytes = -(-(4 * len(retained_pool)) // LINE_BYTES) * LINE_BYTES if is_rank else 0
    assert (cap_count, cap_bytes, rank_bytes) == (row["cap_records"], row["cap_B"], row["rank_B"])
    assert row["descriptor_B"] == row["norm_B"] == LINE_BYTES
    assert row["grant_manufacture_minimum_dense_K_B"] == pool * ROW_BYTES
    metadata = cap_bytes + rank_bytes + LINE_BYTES
    exact_repeated_caps = np.repeat(exact_cap_high, WIDTH, axis=1)
    repeated_caps = np.repeat(caps, WIDTH, axis=1)
    used_k = np.zeros(visible, bool)
    used_k[0] = True
    used_k[retained] = True
    used_v = np.zeros(visible, bool)
    used_v[retained] = True
    assert set(origin_rows).issubset(np.flatnonzero(used_k))
    proposals = np.zeros(pool, bool)
    history = []
    checks = []
    checked_ratios = []
    active = np.ones(4, bool)
    stops = [None] * 4
    first = np.full((4, pool), len(divisors), dtype=np.int16)
    issued_words = np.zeros((4, DIMENSION), dtype="<f4")
    v2 = np.einsum("ij,ij->i", values, values)
    value_cap = math.sqrt(v2[:pool].max().item())
    max_guard_delta = 0.0
    for j, stage in enumerate(row["attempts"]):
        assert stage["j"] == j and stage["active"] == active.tolist()
        tau = taus[:, j]
        assert stage["tau"] == tau.tolist()
        lower_cut, upper_cut = cuts(tlo[:, j], thi[:, j], tape)
        eligible = (repeated_caps[active] >= upper_cut[active]).any(axis=0) & outside
        possible = (repeated_caps[active] >= lower_cut[active]).any(axis=0) & outside
        exact_cap_eligible = (exact_repeated_caps[active] >= lower_cut[active]).any(axis=0) & outside
        assert np.array_equal(eligible, possible)
        assert np.array_equal(eligible, exact_cap_eligible)
        fresh = eligible & ~proposals
        proposals |= fresh
        used_k[:pool] |= proposals
        assert fresh.sum() == stage["new_proposals"]
        assert proposals.sum() == stage["cumulative_proposals"]
        history.append(ids_hash(np.flatnonzero(fresh)))

        all_hits = compare(wlo, whi, lower_cut, upper_cut) & outside
        all_heavy = compare(wlo, whi, tlo[:, j, None], thi[:, j, None]) & outside
        assert np.all(~all_heavy | all_hits)
        first[all_hits & (first == len(divisors))] = j
        for checked in stage["checks"]:
            h = checked["h"]
            assert active[h] and checked["anchor"] == 0
            hit_ids = np.flatnonzero(all_hits[h])
            heavy_ids = np.flatnonzero(all_heavy[h])
            light_ids = np.flatnonzero(all_hits[h] & ~all_heavy[h])
            known_ids = np.union1d(retained, heavy_ids)
            used_v[hit_ids] = True
            assert proposals[hit_ids].all()
            assert len(hit_ids) == checked["hit_count"] and len(heavy_ids) == checked["heavy"]
            checks.append(dict(h=h, j=j, hit=ids_hash(hit_ids), heavy=ids_hash(heavy_ids)))
            coeff = np.zeros(visible)
            coeff[known_ids] = weights[h, known_ids]
            coeff[light_ids] = tau[h]
            x = ((coeff @ values) / math.fsum(coeff)).astype("<f4")
            first_lower = taus[h, first[h, light_ids]] * tape[light_ids]
            assert (first_lower <= weight_lo[h, light_ids]).all()
            mathematical_ratio = independent_guard(weights[h, known_ids], values[known_ids],
                                                    values[light_ids], first_lower, tau[h],
                                                    value_cap, x.astype(float), len(divisors))
            outward_ratio = checked["rms_upper"]
            delta = abs(mathematical_ratio - outward_ratio)
            assert delta < 1e-8
            max_guard_delta = max(max_guard_delta, delta)
            checked_ratios.append(dict(h=h, j=j, reconstructed=mathematical_ratio,
                                       directed=outward_ratio))
            assert (mathematical_ratio <= 0.05) == (outward_ratio <= 0.05)
            if mathematical_ratio <= 0.05:
                active[h] = False
                stops[h] = j
                issued_words[h] = x
        assert used_k.sum() * ROW_BYTES + metadata == stage["K_B"]
        assert used_v.sum() * ROW_BYTES == stage["V_B"]

    assert history == transcript["stages"] and checks == transcript["checks"]
    assert ids_hash(np.flatnonzero(used_k)) == transcript["K_ids"]
    assert ids_hash(np.flatnonzero(used_v)) == transcript["V_ids"]
    assert ids_hash(np.flatnonzero(proposals)) == transcript["proposals"]
    assert hash_array(issued_words) == row["output_sha256"]
    assert b"".join(bytes.fromhex(item) for item in row["output_hex"]) == issued_words.tobytes()
    assert row["prefix_proposals"] == proposals.sum()
    assert row["paid_K_rows"] == used_k.sum() and row["paid_V_rows"] == used_v.sum()
    assert row["K_B"] == used_k.sum() * ROW_BYTES + metadata and row["V_B"] == used_v.sum() * ROW_BYTES
    assert row["baseline_split_K_B"] == split["K_B"] and row["baseline_split_V_B"] == split["V_B"]
    assert row["split_joint_margin_B"] == split["K_B"] + split["V_B"] - row["K_B"] - row["V_B"]
    assert row["split_K_margin_B"] == split["K_B"] - row["K_B"]
    assert stops == row["stops"] and row["issued"] == (not active.any())
    paper = dict(arm=row["arm"], grid=row["grid"], issued=row["issued"], stops=stops,
                 proposals=row["prefix_proposals"], paid_K_rows=row["paid_K_rows"],
                 paid_V_rows=row["paid_V_rows"], raw_K_B=used_k.sum().item()*ROW_BYTES,
                 K_B=row["K_B"], V_B=row["V_B"], cap_B=cap_bytes, rank_B=rank_bytes,
                 split_joint_margin_B=row["split_joint_margin_B"], cap_records=cap_count,
                 norm_B=LINE_BYTES, descriptor_B=LINE_BYTES, cap_producer_K_B=pool * ROW_BYTES,
                 overlap_read_dense_minimum_joint_B=visible * ROW_BYTES + metadata + row["V_B"],
                 head_checks=checked_ratios, max_guard_ratio_difference=max_guard_delta,
                 K_ids=transcript["K_ids"], V_ids=transcript["V_ids"],
                 incremental_proposal_hashes=history, output_sha256=row["output_sha256"])
    if active.any():
        assert row["reason"] == "grid exhaustion"
        assert row["fallback_total_K_B"] == visible * ROW_BYTES + metadata
        assert row["fallback_total_V_B"] == visible * ROW_BYTES
        paper.update(fallback_K_B=row["fallback_total_K_B"], fallback_V_B=row["fallback_total_V_B"])
        return paper

    dense_d = weights.sum(axis=1)
    dense = weights @ values / dense_d[:, None]
    rms = np.sqrt((weights @ v2) / dense_d)
    rel_error = np.linalg.norm(issued_words - dense, axis=1) / rms
    assert np.allclose(rel_error, row["actual_RMS"], rtol=2e-9, atol=2e-14)
    actual_unopened = weights[:, ~used_k].sum(axis=1) / dense_d
    assert np.allclose(actual_unopened, row["unopened_ordinary_fraction"], rtol=1e-11, atol=1e-14)
    counts = (~used_k[:pool]).reshape(-1, WIDTH).sum(axis=1)
    unopened_upper = [sum((Fraction(float(cap)) * int(c) for cap, c in zip(head_caps, counts)),
                          Fraction(0)) for head_caps in caps]
    opened_lower = [weight_sum_exact(h[used_k]) for h in weight_lo]
    ordinary_upper = [math.nextafter(float(u / (u + d)), math.inf)
                      for u, d in zip(unopened_upper, opened_lower, strict=True)]
    assert np.all(actual_unopened <= ordinary_upper)
    paper.update(realized_RMS=rel_error.tolist(), ordinary_upper=ordinary_upper,
                 ordinary_actual=actual_unopened.tolist(),
                 ordinary_all_heads_meet_2_5pct=max(ordinary_upper) <= 0.025)
    if is_rank and row["grid"] == "mass-one":
        def stds(known):
            eligible = np.ones(visible, bool)
            eligible[known] = False
            results = []
            for h in range(4):
                w = weights[h]
                light = eligible & (w < taus[h, 0])
                exact = ~light
                center = w[exact] @ values[exact] / w[exact].sum()
                centered = values[light] - center
                variance = (w[light] * (taus[h, 0] - w[light])) @ np.einsum("ij,ij->i", centered, centered)
                results.append(math.sqrt(variance) / (dense_d[h] * rms[h]))
            return np.array(results)

        paper.update(rank_vs_recent_std=(stds(retained) / stds(np.arange(pool - 1024, visible))).tolist())
    return paper


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("repo", "raw", "cfg", "pack", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    weights = mpfr_reader(args.out / "weights.dylib")
    baseline_path = (args.repo / "artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up"
                     / "aggregate/receipts/matched-seals.json")
    baseline = read_json(baseline_path)
    originals, transcripts, caps, observed = {}, {}, {}, {}
    for suffix in ("64", "_ladder"):
        name = "true-scaling64.json" if suffix == "64" else "true-scaling-ladder.json"
        rows = read_json(args.pack / name)["results"]
        originals.update({(r["nominal"], r["offset"], r["arm"], r["grid"]): r for r in rows})
        tx = read_json(args.out / f"captured{suffix}.json")
        transcripts.update({(r["visible"], r["retained_rows"], r["grid"]): r for r in tx})
        with np.load(args.out / f"captured{suffix}.npz", allow_pickle=False) as data:
            caps.update({key: data[key] for key in data.files})
        rows = read_json(args.out / f"subject{suffix}.json")["results"]
        for row in rows:
            key = (row["nominal"], row["offset"], row["arm"], row["grid"])
            published = dict(originals[key])
            published.pop("physical_budget", None)
            assert row == published
            observed[key] = row

    cfg = read_json(args.cfg)
    frequency = (np.float32(1.0) / np.float32(cfg["rope_theta"])**(
                 np.arange(0, DIMENSION, 2, dtype=np.float32) / DIMENSION)).astype(float)
    calibration = []
    for length in LENGTHS:
        with np.load(args.raw / f"ruler-{length}/layer_17.npz", allow_pickle=False) as data:
            q = read_bf16(data["q"][:, :4])
            calibration.append((q[:, :, :64] + 1j * q[:, :, 64:], data["query_positions"]))
    output = []
    for length in LENGTHS:
        with np.load(args.raw / f"pg19-{length}/layer_17.npz", allow_pickle=False) as data:
            kw, vw, qw = data["k"][:, 0], data["v"][:, 0], data["q"][:, :4]
            positions = data["query_positions"]
        ki, shift = integer_operands(kw)
        key, value = read_bf16(kw), read_bf16(vw)
        control = next(r for r in baseline["cases"] if r["nominal"] == length and r["workload"] == "pg19")
        for record in control["rows"]:
            offset, pool, visible = (record[name] for name in ("offset", "pool", "visible"))
            assert visible == positions[offset] + 1
            marks, seed = clock_tape(length, visible - 1, pool)
            mark_sha = hash_array(marks.astype("<f8"))
            assert mark_sha == record["shared_mark_sha256"]
            dots, exponent = exact_dot(qw[offset], ki[:visible], shift)
            shift_set = np.r_[0, np.arange(pool, visible)]
            origin_rows = shift_set[dots[:, shift_set].argmax(axis=1)]
            difference = dots - dots[np.arange(len(dots)), origin_rows, None]
            lo, hi = weights(difference, exponent)
            nominal = np.exp(np.ldexp(difference.astype(float), exponent) / math.sqrt(DIMENSION))
            assert np.allclose(nominal, lo, rtol=3e-14, atol=0.0)
            phases = [length - 448, length - 65]
            phase = min(phases, key=lambda p: abs(p - (visible - 1)))
            rank = original_rank(phase, key[:pool], calibration, frequency)
            st = original_split(record, dots, exponent, marks, weights)
            report = dict(nominal=length, offset=offset, pool=pool, visible=visible,
                          tape_sha256=mark_sha, ranking_phase=phase,
                          rank_includes_row_zero=0 in rank, origin_rows=origin_rows.tolist(),
                          origin_is_global_max=(difference.max(axis=1) == 0).tolist(),
                          exact_split=st, policies=[])
            for (length0, offset0, _, _), row in observed.items():
                if (length0, offset0) != (length, offset):
                    continue
                assert row["origin_rows"] == origin_rows.tolist() and row["seed"] == seed
                trace = transcripts[(visible, row["retained_rows"], row["grid"])]
                policy = check_case(row, trace, caps[trace["array"]], origin_rows, lo, hi,
                                    nominal, value[:visible], marks, rank, st)
                report["policies"].append(policy)
                print(length, offset, policy["arm"], policy["grid"], policy["stops"],
                      policy["K_B"], policy["V_B"], flush=True)
            output.append(report)
    assert sum(len(row["policies"]) for row in output) == 32
    path = args.out / "independent.json"
    path.write_text(json.dumps(dict(calls=output), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
