"""Progressive shared K/V bit planes with a signed all-head output certificate.

This restricted replay uses the same exact BF16 operands and directed checking
as joint_freeze. Lower planes and full pages are revealed only by charged actions.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))

import joint_freeze as joint


FIRST_HOLDOUT = "e173a00b32ecb06ee1ed2ec8e3e0b67b62d651ec90a8e4edfe2918fdf5d2ffff"
SECOND_HOLDOUT = "e4f1bfc61b77595694bfa9e60a0935a82392ec40e532e3dc6206605a0639020e"
original_panel = joint.serve


def pinned_panel(path, holdout):
    if not holdout:
        yield from original_panel(path, holdout)
        return
    data = (Path(path) / "manifest.json").read_bytes()
    assert hashlib.sha256(data).hexdigest() in (FIRST_HOLDOUT, SECOND_HOLDOUT)
    for meta in json.loads(data)["prompts"]:
        yield Path(path) / meta["id"], dict(meta, length=meta["rows"]), 0, range(4)


TAIL_BYTES_PER_ROW = 512
RAW_PAGE_BYTES = 16_384
PAGE_HEADER_BYTES = 1_408
FINE_HEADER_BYTES = 384
WEIGHT_UPPER_LIMIT = 2.0 ** 401
COMPACT_WEIGHT_BYTES = 6 * (32 * 2 + 8)
FULL_WEIGHT_BYTES = 6 * 32 * 8


def as_bf16_output(state, value_scale, max_norm):
    return joint.issue(state, value_scale, max_norm)


def nested_codec(x, bits, check):
    fine_bits = 8 if bits >= 4 else 4
    lo = x.min(axis=1, keepdims=True)
    hi = x.max(axis=1, keepdims=True)
    step = (hi - lo) / (2 ** fine_bits - 1)
    codes = np.rint((x - lo) / np.where(step == 0, 1.0, step)).astype(np.uint8)
    drop = fine_bits - bits
    high = codes >> drop
    if check:
        high_planes = np.stack([np.packbits(high >> j & 1, axis=-1) for j in range(bits)])
        assert high_planes.nbytes == len(x) * 512 * bits
        recovered = sum(np.unpackbits(high_planes[j], axis=-1) << j for j in range(bits))
        assert np.array_equal(recovered, high)
        if drop:
            low_planes = np.stack([np.packbits(codes >> j & 1, axis=-1) for j in range(drop)])
            assert low_planes.nbytes == len(x) * 512 * drop
            recovered_low = sum(np.unpackbits(low_planes[j], axis=-1) << j for j in range(drop))
            assert np.array_equal((recovered << drop) | recovered_low, codes)
    midpoint_code = (high << drop).astype(float) + (2 ** drop - 1) / 2
    return (lo + step * midpoint_code).astype(np.float32).astype(float)


def packed_upper_sum(data):
    return joint.positive_sum_bounds(data)[1]


def weight_tape(upper):
    scale = joint.up(np.maximum(upper.max(axis=-1, keepdims=True), 2. ** -900) / 65535.)
    codes = np.minimum(65535., np.ceil(joint.up(upper / scale))).astype("<u2")
    payload = codes.tobytes() + scale.astype("<f8").tobytes()
    heads, pages, rows = upper.shape
    assert len(payload) == COMPACT_WEIGHT_BYTES * pages and (heads, rows) == (6, 32)
    words = np.frombuffer(payload[:2 * codes.size], dtype="<u2").reshape(upper.shape)
    scales = np.frombuffer(payload[2 * codes.size:], dtype="<f8").reshape(scale.shape)
    rounded = words * scales
    assert np.all(rounded >= upper)
    return rounded, packed_upper_sum(joint.up(rounded - upper))


def proxy_stats(q, v, header, u, e, tail, nt, et):
    _, _, km, ko, rm, ro, vm, vo, box, _, _ = header
    hi = packed_upper_sum(u)
    mass = u.sum(axis=-1)
    n = (u.transpose(1, 0, 2) @ v).transpose(1, 0, 2)
    u2 = joint.norm(u)
    qn = joint.up(joint.norm(q)*joint._inverse_sqrt_bounds(128)[1])[:, None]
    d = np.minimum(joint.up(qn*km), joint.scores(abs(q), box)[1])
    d2 = joint.up(qn*ko)
    assert np.all(d > 0) and np.all(d <= 40)
    em1 = joint.up(joint.exp_bounds(d, d)[1] - 1.)
    f = joint.up(em1/d)
    b0 = np.minimum(joint.up(hi*em1), joint.up(joint.up(u2*f)*d2))
    av = np.minimum(joint.up(hi*rm), joint.up(u2*ro))
    ak = np.minimum(joint.up(b0*vm), joint.up(joint.up(u2*em1)*vo))
    a = joint.prefixes(joint.up(joint.up(av + ak) + joint.up(e*vm)), 32)
    b = joint.prefixes(joint.up(b0 + e), 32)
    upper = joint.up(joint.up(2 * packed_upper_sum(hi)) + packed_upper_sum(tail))
    state = (mass.sum(axis=-1) + tail.sum(axis=-1), n.sum(axis=1) + nt,
             packed_upper_sum(a), packed_upper_sum(b), et, upper)
    return state, a, b, mass, hi, n


def setup(q, k, v, token_count, coarse_header, fine_header, kb, compact):
    coarse = coarse_header[:2]
    fine = fine_header[:2]
    pages = len(coarse[0])
    prefix_rows = 32 * pages
    assert prefix_rows <= token_count < len(k) <= 65536
    assert all(np.max(abs(x)) <= 2. ** 16 for x in (q, k, v))
    pivot = joint.scores(q, k[prefix_rows:])[1].max(axis=1)
    tail, nt, et = joint.measure(q, k[prefix_rows:], v[prefix_rows:], pivot)
    value_scale = max(coarse_header[-2].max(), joint.norm_bounds(v[prefix_rows:])[0].max())
    max_norm = max(coarse_header[6].max(), coarse_header[-1].max(), fine_header[-1].max(),
                   joint.norm(v[prefix_rows:]).max())
    value_scale = float(value_scale)
    assert value_scale > 0
    exact = tuple(x[:prefix_rows].reshape(pages, 32, 128) for x in (k, v))
    u0, _, e0 = joint.measure(q, *coarse, pivot)
    u1, _, e1 = joint.measure(q, *fine, pivot)
    if kb == 8:
        assert np.array_equal(u0, u1)
    if compact:
        u0, extra = weight_tape(u0)
        u1 = u0
        e0 = joint.up(e0 + extra)
        e1 = joint.up(e1 + extra)
    base, a0, b0, m0, h0, n0 = proxy_stats(q, coarse[1], coarse_header, u0, e0, tail, nt, et)
    fine_base, a1, b1, m1, h1, n1 = proxy_stats(q, fine[1], fine_header, u1, e1, tail, nt, et)
    u, nn, exact_e = joint.measure(q, *exact, pivot)
    mf = u.sum(axis=-1)
    target = (nn.sum(axis=1) + nt) / (mf.sum(axis=-1) + tail.sum(axis=-1))[:, None]
    masses = np.stack((m0, m1, mf))
    upper_masses = np.stack((h0, h1, packed_upper_sum(u)))
    assert np.max(upper_masses) < WEIGHT_UPPER_LIMIT
    numerators = np.stack((n0, n1, nn))
    zero = np.zeros_like(a0)
    a = np.stack((a0, a1, zero))
    b = np.stack((b0, b1, zero))
    return (pages, value_scale, max_norm, base, fine_base, a, b,
            masses, upper_masses, numerators, exact_e, target)


def update(state, levels, ids, destinations, a, b, masses, upper_masses, nums, exact_e):
    z, n, au, bu, ee, du = state
    prior = levels[ids]
    assert np.all(prior < destinations)
    def query_slice(array, tier):
        return array[tier, :, ids].T
    z = z + (query_slice(masses, destinations) - query_slice(masses, prior)).sum(axis=1)
    n = n + (nums[destinations, :, ids, :] - nums[prior, :, ids, :]).sum(axis=0)
    au = joint.up(joint.up(au - joint.positive_sum_bounds(query_slice(a, prior))[0])
                  + packed_upper_sum(query_slice(a, destinations)))
    bu = joint.up(joint.up(bu - joint.positive_sum_bounds(query_slice(b, prior))[0])
                  + packed_upper_sum(query_slice(b, destinations)))
    ee = joint.up(ee + packed_upper_sum(exact_e[:, ids[destinations == 2]]))
    # Retain enough accumulation slack to remove each introduced proxy later.
    used = joint.up(query_slice(upper_masses, destinations) * (3 - destinations))
    du = joint.up(du + packed_upper_sum(used))
    levels[ids] = destinations
    return z, n, au, bu, ee, du


def score_state(state, available, levels, a, b, view, ratio, rule, cut, scales, overhead):
    value_scale, max_norm = scales
    _, yt, pressure, active = as_bf16_output(state, value_scale, max_norm)
    if cut:
        active = pressure > .05 + cut
    if not active.any():
        active = np.equal(pressure, max(pressure))
    head_ids = np.flatnonzero(active)
    z = state[0][head_ids, None]
    yp = yt[head_ids, None]
    stage = levels[available]
    coarse_a = a[0, head_ids[:, None], available]
    coarse_b = b[0, head_ids[:, None], available]
    fine_a = np.asarray(ratio[0] * coarse_a)
    fine_b = np.asarray(ratio[1] * coarse_b)
    if view == "known":
        fine_a = a[1, head_ids[:, None], available]
        fine_b = b[1, head_ids[:, None], available]
    if view == "actual" and np.any(stage == 1):
        known = available[stage == 1]
        fine_a[:, stage == 1] = a[1, head_ids[:, None], known]
        fine_b[:, stage == 1] = b[1, head_ids[:, None], known]
    pressure_coarse = (coarse_a + yp * coarse_b) / z
    pressure_fine = (fine_a + yp * fine_b) / z
    reductions_raw = np.where(stage == 0, pressure_coarse, pressure_fine)
    reductions_fine = np.maximum(pressure_coarse - pressure_fine, 0.0)
    if rule == "max":
        benefit = lambda changes: changes.max(axis=0)
    else:
        deficit = np.maximum(value_scale * (pressure[head_ids, None] - .05), 0.0001 * value_scale)
        benefit = lambda changes: (np.minimum(changes, deficit) / np.sqrt(deficit)).sum(axis=0)
    fine_scores = np.where(stage == 0, benefit(reductions_fine) / overhead[0], -np.inf)
    raw_scores = benefit(reductions_raw) / overhead[1]
    if ratio[0] >= 1 and ratio[1] >= 1:
        fine_scores.fill(-np.inf)
    take_fine = fine_scores >= raw_scores
    largest = np.maximum(fine_scores, raw_scores)
    return largest, np.where(take_fine, 1, 2), int(active.sum())


def planned_state(base, a, b, levels, ratio, known=False):
    z, n, _, _, e, du = base
    stage = levels[None, :]
    def projected(array, retention):
        fine = array[1] if known else retention * array[0]
        return packed_upper_sum(np.where(stage == 0, array[0], np.where(stage == 1, fine, 0)))
    return z, n, projected(a, ratio[0]), projected(b, ratio[1]), e, du


def replay(data, row, kb, vb, mode, ratio, rule, pay, groups, seed, cut, audit=None):
    (pages, value_scale, max_norm, base, fine_base, a, b, masses,
     upper_masses, nums, exact_e, target) = data
    fine_first = mode == "all-fine"
    levels = np.full(pages, int(fine_first), dtype=np.uint8)
    state = fine_base if fine_first else base
    base = state
    precision = 12 if fine_first else kb + vb
    reread = 512 * (kb + vb) + 1_024
    fine_patch = 512 * (12 - kb - vb) + FINE_HEADER_BYTES
    fresh_fines = 0
    weight_tape_bytes = COMPACT_WEIGHT_BYTES if pay == "weights16" else FULL_WEIGHT_BYTES
    tape_layout = pay in ("weights", "weights16") and not fine_first
    if pay == "resident":
        upgrade = fine_patch
    elif tape_layout:
        assert kb == 8
        upgrade = 512 * 4 + 512 + 16 + weight_tape_bytes
    else:
        upgrade = fine_patch + reread
    raw_cost = RAW_PAGE_BYTES
    bill_raw = RAW_PAGE_BYTES + 8 * 12
    bill_upgrade = upgrade + 8 * 12
    # Both arms retain identical current operands and billed coefficient tapes.
    # Hardware occupancy is separate and is not assumed in cost-spill.
    panel_bytes = (precision * 512 + PAGE_HEADER_BYTES) * pages
    common = panel_bytes + row["dense"] - RAW_PAGE_BYTES * pages
    if tape_layout:
        common += weight_tape_bytes * pages
    # In the K8 layout, V fine residual row/op bounds are few bytes
    # and B is unchanged. The extra control can use those known coefficients.
    known_fine = mode == "virtual-known"
    if known_fine:
        common += 16 * pages
    common += 12 * 4 * pages + 4 * pages  # A/B tape writes and page directory.
    # Stored coarse and fine planes coexist. Raw suffix writes are shared with dense.
    append = TAIL_BYTES_PER_ROW + (
        RAW_PAGE_BYTES + 12 * 512 + PAGE_HEADER_BYTES + FINE_HEADER_BYTES
    ) // 32
    if fine_first:
        append = TAIL_BYTES_PER_ROW + (RAW_PAGE_BYTES + 12 * 512 + PAGE_HEADER_BYTES) // 32
    output_bytes = 6 * 128 * 2
    base_append = TAIL_BYTES_PER_ROW
    common += output_bytes
    raw_reads = 0
    selection = 0
    remaining_touches = 0
    planned = None
    stages = []
    stop = rounds = 0
    forecast_view = "known" if known_fine else "predicted"
    initial = np.arange(pages)
    # A single seed batch can request true pages with the largest initial
    # coarse influence. Either selector can use this same prefix.
    batch = (pages + groups - 1) // groups
    if seed:
        initial_scores, _, head_count = score_state(
            state, initial, levels, a, b, forecast_view, (1., 1.), rule,
            cut, (value_scale, max_norm), (bill_upgrade, bill_raw))
        seed_len = min(pages, batch * seed)
        planned = np.lexsort((initial, -initial_scores))[:seed_len]
        selection += 8 * head_count * pages
    if mode in ("one-order", "all-fine"):
        ranking, actions, head_count = score_state(
            state, initial, levels, a, b, "actual" if fine_first else forecast_view,
            (1., 1.) if fine_first else ratio, rule,
            cut, (value_scale, max_norm), (bill_upgrade, bill_raw))
        if fine_first:
            actions = np.full(pages, 2, dtype=np.int8)
        delayed = initial[actions == 1]
        _, yt0, _, active0 = as_bf16_output(state, value_scale, max_norm)
        active0 = active0 if active0.any() else np.ones_like(active0)
        f = (a[0] * ratio[0] + yt0[:, None] * b[0] * ratio[1]) / state[0][:, None]
        after_upgrade = f[active0].max(axis=0) / bill_raw
        after_upgrade = np.minimum(after_upgrade, np.nextafter(ranking, -np.inf))
        candidates = np.r_[initial, delayed]
        actions = np.r_[actions, np.full(len(delayed), 2, dtype=np.int8)]
        priority = np.r_[ranking, after_upgrade[delayed]]
        ranked_actions = np.lexsort((candidates, -actions, -priority))
        todo = np.c_[candidates[ranked_actions], actions[ranked_actions]]
        selection += 8 * head_count * pages
    while True:
        y, _, pressure, active = as_bf16_output(state, value_scale, max_norm)
        if not active.any():
            break
        available = np.flatnonzero(levels < 2)
        if not len(available):
            raise ArithmeticError(f"All exact with active guard {pressure}")
        if mode in ("one-order", "all-fine"):
            selected = []
            seen = set()
            for page, action in todo:
                if len(selected) == batch or page in seen:
                    break
                selected.append((page, action))
                seen.add(page)
            ids, destinations = np.asarray(selected).T
            todo = todo[len(selected):]
        elif planned is not None and stop < len(planned):
            ids = planned[stop:stop + batch]
            destinations = np.full(len(ids), 2, dtype=np.int8)
        else:
            ordinary = mode == "adaptive"
            simulated = state if ordinary else planned_state(base, a, b, levels, ratio, known_fine)
            ranking, actions, head_count = score_state(
                simulated, available, levels, a, b,
                "actual" if ordinary else forecast_view, ratio, rule,
                cut, (value_scale, max_norm), (bill_upgrade, bill_raw))
            chosen = np.lexsort((available, -ranking))[:batch]
            ids, destinations = available[chosen], actions[chosen]
            selection += 8 * head_count * len(available)
            remaining_touches += len(available)
        exact_count = int(np.count_nonzero(destinations == 2))
        reads = np.count_nonzero(destinations == 1)
        fresh_fines += int(reads)
        raw_reads += exact_count
        rounds += 1
        stop += len(ids)
        stages.extend(zip(ids.tolist(), destinations.tolist()))
        state = update(state, levels, ids, destinations, a, b, masses, upper_masses, nums, exact_e)
    actual = float(max(joint.norm(y - target)) / value_scale)
    assert actual <= pressure.max()
    if audit is not None:
        observed_upper = float(audit(y).max())
        assert observed_upper <= pressure.max()
    bytes_ = common + raw_reads * bill_raw + fresh_fines * bill_upgrade + append
    selected_bytes = selection + 4 * len(stages)
    spill = bytes_ + selected_bytes + 8 * remaining_touches
    spill += 16384 * ((pages + 31) // 32 + rounds)
    out = dict(exact=raw_reads, fine=fresh_fines, stages=len(stages), bytes=bytes_ + selected_bytes,
               resident_selection=bytes_ + 4 * pages, spill=spill, selection=selected_bytes,
               append=append, dense=row["dense"] + base_append + output_bytes, actual=actual,
               packed=min(row["packed_fixed"], row["packed_first"]) + base_append + output_bytes,
               rounds=rounds,
               bound=float(pressure.max()), order=hashlib.sha256(np.asarray(stages, dtype="<u2").tobytes()).hexdigest())
    if audit is not None:
        out["reference_upper"] = observed_upper
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("captures")
    parser.add_argument("--holdout", action="store_true")
    parser.add_argument("--bits", choices=("5+2", "5+3", "6+2","6+3", "7+3", "8+2", "8+3"), default="6+3")
    parser.add_argument("--i", type=int, default=-1)
    parser.add_argument("--first-slot", action="store_true")
    parser.add_argument("--cheap-actions", action="store_true")
    parser.add_argument("--value-weight-tape", action="store_true")
    parser.add_argument("--compact-weight-tape", action="store_true")
    parser.add_argument("--groups", type=int, default=32)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    kb, vb = map(int, args.bits.split("+"))
    joint.codec = nested_codec
    joint.serve = pinned_panel
    assert not (args.value_weight_tape or args.compact_weight_tape) or (kb == 8 and not args.cheap_actions)
    pay = "weights16" if args.compact_weight_tape else "weights" if args.value_weight_tape else (
        "resident" if args.cheap_actions else "reread")
    rules = ("max", "balanced")
    for row, query, k, v, length in joint.jobs(args.captures, args.holdout, args.i):
        if args.i >= 0 and row["i"] != args.i:
            continue
        if args.first_slot and row["i"] % 4 != 0:
            continue
        if args.i >= 0 or row["i"] % 4 == 0:
            coarse_header = joint.seal(k, v, length, kb, vb)
            fine_header = joint.seal(k, v, length, 8, 4)
        data = setup(query, k, v, length, coarse_header, fine_header, kb, args.compact_weight_tape)
        direct = setup(query, k, v, length, coarse_header, fine_header, kb, False) if args.compact_weight_tape else data
        audit = None
        if args.audit:
            from kv_cert_reference import dense_reference_bounds, reference_error_bounds
            reference = dense_reference_bounds(query, k, v)
            audit = lambda y: reference_error_bounds(y, reference)[1]
        policies = {}
        for rule in rules:
            for tag, ratio in (("low", (.35, .20)), ("mid", (.50, .33)),
                               ("high", (.65, .46)), ("raw", (1., 1.))):
                if kb == 8:
                    ratio = (ratio[0], 1.)
                categories = ("virtual", "adaptive", "one-order")
                if kb == 8 and tag == "low":
                    categories += ("virtual-known",)
                for category in categories:
                    for seed in ((0, 1) if category in ("virtual", "adaptive") else (0,)):
                        name = f"{rule}-{tag}-{category}-{seed}"
                        policies[name] = replay(
                            data, row, kb, vb, category, ratio, rule, pay,
                            args.groups, seed, 0., audit)
        policies["fine-direct"] = replay(
            direct, row, kb, vb, "all-fine", (1., 1.), "max", pay, args.groups, 0, 0., audit)
        row.update(layout=args.bits, pay=pay, policies=policies)
        print(json.dumps(row, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
