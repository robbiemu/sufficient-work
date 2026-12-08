"""Development endpoint probe for separately summarized query-anchor scores."""
import argparse
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, os.environ.get("K_BOUND_PACKET", "/private/tmp/k-bound-slack.YhyFIv"))
from exact_slack import prepared, prior, wire, ref, IDENTITY
from check_exact import terminal_payment, coded_payment

CALIBRATION = ("pg19-16384", "pg19-32768", "ruler-16384", "ruler-32768")
STRIDE = 48
QUANTILES = (0, .5, .9, .95, 1)
SCALE = math.sqrt(wire.D)
BOARD = (3.1728515625, 4.314453125), (1.0849609375, 2.662109375)


def capture_queries(path):
    with np.load(path, allow_pickle=False) as archive:
        return prior.decode(archive["q"][:, :4]), archive["query_positions"].tolist()


def extrema(scores, members):
    coarse = scores.reshape(len(scores), -1, wire.PAGE)
    fine = scores.reshape(len(scores), -1, 1, wire.LEAF)
    local = np.where(members[None], fine, -np.inf)
    return coarse, local


def capsule(represented, true, board):
    gap = represented - true
    return [
        dict(quantiles=np.quantile(r, QUANTILES).tolist(),
             fraction_at_raw_pass_grid=float(np.mean(r <= board[0])),
             fraction_at_signed_pass_grid=float(np.mean(r <= board[1])))
        for r in gap
    ]


def anchor_choice(q, bank, scaled):
    a = bank.transpose(1, 0, 2)
    c = np.einsum("hd,hbd->hb", q, a, optimize=True)
    sq = np.einsum("hbd,hbd->hb", a, a, optimize=True)
    s = np.maximum(0, c / sq) if scaled else np.ones_like(c)
    err = np.linalg.norm(q[:, None, :] - a * s[..., None], axis=2)
    best = err.argmin(axis=1)
    heads = np.arange(len(q))
    return a[heads, best], best, s[heads, best], err[heads, best]


def forecast(caps, members, lo, tape, stages, signed, comparators, directory=0, flat_stream=False):
    heads, n = lo.shape
    m = len(tape)
    proposed, pivot_rows, reached_blocks = terminal_payment(caps, members, lo.max(axis=1), tape, stages, m)
    bought = proposed | pivot_rows
    original_geometry = wire.LINE * (m // wire.PAGE + 2*int(reached_blocks.sum()))
    # Four distinct head-column streams are accessed. A value is 8 bytes
    # (FP32 outward max, FP32 outward unshifted sum) and stream begins aligned.
    # Geometry and membership lines already exist in the prior packets.
    coarse_lines = len(range(0, m // wire.PAGE, wire.LINE // 8))
    bucket_ids = np.flatnonzero(reached_blocks)[:, None] * 2 + np.arange(2)
    fine_lines = len(np.unique(bucket_ids // (wire.LINE // 8)))
    anchor_caps = heads * wire.LINE * (coarse_lines + fine_lines)
    extra = directory + (anchor_caps if flat_stream else 0)
    raw = original_geometry + extra + wire.ROW * (int(bought.sum()) + n - m)
    coded = original_geometry + extra + coded_payment(signed, bought, n - m)
    return dict(proposed_rows=int(proposed.sum()), pivot_rows=int(pivot_rows.sum()),
                paid_pool_rows=int(bought.sum()), summary_B=original_geometry,
                directory_B=directory, anchor_caps_B=anchor_caps if flat_stream else 0,
                raw_K_B=raw, signed_addresses_K_B=coded,
                comparators=comparators,
                paid_pool_sha256=prior.sha(bought.tobytes()))


def outward_f32_upper(x):
    y = x.astype(np.float32)
    y = np.where(y.astype(np.float64) < x, np.nextafter(y, np.float32(np.inf)), y)
    assert np.isfinite(y).all() and np.all(y >= x)
    return y.astype(np.float64)


def packet_center_radii(packed):
    codes = np.empty((len(packed), wire.D), dtype=np.int8)
    codes[:, ::2] = packed["center"] & 15
    codes[:, 1::2] = packed["center"] >> 4
    codes = np.where(codes >= 8, codes - 16, codes)
    return np.ldexp(codes.astype(np.float64), packed["exponent"][:, None]), packed["radii"].astype(np.float64)


def sound_residual(q, a, packed):
    # Endpoints here are input BF16 words. The measured magnitudes make the
    # subtraction exact in binary64, checked with a two-sum residual.
    r = q - a
    beta = r - q
    assert np.all((q - (r - beta)) + (-a - beta) == 0)
    rn = prior.norm_bounds(r.reshape(len(q), wire.GROUPS, 8))[1]
    center, radii = packet_center_radii(packed)
    residual = prior.pos_sum(prior.up(rn[:, None] * radii))[1]
    res = prior.up(prior.scores(r, center)[1] + prior.up(residual * prior.inv_sqrt(wire.D)[1]))
    return res


def sum_and_error(q_parts, a_parts, residual, sound=None):
    result, exact, part_gaps, diagnostics = [], [], [], []
    for j, (qt, at, rs) in enumerate(zip(q_parts, a_parts, residual)):
        qtmax, atmax, rsmax = qt.max(axis=-1), at.max(axis=-1), rs.max(axis=-1)
        qtotal = np.exp(qt).sum(axis=-1)
        atotal = np.exp(at).sum(axis=-1)
        granted_max = atmax + rsmax
        granted_total = atotal * np.exp(rsmax)
        exact.append((qtmax, qtotal))
        part_gaps.append((granted_max - qtmax, granted_total/qtotal))
        final = (granted_max, granted_total)
        if sound is not None:
            # Exact anchor scores may be one ulp higher than BLAS output.
            # Supply enclosing doubles and publish outward FP32 endpoints.
            # exp(-inf)=0 corresponds to membership holes only.
            u = sound[0][j]
            high = u.max(axis=-1)
            supported = np.isfinite(u)
            safe = np.where(supported, u, 0.)
            ue = np.where(supported, prior.exp_bounds(safe, safe)[1], 0.)
            sum_high = prior.pos_sum(ue)[1]
            high, sum_high = outward_f32_upper(high), outward_f32_upper(sum_high)
            radius = sound[1][j].reshape(high.shape)
            a_max = prior.up(high + radius)
            total = prior.up(sum_high * prior.exp_bounds(radius, radius)[1])
            assert np.all(a_max >= qtmax) and np.all(total >= qtotal)
            diagnostics.append((a_max - qtmax, total/qtotal))
            final = a_max, total
        result.append(final)
    h = len(q_parts[0])
    return [t.reshape(h, -1) for t, _ in result], [
        (a.reshape(h, -1), b.reshape(h, -1)) for a, b in part_gaps
    ], [(a.reshape(h, -1), b.reshape(h, -1)) for a, b in exact], [
        (a.reshape(h, -1), b.reshape(h, -1)) for a, b in diagnostics
    ]


def ordinary_controls(estimated, truth):
    # For each head provide the upper-to-true ratio of the sum over
    # all regions, and the weighted ratio on the lower half by true mass.
    # The ordering is a development control and never buys a selection.
    result = []
    for (_, bounds), (_, qsum) in zip(estimated, truth):
        order = np.argsort(qsum, axis=1)
        lowest = order[:, :len(order[0])//2]
        result.append(dict(total_ratio=(bounds.sum(axis=1)/qsum.sum(axis=1)).tolist(),
                           low_half_true_order_ratio=(
                               np.take_along_axis(bounds, lowest, axis=1).sum(axis=1)/
                               np.take_along_axis(qsum, lowest, axis=1).sum(axis=1)).tolist()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    archive = args.root / "pg19-65536" / "layer_17.npz"
    bank_by_capture = [capture_queries(args.root / name / "layer_17.npz") for name in CALIBRATION]
    full_bank = np.concatenate([item[0] for item in bank_by_capture])
    full_identity = [(name, i, p) for name, (q, ps) in zip(CALIBRATION, bank_by_capture) for i, p in enumerate(ps)]
    frozen_ids = np.flatnonzero([i % STRIDE == 0 for _, i, _ in full_identity])
    causal, positions = capture_queries(archive)
    results = []
    for seq, (writer, q, k, v, row, native, split, directed, seals) in enumerate(prepared(archive)):
        m = row["m"]
        h = len(q)
        board = (BOARD[0][seq], BOARD[1][seq])
        keydec = prior.decode(k)
        lo, hi = prior.scores(q, keydec)
        qlog = q @ keydec[:m].T / SCALE
        signed = prior.SignedPlan.encode(k[:m])
        comparators = {"split": split["paid_K_B"], "signed": split["signed_K_B"]}
        seed = ref.seed_for(tuple(row[name] for name in IDENTITY), 0)
        tape = ref.ClockForest(ref.dyadic_roots(m), seed).complete(m)
        assert prior.sha(tape.astype("<f8").tobytes()) == row["replicas"][0]["shared_mark_sha256"]
        stages = np.asarray(directed["stops"])
        ps = np.frombuffer(bytes(writer.pages), dtype=wire.RECORD)
        fs = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)
        members = ((fs["members"][:, None] & wire.BITS) != 0).reshape(-1, 2, wire.LEAF)
        baseline = forecast(wire.live_caps(writer, hi[:, :m]), members, lo, tape, stages, signed, comparators)
        assert baseline["raw_K_B"] == native["arms"]["live_bounds_grant"]["raw_query_K_B"]
        assert baseline["signed_addresses_K_B"] == native["arms"]["live_bounds_grant"]["signed_random_query_ledger_K_B"]
        print("live grant", row["offset"], baseline["raw_K_B"], baseline["signed_addresses_K_B"], flush=True)
        choices = [
            ("frozen32_nearest", full_bank[frozen_ids], [full_identity[i] for i in frozen_ids], False, True),
            ("frozen32_projected", full_bank[frozen_ids], [full_identity[i] for i in frozen_ids], True, False),
            ("full_external_nearest", full_bank, full_identity, False, False),
            ("full_external_projected", full_bank, full_identity, True, False),
        ]
        if seq == 1:
            choices += [
                ("prior_same_trace_nearest", causal[:-1], [("pg19-65536", i, p) for i, p in enumerate(positions[:-1])], False, False),
                ("prior_same_trace_projected", causal[:-1], [("pg19-65536", i, p) for i, p in enumerate(positions[:-1])], True, False),
            ]
        output = dict(offset=row["offset"], pool=m, suffix=len(k)-m, calibration_capture_names=CALIBRATION,
                      supported_slack_board_logits=dict(raw=board[0], signed_addresses=board[1]),
                      exact_live_grant=baseline, models={})
        for name, bank, identity, scaled, sound in choices:
            a, ids, alpha, err = anchor_choice(q, bank, scaled)
            scaled_a = a * alpha[:, None]
            alog = scaled_a @ keydec[:m].T / SCALE
            rlog = (q - scaled_a) @ keydec[:m].T / SCALE
            q_parts, a_parts, r_parts = [extrema(item, members) for item in (qlog, alog, rlog)]
            upper = rs = None
            if sound:
                upper = extrema(prior.scores(a, keydec[:m])[1], members)
                rs = [sound_residual(q, a, packed) for packed in (ps, fs)]
            cap, gaps, exact, sound_gaps = sum_and_error(
                q_parts, a_parts, r_parts, (upper, rs) if sound else None)
            # Nominal BLAS control: verify sampled optimistically within one
            # tiny cushion covering rank-128 FP64 evaluation on this scale.
            for x, (y, _) in zip(cap, exact):
                assert np.all(x + 2e-12 >= y)
            directory = int(len(bank) * h * wire.ROW)
            grant_max = tuple(prior.up(np.maximum(truth, truth + err) + 2e-12)
                              for (truth, _), (err, _) in zip(exact, gaps))
            estimated_grant = [(a + e, b * f) for (a, b), (e, f) in zip(exact, gaps)]
            record = dict(candidate_count_per_head=len(bank), selected=[identity[i] for i in ids],
                          scaled_alpha=alpha.tolist(), residual_l2=err.tolist(),
                          relative_l2=(err/np.linalg.norm(q, axis=1)).tolist(),
                          ideal_projected_cap_gaps={n: capsule(a+e, a, board)
                                                    for n, (a, _), (e, _) in zip(("seal","bucket"), exact, gaps)},
                          ideal_projected_region_weight_inflation=ordinary_controls(estimated_grant, exact),
                          ideal_projected_terminal_floor_zero_record_bytes=forecast(
                              grant_max, members, lo, tape, stages, signed, comparators))
            if sound:
                # Pay identical geometry whether using the original radial
                # cap outright or its minimum with the new anchor cap.
                pure = tuple(wire.cap_scores(q, prior.norm_bounds(q.reshape(len(q), wire.GROUPS, 8))[1],
                                             packed) for packed in (ps, fs))
                cap = tuple(np.minimum(p, c) for p, c in zip(pure, cap))
                record.update(sound_caps={
                    "fully_charged_terminal_from_granted_stops": forecast(cap, members, lo, tape, stages,
                                                                       signed, comparators, directory, True),
                    "sound_region_gaps": {n: capsule(c, a, board)
                                          for n, c, (a, _) in zip(("seal","bucket"), cap, exact)},
                    "sound_anchor_weight_inflation": ordinary_controls(
                        [(a + e, b * f) for (a, b), (e, f) in zip(exact, sound_gaps)], exact),
                    "cold_prefix_read_if_standalone_B": m * wire.ROW,
                    "cold_initial_directory_publish_B": directory,
                    "cold_resident_anchor_cap_B": len(bank) * h * wire.LINE * (
                        len(range(0, m//wire.PAGE, wire.LINE//8)) +
                        len(range(0, 2*m//wire.LEAF, wire.LINE//8))),
                    "append_anchor_cap_logical_B_per_128": len(bank) * h * 8 * (
                        1 + 2*wire.PAGE//wire.LEAF),
                    "append_anchor_cap_line_write_B_per_128": len(bank) * h * wire.LINE * 2,
                    "append_anchor_cap_read_modify_write_extra_read_B_per_misaligned_128": len(bank) * h * wire.LINE,
                    "anchor_dots_per_new_key": h*len(bank)
                })
            print(name, record["relative_l2"], "raw grant floor",
                  record["ideal_projected_terminal_floor_zero_record_bytes"]["raw_K_B"],
                  "signed grant floor", record["ideal_projected_terminal_floor_zero_record_bytes"]["signed_addresses_K_B"],
                  "sound", record.get("sound_caps", {}).get("fully_charged_terminal_from_granted_stops"), flush=True)
            output["models"][name] = record
        results.append(output)
        prior.save_json(args.out, results)


if __name__ == "__main__":
    main()
