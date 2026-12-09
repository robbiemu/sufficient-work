"""Read selected per-head anchor records during the funded native walk."""
import argparse
import math
from pathlib import Path

import numpy as np

from screen import (CALIBRATION, SCALE, STRIDE, anchor_choice, capture_queries,
                    extrema, forecast, outward_f32_upper, packet_center_radii,
                    prepared, prior, ref, sound_residual, wire, IDENTITY)

from screen import terminal_payment

FIELD = np.dtype([("max", "<f4"), ("sum", "<f4")])
PER_LINE = wire.LINE // FIELD.itemsize


def anchor_records(upper, members):
    rows = []
    for by_region in extrema(upper, members):
        heads = len(by_region)
        upper_max = by_region.max(axis=-1).reshape(heads, -1)
        n = upper_max.shape[1]
        record = np.zeros((heads, (n + PER_LINE - 1) // PER_LINE * PER_LINE), dtype=FIELD)
        record["max"][:, :n] = outward_f32_upper(upper_max)
        terms = np.where(np.isfinite(by_region), prior.exp_bounds(by_region, by_region)[1], 0.)
        record["sum"][:, :n] = outward_f32_upper(prior.pos_sum(terms)[1].reshape(heads, -1))
        rows.append([r.tobytes() for r in record])
    return rows


class PaidAnchorBounds:
    """Same native geometry. The chosen anchor has one aligned stream per level."""
    def __init__(self, writer, q, a, records):
        self.writer, self.q, self.a = writer, q, a
        self.records = records
        self.lines = set()
        self.norms = prior.norm_bounds(q.reshape(len(q), wire.GROUPS, 8))[1]
        self.fine = {}
        self.page_sums, self.fine_sums = None, {}
        by_page = np.frombuffer(writer.pages, dtype=wire.RECORD)
        self.pages, self.page_sums = self._read(0, by_page, 0)

    def _read(self, level, layout, start):
        assert len(layout) > 0
        bounds = []
        for head, data in enumerate(self.records[level]):
            for line in range(start//PER_LINE, (start+len(layout)-1)//PER_LINE + 1):
                self.lines.add((level, head, line))
            bounds.append(np.frombuffer(data, dtype=FIELD, count=len(layout), offset=start*FIELD.itemsize))
        anchors = np.array(bounds)
        delta = sound_residual(self.q, self.a, layout)
        native = wire.cap_scores(self.q, self.norms, layout)
        cap = prior.up(anchors["max"] + delta)
        mass = prior.up(anchors["sum"] * prior.exp_bounds(delta, delta)[1])
        cap = np.minimum(native, cap)
        return cap, mass

    def block(self, idx):
        if idx not in self.fine:
            start = 2 * idx * wire.LINE
            packed = np.frombuffer(self.writer.buckets, dtype=wire.RECORD, count=2, offset=start)
            cap, self.fine_sums[idx] = self._read(1, packed, 2 * idx)
            inherited = self.pages[:, idx // (wire.PAGE // wire.LEAF), None]
            masks = tuple(map(int, packed["members"]))
            assert masks[0] ^ masks[1] == (1 << wire.LEAF) - 1
            self.fine[idx] = np.minimum(inherited, cap), masks
        return self.fine[idx]


def paid_replay(writer, q, k, v, source, native, split, directed, a, members, records, directory):
    lo, hi = prior.scores(q, prior.decode(k))
    m, n = source["m"], source["n"]
    keys = wire.RawKeys(q, k, m)
    bounds = PaidAnchorBounds(writer, q, a, records)
    shift, low, winners = wire.funded_pivot(keys, bounds)
    pivot_mask = keys.paid[:m].copy()
    pivot_fine_records = 2*len(bounds.fine)
    pivot_anchor_records = len(bounds.lines)
    assert np.array_equal(winners, np.argmax(q @ prior.decode(k).T / SCALE, axis=1))
    assert np.array_equal(lo.max(axis=1), low)
    seed = ref.seed_for(tuple(source[name] for name in IDENTITY), 0)
    levels, entries, heavy, out, path, marks, vals, work = wire.sample_adaptively(
        keys, bounds, v, m, shift, low, seed, writer.vmax)
    assert levels.tolist() == directed["stops"]
    assert prior.transcript(entries, heavy) == directed["transcript"]
    output_sha = prior.sha(out.astype("<f4").tobytes())
    assert output_sha == directed["output_sha256"]
    replay_bits = keys.paid[:m]
    data = dict(offset=source["offset"], stops=levels.tolist(), transcript=directed["transcript"],
                output_sha256=output_sha, proposal_rows=int(np.count_nonzero(marks)),
                pivot_rows=int(np.count_nonzero(pivot_mask)), pivot_fine_records=pivot_fine_records,
                pivot_anchor_records=pivot_anchor_records, exact_pivot_winners=winners,
                fine_records=2 * len(bounds.fine), anchor_records=len(bounds.lines),
                paid_pool_rows=int(replay_bits.sum()), ties=keys.tie_rows,
                paid_pool_sha256=prior.sha(replay_bits.tobytes()), work=work)
    geometry = (m//wire.PAGE + 2*len(bounds.fine)) * wire.LINE
    anchor = len(bounds.lines) * wire.LINE
    base = directory + geometry + anchor
    data.update(geometry_B=geometry, anchor_caps_B=anchor, directory_B=directory,
                raw_K_B=base + wire.ROW*(int(replay_bits.sum()) + n - m + keys.tie_rows),
                signed_addresses_K_B=base + ref.key_bill(replay_bits, n - m, ref.signed_model(k[:m]))["signed_lines_B"]
                + wire.ROW*keys.tie_rows, split_K_B=split["paid_K_B"], signed_K_B=split["signed_K_B"],
                common_V_B=wire.ROW*(len(vals) + n - m), common_norm_B=wire.LINE)
    return data


def geometry_with_global_radius(writer, fullkeys, members):
    ps = np.frombuffer(bytes(writer.pages), dtype=wire.RECORD)
    fs = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)
    from kv_cert_intervals import distance_upper
    page_centers, _ = packet_center_radii(ps)
    bucket_centers, _ = packet_center_radii(fs)
    dist_page = distance_upper(fullkeys.reshape(-1, wire.PAGE, wire.D), page_centers[:, None])
    pair_centers = bucket_centers.reshape(-1, 2, wire.D)
    dist_fine = distance_upper(fullkeys.reshape(-1, 1, wire.LEAF, wire.D), pair_centers[:, :, None])
    page_rad = outward_f32_upper(dist_page.max(axis=-1))
    fine_rad = outward_f32_upper(np.where(members, dist_fine, 0).max(axis=-1).ravel())
    return [(p, r) for p, r in ((ps, page_rad), (fs, fine_rad))]


def causal_control(writer, q, k, row, native, split, directed, a, members, directory):
    m, n = row["m"], row["n"]
    decoded = prior.decode(k)
    hi = prior.scores(a, decoded[:m])[1]
    lo, kp = prior.scores(q, decoded)
    caps, mass_caps = {}, {}
    geom = geometry_with_global_radius(writer, decoded[:m], members)
    qnorms = prior.norm_bounds(q.reshape(len(q), wire.GROUPS, 8))[1]
    residual = q-a
    rn = prior.norm_bounds(residual)[1]
    original_bounds = [wire.cap_scores(q, qnorms, packed) for packed, _ in geom]
    blocks = [(sound_residual(q, a, packed)) for packed, _ in geom]
    balls = []
    for packed, radius in geom:
        centers, _ = packet_center_radii(packed)
        uv = prior.scores(residual, centers)[1]
        balls.append(prior.up(uv + prior.up(prior.up(rn[:, None]*radius) * prior.inv_sqrt(wire.D)[1])))
    for name, d in (("blockwise_8d", blocks), ("min_blockwise_8d_and_global_ball", list(map(np.minimum, blocks, balls)))):
        cap, sums = [], []
        for r, upper, raw in zip(d, extrema(hi, members), original_bounds):
            h = len(r)
            anchor_upper = outward_f32_upper(upper.max(-1).reshape(h, -1))
            anchor_total = prior.pos_sum(prior.exp_bounds(upper, upper)[1])[1]
            anchor_total = outward_f32_upper(anchor_total.reshape(h, -1))
            cap.append(np.minimum(raw, prior.up(anchor_upper + r)))
            sums.append(prior.up(anchor_total * prior.exp_bounds(r, r)[1]))
        caps[name] = cap
        mass_caps[name] = sums

    tape = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for(
        tuple(row[name] for name in IDENTITY), 0)).complete(m)
    stages = np.asarray(directed["stops"])
    signed = prior.SignedPlan.encode(k[:m])
    comparators = {"split": split["paid_K_B"], "signed": split["signed_K_B"]}
    live_max = wire.live_caps(writer, kp[:, :m])
    true_exp = np.exp(q @ decoded[:m].T / SCALE)
    true_mass = [np.exp(by_part).sum(axis=-1).reshape(len(q), -1)
                 for by_part in extrema(q @ decoded[:m].T / SCALE, members)]
    result = {}
    for name, cap in caps.items():
        assert all(np.all(u + 1e-10 >= t) for u, t in zip(cap, live_max))
        f = forecast(cap, members, lo, tape, stages, signed, comparators, directory, True)
        p, d, _ = terminal_payment(cap, members, lo.max(axis=1), tape, stages, m)
        paid = p | d
        # Always use coarse anchors for a cheap disjoint ordinary bound.
        # The complete cap over each unopened part can be conservatively
        # left unchanged if there are also paid rows within a seal.
        unread = ~paid.reshape(-1, wire.PAGE)
        mass_by_seal = mass_caps[name][0]
        assert np.all(mass_by_seal >= true_mass[0])
        bound = mass_by_seal[:, unread.any(axis=-1)].sum(axis=1)
        actual_unread = np.where(unread[None], true_exp.reshape(len(q), -1, wire.PAGE), 0.).sum(axis=(1,2))
        f.update(summed_coarse_mass_ratios=(mass_by_seal.sum(axis=-1)/true_mass[0].sum(axis=-1)).tolist(),
                 unread_cap_to_actual_ratio=(bound/actual_unread).tolist(),
                 coarse_median_cap_gap=np.median(cap[0] - live_max[0], axis=1).tolist(),
                 fine_median_cap_gap=np.median(cap[1] - live_max[1], axis=1).tolist())
        result[name] = f
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    cal = []
    for name in CALIBRATION:
        arch = args.root / name / "layer_17.npz"
        manifest = arch.with_name("manifest.json")
        import json
        metadata = json.loads(manifest.read_bytes())
        assert prior.digest(arch) == metadata["layer_file_sha256"][arch.name]
        cal.append(capture_queries(arch)[0][::STRIDE])
    bank = np.concatenate(cal)
    test_arch = args.root / "pg19-65536" / "layer_17.npz"
    causal, positions = capture_queries(test_arch)
    result = []
    for writer, q, k, v, row, native, split, directed, seals in prepared(test_arch):
        h, m = len(q), row["m"]
        frame = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)
        members = ((frame["members"][:, None] & wire.BITS) != 0).reshape(-1, 2, wire.LEAF)
        a, ids, _, err = anchor_choice(q, bank, False)
        records = anchor_records(prior.scores(a, prior.decode(k[:m]))[1], members)
        row_result = dict(frozen_selected=ids.tolist(), chronological_replay=paid_replay(
            writer, q, k, v, row, native, split, directed, a, members, records, bank.size * 2))
        print(row["offset"], row_result["chronological_replay"]["raw_K_B"],
              row_result["chronological_replay"]["signed_addresses_K_B"], flush=True)
        if row["offset"] == 383:
            row_result["causal_controls"] = {}
            for lookback in (1, 8, 32, 383):
                candidates = causal[-lookback-1:-1]
                a, ids, _, err = anchor_choice(q, candidates, False)
                ps = np.asarray(positions)[-lookback-1:-1]
                prices = causal_control(writer, q, k, row, native, split, directed, a, members, candidates.size*2)
                row_result["causal_controls"][lookback] = dict(
                    prior_query_positions=ps[ids].tolist(), l2=err.tolist(), prices=prices)
                print("lookback", lookback, "prior positions", ps[ids].tolist(), "prices",
                      [(name, f["raw_K_B"], f["signed_addresses_K_B"], f["pivot_rows"]) for name, f in prices.items()],
                      flush=True)
        result.append(row_result)
        prior.save_json(args.out, result)


if __name__ == "__main__":
    main()
