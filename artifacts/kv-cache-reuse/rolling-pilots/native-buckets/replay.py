#!/usr/bin/env python3
"""Price two-level local key bounds on the authenticated PR #16 tape."""
import argparse
import heapq
import json
import math
from pathlib import Path
import sys

import numpy as np

REPO = Path.cwd()
PILOT = REPO / "artifacts/kv-cache-reuse/rolling-pilots/projection"
sys.path.insert(0, str(PILOT))
import replay_projection as prior

prior.imports(REPO)
from kv_cert_intervals import distance_upper
from live_clock import stat_test

ref = prior.ref
D, PAGE, LEAF, LINE, ROW = ref.D, ref.PAGE, ref.B, ref.LINE, ref.ROW
GRID = ref.GRID
END = len(GRID)
GROUPS = D // 8
RECORD = np.dtype([
    ("center", "u1", D // 2), ("radii", "<f2", GROUPS),
    ("exponent", "<i2"), ("members", "<u2"), ("padding", "V28"),
])
BITS = 1 << np.arange(LEAF, dtype=np.uint16)
assert RECORD.itemsize == LINE


def record(keys, members):
    """Pack an exact decoded center and an upper bound on every block radius."""
    center = keys.mean(axis=1)
    peak = np.abs(center).max(axis=1)
    exponent = np.where(peak == 0, 0, np.frexp(peak / 7)[1])
    codes = np.clip(np.rint(np.ldexp(center, -exponent[:, None])), -7, 7).astype(np.int8)
    decoded = np.ldexp(codes.astype(np.float64), exponent[:, None])
    radii = distance_upper(keys.reshape(*keys.shape[:2], GROUPS, 8),
                           decoded.reshape(-1, 1, GROUPS, 8)).max(axis=1)
    packed = np.zeros(len(keys), dtype=RECORD)
    nibble = codes.astype(np.uint8) & 15
    packed["center"] = nibble[:, ::2] | (nibble[:, 1::2] << 4)
    packed["radii"] = prior.outward_half(radii, True)
    packed["exponent"], packed["members"] = exponent, members
    return packed


def split(keys):
    """Return two local memberships per chronological 16-row block."""
    rows = keys.reshape(-1, LEAF, D)
    blocks = np.arange(len(rows))
    a = rows[blocks, np.sum((rows - rows[:, :1]) ** 2, axis=-1).argmax(axis=1)]
    b = rows[blocks, np.sum((rows - a[:, None]) ** 2, axis=-1).argmax(axis=1)]
    order = np.argsort(np.einsum("bid,bd->bi", rows, b - a), axis=1, kind="stable")
    order = order.reshape(-1, 2, LEAF // 2)
    subsets = rows[blocks[:, None, None], order].reshape(-1, LEAF // 2, D)
    members = BITS[order].sum(axis=-1, dtype=np.uint16).ravel()
    return subsets, members


class Writer:
    def __init__(self):
        self.pages = bytearray()
        self.buckets = bytearray()
        self.pool = 0
        self.vmax = 0.

    def advance(self, keys, values, end):
        assert self.pool < end and end % PAGE == self.pool % PAGE == 0
        added = end - self.pool
        for start in range(self.pool, end, PAGE):
            key = prior.decode(keys[start:start + PAGE])
            self.pages.extend(record(key[None], 0).tobytes())
            self.buckets.extend(record(*split(key)).tobytes())
            norm = prior.norm_bounds(prior.decode(values[start:start + PAGE]))[1]
            self.vmax = max(self.vmax, float(norm.max()))
        self.pool = end
        new_records = added // PAGE + 2 * added // LEAF
        return dict(pool=end, new_rows=added, index_writes_B=new_records * LINE,
                    direct_key_writes_B=added * ROW, standalone_extra_key_input_B=added * ROW,
                    standalone_extra_value_input_B=added * ROW,
                    common_norm_write_B=added // PAGE * LINE,
                    index_resident_B=len(self.pages) + len(self.buckets),
                    direct_key_resident_B=end * ROW,
                    region_stream_sha256=prior.sha(self.pages),
                    bucket_stream_sha256=prior.sha(self.buckets))


def cap_scores(q, qnorm, packed):
    """Use blockwise Cauchy–Schwarz after decoding the transferred records."""
    codes = np.empty((len(packed), D), dtype=np.int8)
    codes[:, ::2] = packed["center"] & 15
    codes[:, 1::2] = packed["center"] >> 4
    codes = np.where(codes >= 8, codes - 16, codes)
    center = np.ldexp(codes.astype(np.float64), packed["exponent"][:, None])
    radii = packed["radii"].astype(np.float64)
    products = prior.up(qnorm[:, None] * radii)
    residual = prior.pos_sum(products)[1]
    return prior.up(prior.scores(q, center)[1] + prior.up(residual * prior.inv_sqrt(D)[1]))


class Bounds:
    def __init__(self, writer, q, grant):
        self.writer, self.q, self.grant = writer, q, grant
        self.norms = prior.norm_bounds(q.reshape(len(q), GROUPS, 8))[1]
        packed = np.frombuffer(bytes(writer.pages), dtype=RECORD)
        self.pages = cap_scores(q, self.norms, packed) if grant is None else grant[0].copy()
        self.fine = {}

    def block(self, idx):
        if idx not in self.fine:
            start = 2 * idx * LINE
            packed = np.frombuffer(bytes(self.writer.buckets[start:start + 2 * LINE]), dtype=RECORD)
            caps = (cap_scores(self.q, self.norms, packed) if self.grant is None
                    else self.grant[1][:, 2 * idx:2 * idx + 2])
            inherited = self.pages[:, idx // (PAGE // LEAF), None]
            masks = tuple(map(int, packed["members"]))
            assert masks[0] ^ masks[1] == (1 << LEAF) - 1
            self.fine[idx] = np.minimum(inherited, caps), masks
        return self.fine[idx]


class RawKeys:
    def __init__(self, q, words, m):
        self.q, self.words = q, words
        self.paid = np.zeros(len(words), dtype=bool)
        self.lo, self.hi, self.nominal = np.full((3, len(q), len(words)), np.nan)
        self.best = np.full(len(q), -np.inf)
        self.tie_rows = self.peak_rows = 0
        self.fetch(np.arange(m, len(words)))

    def fetch(self, ids):
        fresh = ids[~self.paid[ids]]
        if len(fresh):
            decoded = prior.decode(self.words[fresh])
            self.lo[:, fresh], self.hi[:, fresh] = prior.scores(self.q, decoded)
            self.nominal[:, fresh] = self.q @ decoded.T / math.sqrt(D)
            self.best = np.maximum(self.best, self.lo[:, fresh].max(axis=1))
            self.paid[fresh] = True
            self.peak_rows = max(self.peak_rows, len(fresh))


def funded_pivot(keys, bounds):
    winners = []
    for head in range(len(keys.q)):
        queue = [(-float(cap), 0, page) for page, cap in enumerate(bounds.pages[head])]
        heapq.heapify(queue)
        while queue and -queue[0][0] >= keys.best[head]:
            _, kind, addr = heapq.heappop(queue)
            if kind == 0:
                for idx in range(addr * PAGE // LEAF, (addr + 1) * PAGE // LEAF):
                    caps, _ = bounds.block(idx)
                    for part in range(2):
                        if caps[head, part] >= keys.best[head]:
                            heapq.heappush(queue, (-float(caps[head, part]), 1, 2 * idx + part))
            else:
                idx, part = divmod(addr, 2)
                _, members = bounds.block(idx)
                selected = np.flatnonzero(BITS & members[part])
                keys.fetch(idx * LEAF + selected)
        ids = np.flatnonzero(keys.paid & (keys.hi[head] >= keys.best[head]))
        assert len(ids)
        if len(ids) > 1:
            # The replay retains score intervals, so exact tie resolution rebuys these rows.
            keys.tie_rows += len(ids)
            dots = np.concatenate([b[0] for _, b in prior.exact_dots(
                keys.q[head:head + 1], prior.decode(keys.words[ids]))])
            ids = ids[[np.argmax(dots)]]
        winners.extend(ids.tolist())
    win = np.arange(len(keys.q)), winners
    return keys.nominal[win], keys.lo[win], winners


def subnodes(clock, width):
    pending = list(reversed(clock.partition))
    while pending:
        node = pending.pop()
        if node[1] == width:
            yield node
        else:
            pending.extend(reversed(clock.children(node)))


def upper_weights(caps, pivot_lo):
    shifted = np.minimum(0., prior.up(caps - pivot_lo[:, None]))
    upper = np.ones_like(shifted)
    neg = shifted < 0.
    upper[neg] = np.minimum(1., prior.exp_bounds(shifted[neg], shifted[neg])[1])
    return upper


def sample_adaptively(keys, bounds, values, m, shift, pivot_lo, seed, vmax):
    h = len(keys.q)
    clock = ref.ClockForest(ref.dyadic_roots(m), seed)
    live = np.ones(h, dtype=bool)
    levels = np.full(h, END)
    anchors = [None] * h
    marks = np.zeros(m)
    w = np.zeros((h, m))
    entries = np.full((h, m), END, dtype=np.uint16)
    heavy_at_stop = np.zeros((h, m), dtype=bool)
    tail = prior.decode(values[m:])
    tail_w = np.exp(keys.nominal[:, m:] - shift[:, None])
    known = list(zip(tail_w.sum(axis=1), tail_w @ tail,
                     tail_w @ np.einsum("ij,ij->i", tail, tail)))
    out = np.empty((h, D))
    retained_values = {}
    todo, path = [], []
    page_weights = upper_weights(bounds.pages, pivot_lo)
    peak_frontier = queue_tests = stale = 0

    def queue(node, limits, leaf=None):
        nonlocal peak_frontier, queue_tests
        start, width = node
        if leaf is not None:
            # The clock address stays chronological even when key buckets interleave.
            span = ((1 << width) - 1) << (start % LEAF)
            choices = [j for j, mask in enumerate(leaf[1]) if span & mask]
            limits = leaf[0][:, choices].max(axis=1)
        mark = -math.expm1(-clock.clock[node])
        earliest = np.searchsorted(-GRID, -prior.up(limits / mark), side="left")
        future = int(earliest[live].min())
        queue_tests += 1
        if future < END:
            heapq.heappush(todo, (future, start, width, earliest, limits, leaf))
            peak_frontier = max(peak_frontier, len(todo))

    for start, width in subnodes(clock, PAGE):
        queue((start, width), page_weights[:, start // PAGE])
    for level, threshold in enumerate(GRID):
        proposed = []
        while todo and todo[0][0] <= level:
            _, start, width, earliest, limits, leaf = heapq.heappop(todo)
            future = int(earliest[live].min())
            if future > level:
                if future < END:
                    heapq.heappush(todo, (future, start, width, earliest, limits, leaf))
                stale += 1
            elif width == LEAF and leaf is None:
                caps, masks = bounds.block(start // LEAF)
                leaf = upper_weights(caps, pivot_lo), masks
                queue((start, width), limits, leaf)
            elif width > 1:
                for child in clock.children((start, width)):
                    queue(child, limits, leaf)
            else:
                proposed.append(start)
        if proposed:
            ids = np.asarray(proposed, dtype=np.int64)
            assert not np.any(marks[ids])
            keys.fetch(ids)
            marks[ids] = [-math.expm1(-clock.clock[i, 1]) for i in proposed]
            w[:, ids] = np.exp(keys.nominal[:, ids] - shift[:, None])
            entries[:, ids] = np.searchsorted(-GRID, -(w[:, ids] / marks[ids]), side="left")
        for head in np.flatnonzero(live):
            hit = np.flatnonzero(entries[head] <= level)
            weights = w[head, hit]
            heavy = weights >= threshold
            new = [int(i) for i in hit if i not in retained_values]
            if new:
                retained_values.update(zip(new, prior.decode(values[new])))
            v = np.asarray([retained_values[i] for i in hit]).reshape(-1, D)
            v2 = np.einsum("ij,ij->i", v, v)
            first = np.column_stack((entries[head, hit], marks[hit]))
            accepted, issued, anchors[head] = stat_test(
                level, known[head], GRID, vmax, ~heavy, heavy, weights, v, v2,
                anchors[head], first)
            path.append((head, level, hit, hit[heavy]))
            if accepted:
                live[head] = False
                levels[head] = level
                heavy_at_stop[head, hit[heavy]] = True
                out[head] = issued
        if not live.any():
            break
    assert not live.any(), "The pinned scope expects no dense-completion call"
    entries = np.where(entries <= levels[:, None], entries, END)
    value_ids = np.asarray(sorted(retained_values), dtype=np.int64)
    scratch = dict(
        key_score_and_mask_arrays_B=sum(a.nbytes for a in (keys.lo, keys.hi, keys.nominal, keys.paid)),
        sample_arrays_B=sum(a.nbytes for a in (marks, w, entries, heavy_at_stop, tail, tail_w, out)),
        retained_hit_value_payload_B=len(value_ids) * D * 8,
        cap_and_members_payload_B=bounds.pages.nbytes + page_weights.nbytes +
        sum(cap.nbytes + 4 for cap, _ in bounds.fine.values()),
        clock_payload_B=24 * len(clock.clock),
        frontier_payload_B=64 * peak_frontier)
    work = dict(clock_states=len(clock.clock), address_uniform_draws=len(clock.clock),
                cap_queue_tests=queue_tests, stale_queue_entries=stale,
                peak_frontier_entries=peak_frontier, peak_batch_key_rows=keys.peak_rows,
                scratch=scratch, scratch_round_trip_model_B=2 * sum(scratch.values()))
    return levels, entries, heavy_at_stop, out, path, marks, value_ids, work


def live_caps(writer, upper):
    h, m = upper.shape
    packed = np.frombuffer(writer.buckets, dtype=RECORD)
    members = (packed["members"][:, None] & BITS).reshape(-1, 2, LEAF)
    by_leaf = upper.reshape(h, -1, 1, LEAF)
    fine = np.where(members[None] != 0, by_leaf, -np.inf).max(axis=3).reshape(h, -1)
    return upper.reshape(h, m // PAGE, PAGE).max(axis=2), fine


def run_query(writer, q, k, v, source, published):
    m, n = source["m"], source["n"]
    k, v = k[:n], v[:n]
    ident = tuple(source[f] for f in ("model", "workload", "nominal", "layer", "group", "position"))
    seed = ref.seed_for(ident, 0)
    baseline = source["replicas"][0]
    trace = source["tree"]["box_paid_pivot"]["addressed_clock"]
    expected = dict(first_entry_sha256=trace["first_entry_sha256"],
                    heavy_sha256=trace["exact_heavy_sha256"],
                    union_sha256=baseline["stops"]["entry"]["union_sha256"])
    # Dense truth is available to the verifier and to each explicitly granted input.
    # The paid arm receives no dense arrays, stopping levels, or completed tape.
    dense_keys = prior.decode(k)
    dense = q @ dense_keys.T / math.sqrt(D)
    dense_lo, dense_hi = prior.scores(q, dense_keys)
    best = np.argmax(dense, axis=1)
    win = np.arange(len(q)), best
    exact_shift, shift_lo = dense[win], dense_lo[win]
    live = live_caps(writer, dense_hi[:, :m])
    tape = ref.ClockForest(ref.dyadic_roots(m), seed).complete(m)
    assert prior.sha(tape.astype("<f8").tobytes()) == baseline["shared_mark_sha256"]
    weights = np.exp(dense - exact_shift[:, None])
    truth_entries = np.searchsorted(-GRID, -(weights[:, :m] / tape), side="left")
    dense_values = prior.decode(v)
    z = weights.sum(axis=1)
    exact_y = (weights @ dense_values) / z[:, None]
    scale = np.sqrt((weights @ np.einsum("ij,ij->i", dense_values, dense_values)) / z)
    modes = {}
    for mode in ("paid", "pivot_grant", "live_bounds_grant"):
        keys = RawKeys(q, k, m)
        bounds = Bounds(writer, q, live if mode == "live_bounds_grant" else None)
        if mode == "pivot_grant":
            shift, lower = exact_shift.copy(), shift_lo.copy()
            winners = best.tolist()
        else:
            shift, lower, winners = funded_pivot(keys, bounds)
        pivot_paid = keys.paid[:m].copy()
        pivot_blocks = len(bounds.fine)
        assert np.array_equal(shift, exact_shift)
        levels, entry, heavy, out, path, marks, value_ids, work = sample_adaptively(
            keys, bounds, v, m, shift, lower, seed, writer.vmax)
        assert levels.tolist() == baseline["stops"]["entry"]["levels"]
        assert prior.transcript(entry, heavy) == expected
        reached = marks > 0
        assert np.array_equal(marks[reached], tape[reached])
        max_missing_ht = 0.
        for head, level, hits, heavy_ids in path:
            true = truth_entries[head] <= level
            omitted = true.copy()
            omitted[hits] = False
            max_missing_ht = max(max_missing_ht,
                                 float(np.maximum(weights[head, :m][omitted], GRID[level]).sum()))
            assert np.array_equal(hits, np.flatnonzero(true))
            assert np.array_equal(heavy_ids, np.flatnonzero(true & (weights[head, :m] >= GRID[level])))
        assert len(value_ids) == baseline["stops"]["entry"]["rows"]
        pool_paid = keys.paid[:m]
        header_B = (m // PAGE + 2 * len(bounds.fine)) * LINE
        raw_B = int(pool_paid.sum()) * ROW
        reread_B = keys.tie_rows * ROW
        query_B = header_B + raw_B + (n - m) * ROW + reread_B
        modes[mode] = dict(
            funded_pivot_rows=int(pivot_paid.sum()), funded_pivot_winners=winners,
            tie_rows_reread=keys.tie_rows, pivot_bucket_lines=2 * pivot_blocks,
            distinct_sample_proposals=int(reached.sum()), exact_sample_rows=len(value_ids),
            raw_pool_rows_purchased=int(pool_paid.sum()), raw_pool_read_B=raw_B,
            region_lines=m // PAGE, bucket_lines=2 * len(bounds.fine),
            index_B=header_B, raw_query_K_B=query_B, raw_tie_reread_B=reread_B,
            common_tail_K_B=(n - m) * ROW, common_sample_plus_tail_V_B=(len(value_ids) + n - m) * ROW,
            common_value_norm_read_B=LINE, level_head_checks=len(path),
            transcript=expected, stops=levels.tolist(), max_missed_sample_HT_mass=max_missing_ht,
            max_missed_sample_count=0, dense_RMS_error=(np.linalg.norm(out - exact_y, axis=1) / scale).tolist(),
            unopened_ordinary_mass_fraction=(weights[:, :m][:, ~pool_paid].sum(axis=1) / z).tolist(),
            key_address_mask=prior.mask_text(pool_paid), work=work)
    signed, _, layout = prior.physical_signed(k, q, m, tape, levels, expected)
    assert signed["total_K_B"] == published["paid_signed"]["total_K_B"]
    for arm in modes.values():
        mask = np.unpackbits(np.frombuffer(prior.base64.b64decode(arm["key_address_mask"]), dtype="u1"),
                             bitorder="little")[:m].astype(bool)
        arm["signed_random_query_ledger_K_B"] = arm["index_B"] + ref.key_bill(
            mask, n - m, layout)["signed_lines_B"] + arm["raw_tie_reread_B"]
        arm["margin_to_signed_reader_B"] = signed["total_K_B"] - arm["raw_query_K_B"]
    qnorm = prior.norm_bounds(q.reshape(len(q), GROUPS, 8))[1]
    coarse_upper = cap_scores(q, qnorm, np.frombuffer(writer.pages, dtype=RECORD))
    fine_upper = cap_scores(q, qnorm, np.frombuffer(writer.buckets, dtype=RECORD))
    assert np.all(coarse_upper >= live[0]) and np.all(fine_upper >= live[1])
    return dict(offset=source["offset"], position=source["position"], pool=m, tail=n-m,
                signed_selective=signed, signed_full_mark_round_trip_B=16*m, arms=modes,
                region_slack_logits=prior.stats(coarse_upper - live[0]),
                bucket_slack_logits=prior.stats(fine_upper - live[1]),
                first_bucket_head0=dict(live=float(live[1][0, 0]), stored=float(fine_upper[0, 0])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assert prior.digest(args.capture) == prior.TEST_SHA
    source = REPO / prior.INDEX / "rows/smollm3/pg19-65536/layer_17.json.gz"
    rows = prior.read_json_gz(source)["rows"]
    published = PILOT / "projection-receipt.json"
    frozen = json.loads(published.read_text())["queries"]
    with np.load(args.capture, allow_pickle=False) as z:
        positions = z["query_positions"]
        q = prior.decode(z["q"][[0, -1], :4])
        k = z["k"][:, 0].copy()
        v = z["v"][:, 0].copy()
    assert len(positions) == 384 and positions[[0, -1]].tolist() == [r["position"] for r in rows]
    assert all(r["input_sha256"] == prior.TEST_SHA for r in rows)
    pools = ((positions + 1 - 64) // PAGE) * PAGE
    stages = np.unique(pools)
    assert stages.tolist() == list(range(rows[0]["m"], rows[1]["m"] + 1, PAGE))
    assert len(stages) == 4
    writer = Writer()
    writes, queries = [], []
    for step, pool in enumerate(stages.tolist()):
        fact = writer.advance(k, v, pool)
        fact["offset"] = int(np.flatnonzero(pools == pool)[0])
        writes.append(fact)
        if step in (0, 3):
            i = int(step == 3)
            receipt = run_query(writer, q[i], k, v, rows[i], frozen[i])
            queries.append(receipt)
            print("offset", rows[i]["offset"], "paid K", receipt["arms"]["paid"]["raw_query_K_B"],
                  "signed K", receipt["signed_selective"]["total_K_B"], flush=True)
    prior.save_json(args.output, dict(
        baseline="2e303809e9fbe9b1aa55c6bdba654558aacabc8d",
        source_sha256=prior.digest(Path(__file__)), raw_sha256=prior.TEST_SHA,
        native_tape_sha256=prior.digest(source), comparator_receipt_sha256=prior.digest(published),
        protocol_sha256=prior.digest(Path(__file__).with_name("protocol.md")),
        writer=writes, queries=queries,
        strict_paid_query_gate=all(row["arms"]["paid"]["margin_to_signed_reader_B"] > 0 for row in queries)))


if __name__ == "__main__":
    main()
