"""Paid 3-bit native row boxes, plus exact coverage and signed ledgers."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

PACKET = Path.cwd() / "artifacts/kv-cache-reuse/rolling-pilots/native-buckets"
sys.path.insert(0, str(PACKET))
import replay as wire
from kv_cert_intervals import box_scores

prior = wire.prior
ref = wire.ref
D, PAGE, LEAF, LINE, ROW = wire.D, wire.PAGE, wire.LEAF, wire.LINE, wire.ROW
BITS = 3
BINS = 1 << BITS
HEADER_B = 2 * ROW
CODE_ROW_B = D * BITS // 8
SEAL_B = HEADER_B + PAGE * CODE_ROW_B
MASKS = tuple(1 << j for j in range(LEAF))
BIT_INDEX = np.arange(BITS, dtype=np.uint8)
assert SEAL_B % LINE == 0


def endpoints(low, high):
    # Every transmitted endpoint is exact BF16. Multiplication by an
    # integer <=8 and a power of two is exact in binary64 on finite BF16.
    # Each internal cutpoint therefore has only the final addition to enclose.
    threshold = np.arange(BINS + 1, dtype=np.float64)[:, None]
    inside = np.ldexp(low * (BINS - threshold), -BITS) + np.ldexp(high * threshold, -BITS)
    return inside


def boxes(header, data):
    low, high = prior.decode(np.frombuffer(header, dtype="<u2").reshape(2, D))
    raw_codes = np.frombuffer(data, dtype=np.uint8).reshape(PAGE, CODE_ROW_B)
    bits = np.unpackbits(raw_codes, axis=1, bitorder="little").reshape(PAGE, D, BITS)
    codes = (bits << BIT_INDEX).sum(axis=2, dtype=np.uint8)
    cuts = endpoints(low, high)
    cc = np.arange(D)[None, :]
    # The outside endpoints are exact. Guard the rounded sum at each internal cut.
    ell = np.where(codes == 0, low, prior.down(cuts[codes, cc]))
    high = np.where(codes == BINS-1, high, prior.up(cuts[codes + 1, cc]))
    return ell, high, codes


def encode(words):
    x = prior.decode(words)
    min_i, max_i = x.argmin(0), x.argmax(0)
    cols = np.arange(D)
    header = words[np.stack((min_i, max_i)), cols].astype("<u2").tobytes()
    low, high = prior.decode(np.frombuffer(header, dtype="<u2").reshape(2, D))
    cuts = endpoints(low, high)
    codes = (x[:, None, :] >= cuts[1:-1]).sum(axis=1, dtype=np.uint8)
    bits = ((codes[:, :, None] >> BIT_INDEX) & 1).reshape(PAGE, D * BITS)
    data = np.packbits(bits, axis=1, bitorder="little").tobytes()
    ell, high, decoded_codes = boxes(header, data)
    assert np.array_equal(codes, decoded_codes)
    assert np.all(ell <= x) and np.all(x <= high)
    return header + data


class Writer:
    def __init__(self):
        self.stream = bytearray()
        self.pool = 0
        self.vmax = 0.

    def advance(self, keys, values, end):
        assert self.pool < end and end % PAGE == self.pool % PAGE == 0
        added = end - self.pool
        for start in range(self.pool, end, PAGE):
            self.stream.extend(encode(keys[start:start+PAGE]))
            upper_v = prior.norm_bounds(prior.decode(values[start:start+PAGE]))[1]
            self.vmax = max(self.vmax, float(upper_v.max()))
        self.pool = end
        assert len(self.stream) == end // PAGE * SEAL_B
        return dict(
            pool=end, new_rows=added, index_writes_B=added//PAGE * SEAL_B,
            index_resident_B=len(self.stream), index_sha256=prior.sha(self.stream),
            raw_key_writes_B=added*ROW, raw_key_resident_B=end*ROW,
            fused_key_input_B=0, standalone_additional_key_reads_B=added*ROW,
            common_norm_store_lines_B=added//PAGE * LINE,
        )


class PaidRows:
    def __init__(self, writer, q):
        self.fine = {}
        shape = (len(q), writer.pool)
        self.lo, self.hi = np.empty(shape), np.empty(shape)
        self.lines = 0
        for start in range(0, writer.pool, PAGE):
            i = start // PAGE * SEAL_B
            header = bytes(writer.stream[i:i + HEADER_B])
            payload = bytes(writer.stream[i + HEADER_B:i + SEAL_B])
            self.lines += (len(header) + len(payload)) // LINE
            low, high, _ = boxes(header, payload)
            ell, upper = box_scores(q, low, high)
            self.lo[:, start:start + PAGE] = ell[0]
            self.hi[:, start:start + PAGE] = upper[1]
        assert self.lines * LINE == len(writer.stream)
        self.pages = self.hi.reshape(len(q), -1, PAGE).max(axis=2)

    def block(self, idx):
        if idx not in self.fine:
            start = idx * LEAF
            self.fine[idx] = self.hi[:, start:start + LEAF], MASKS
        return self.fine[idx]


def paid_pivot(keys, bounds, m):
    """Choose exact witnesses by descending upper, using suffix and box lower incumbents."""
    winners = []
    before = int(keys.paid[:m].sum())
    for head in range(len(keys.q)):
        low_floor = float(bounds.lo[head].max())
        candidates = np.flatnonzero(bounds.hi[head] >= max(low_floor, keys.best[head]))
        order = np.argsort(-bounds.hi[head, candidates], kind="stable")
        for row in candidates[order]:
            if bounds.hi[head, row] < max(low_floor, keys.best[head]):
                break
            keys.fetch(np.array([row]))
        ids = np.flatnonzero(keys.paid & (keys.hi[head] >= keys.best[head]))
        assert len(ids)
        if len(ids) > 1:
            keys.tie_rows += len(ids)
            dots = np.concatenate([
                b[0] for _, b in prior.exact_dots(keys.q[head:head+1], prior.decode(keys.words[ids]))
            ])
            ids = ids[[np.argmax(dots)]]
        winners.append(int(ids[0]))
    win = np.arange(len(keys.q)), winners
    assert before == 0
    return keys.nominal[win].copy(), keys.lo[win].copy(), winners


def run_query(writer, q, keys, values, row, previous):
    m, n = row["m"], row["n"]
    keys, values = keys[:n], values[:n]
    ident = tuple(row[k] for k in ("model", "workload", "nominal", "layer", "group", "position"))
    seed = ref.seed_for(ident, 0)
    base = row["replicas"][0]
    expected = previous["signed_selective"]["transcript"]

    # The paid path gets only measures of the serialized prefix, exact suffix
    # and what the pivot / adaptive clock walk explicitly buys.
    bounds = PaidRows(writer, q)
    raw = wire.RawKeys(q, keys, m)
    shift, shift_lo, winner = paid_pivot(raw, bounds, m)
    pivot_rows = raw.paid[:m].copy()
    tie_rows = raw.tie_rows
    levels, entries, heavy, out, path, seen_marks, value_ids, work = wire.sample_adaptively(
        raw, bounds, values, m, shift, shift_lo, seed, writer.vmax)

    # Dense scores, completed marks and recorded stop levels enter the audit here.
    dense_keys = prior.decode(keys)
    dense = q @ dense_keys.T / math.sqrt(D)
    truth_lo, truth_hi = prior.scores(q, dense_keys)
    assert np.all(bounds.lo <= truth_lo[:, :m]) and np.all(bounds.hi >= truth_hi[:, :m])
    assert np.array_equal(shift, dense.max(1))
    assert levels.tolist() == base["stops"]["entry"]["levels"]
    actual_marks = ref.ClockForest(ref.dyadic_roots(m), seed).complete(m)
    assert prior.sha(actual_marks.astype("<f8").tobytes()) == base["shared_mark_sha256"]
    truth_w = np.exp(dense - shift[:, None])
    truth_entries = np.searchsorted(-wire.GRID, -truth_w[:, :m] / actual_marks, side="left")
    assert prior.transcript(entries, heavy) == expected
    assert len(value_ids) == base["stops"]["entry"]["rows"]
    assert np.array_equal(seen_marks[seen_marks > 0], actual_marks[seen_marks > 0])
    for head, level, hit, heavies in path:
        true = truth_entries[head] <= level
        assert np.array_equal(hit, np.flatnonzero(true))
        assert np.array_equal(heavies, np.flatnonzero(true & (truth_w[head,:m] >= wire.GRID[level])))

    want = wire.upper_weights(bounds.hi, shift_lo)
    terminal = prior.up(want / actual_marks) >= wire.GRID[levels,None]
    grants = terminal.any(axis=0)
    assert np.array_equal(grants, seen_marks > 0)

    index_bytes = bounds.lines * LINE
    raw_union = raw.paid[:m]
    assert np.array_equal(raw_union, grants | pivot_rows)
    packed = ref.signed_model(keys[:m])
    packed_est = ref.key_bill(raw_union, n-m, packed)
    raw_pivot_only = (pivot_rows & ~grants).sum()
    signed_bytes = previous["signed_selective"]["total_K_B"]
    fixed_stop_raw_B = index_bytes + (int(grants.sum()) + n-m) * ROW
    full_raw_B = index_bytes + packed_est["raw_rows_B"] + tie_rows * ROW
    decoded = prior.decode(values)
    z = truth_w.sum(axis=1)
    exact = (truth_w @ decoded) / z[:,None]
    scale = np.sqrt((truth_w @ np.einsum("ij,ij->i", decoded, decoded)) / z)
    return dict(
        offset=row["offset"], pool=m, tail=n-m, stops=levels.tolist(),
        index_lines=bounds.lines, index_B=index_bytes,
        fixed_stop_pivot_grant_rows=int(grants.sum()), fixed_stop_pivot_grant_raw_B=fixed_stop_raw_B,
        paid_pivot_witness_rows=int(pivot_rows.sum()), paid_pivot_rows_outside_sampling=int(raw_pivot_only),
        exact_winning_rows=winner, tie_reread_rows=tie_rows, raw_rows_total=int(raw_union.sum()),
        signed_adaptive_B=signed_bytes, paid_raw_K_B=full_raw_B,
        paid_random_signed_repricing_K_B=index_bytes + packed_est["signed_lines_B"] + tie_rows*ROW,
        raw_win_margin_B=signed_bytes - full_raw_B,
        signed_cap_matched_native_K_B=previous["signed_selective"]["full_K_B"],
        common_sample_plus_tail_V_B=(len(value_ids) + n-m)*ROW, common_norm_read_B=LINE,
        exact_sampled_rows=len(value_ids), event_checks=len(path), first_entry_heavy_union=expected,
        shared_mark_sha256=base["shared_mark_sha256"],
        raw_row_address_mask_sha256=prior.sha(np.packbits(raw_union, bitorder="little").tobytes()),
        lower_score_min_room=float((truth_lo[:,:m] - bounds.lo).min()),
        upper_score_min_room=float((bounds.hi - truth_hi[:,:m]).min()),
        clock_states=work["clock_states"], peak_frontier=work["peak_frontier_entries"],
        base_work=work,
        RMS_error=(np.linalg.norm(out - exact, axis=1) / scale).tolist(),
        unopened_ordinary_mass=((truth_w[:,:m][:,~raw_union]).sum(axis=1) / z).tolist(),
    )


def main(capture, output):
    assert prior.digest(capture) == prior.TEST_SHA
    path = Path("artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz")
    rows = prior.read_json_gz(path)["rows"]
    receipt = json.loads((PACKET / "receipt.json").read_bytes())
    with np.load(capture, allow_pickle=False) as z:
        positions = z["query_positions"]
        queries = prior.decode(z["q"][[0,-1], :4])
        keys = z["k"][:,0].copy()
        values = z["v"][:,0].copy()
    pools = ((positions + 1 - 64) // PAGE) * PAGE
    stages = np.unique(pools)
    assert len(stages) == 4
    assert positions[0::383].tolist() == [row["position"] for row in rows]
    writer = Writer()
    writes, results = [], []
    for pool in stages:
        writes.append(writer.advance(keys, values, int(pool)))
        for q,row,previous in zip(queries,rows,receipt["queries"]):
            if pool == row["m"]:
                result = run_query(writer, q, keys, values, row, previous)
                results.append(result)
                print(json.dumps(result, sort_keys=True), flush=True)
    output.write_text(json.dumps(dict(capture_sha256=prior.TEST_SHA,
        source_receipt_sha256=prior.digest(PACKET / "receipt.json"),
        bits=BITS, index_B_per_row=SEAL_B//PAGE, writes=writes, results=results),
        indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("capture", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    main(args.capture, args.output)

