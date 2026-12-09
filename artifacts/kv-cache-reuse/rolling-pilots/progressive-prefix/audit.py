import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np


progressive = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("subject", progressive / "progressive_rows.py")
subject = importlib.util.module_from_spec(spec)
spec.loader.exec_module(subject)
from kv_cert_intervals import box_scores

prior, ref = subject.prior, subject.ref
PAGE, ROW, LINE, D = subject.PAGE, subject.ROW, subject.LINE, subject.D
GRID = subject.GRID
BASE_B, FINE_B = subject.BASE_B, subject.FINE_B
BF16_WORDS = np.r_[np.arange(0xff7f,0x7fff,-1), np.arange(0x7f80)].astype("<u2")
BF16_VALUES = prior.decode(BF16_WORDS)
NIBBLE_BITS = 1 << np.arange(16)
FINE_STORE = "fine"
RANK_STORE = "rank"


def round_line(byte_count):
    return math.ceil(byte_count / LINE) * LINE


def codec_audit(writer, raw, n):
    bounds = [np.empty((n, D), dtype="f8") for _ in range(4)]
    starts, stops = (np.empty(n, dtype="i8") for _ in range(2))
    padding_bytes = 0
    payload_sizes = []
    padding_bits = 0
    fine_bits_equal_mid = 0
    for page in range(n // PAGE):
        base_start = page * BASE_B
        header_end = base_start + 2 * ROW
        fine_start = page * FINE_B
        rows = slice(page * PAGE, (page + 1) * PAGE)
        coarse = bytes(writer.base[header_end:base_start + BASE_B])
        bits = np.unpackbits(np.frombuffer(coarse, dtype="u1"), bitorder="little")
        code = (bits.reshape(PAGE, D, 3) * [1, 2, 4]).sum(axis=2)
        header = bytes(writer.base[base_start:header_end])
        lower_key, upper_key = prior.decode(np.frombuffer(header,dtype="<u2").reshape(2,D))
        values = prior.decode(raw[rows])
        assert np.array_equal(lower_key, values.min(0))
        assert np.array_equal(upper_key, values.max(0))
        a, b, bit = code / 8.0, (code + 1) / 8.0, (2 * code + 1) / 16.0
        low = np.where(code == 0, lower_key, np.nextafter((1-a)*lower_key+a*upper_key,-np.inf))
        high = np.where(code == 7, upper_key, np.nextafter((1-b)*lower_key+b*upper_key,np.inf))
        mid = (1-bit)*lower_key+bit*upper_key

        # A row contributes 16 bytes, and a line holds eight entire consecutive rows.
        fine = bytes(writer.fine[fine_start:fine_start + FINE_B])
        halves = np.unpackbits(np.frombuffer(fine,dtype="u1"),bitorder="little").reshape(PAGE,D)
        assert np.array_equal(halves, values >= mid)
        fine_bits_equal_mid += np.count_nonzero(values == mid)
        low4 = np.where(halves, np.nextafter(mid,-np.inf), low)
        high4 = np.where(halves, high, np.nextafter(mid,np.inf))
        for lo, hi in ((low, high), (low4, high4)):
            assert np.all(lo <= values) and np.all(values <= hi)
        for dest, box in zip(bounds, (low, high, low4, high4)):
            dest[rows] = box

        # Search a separately enumerated finite BF16 alphabet, with two zero words.
        first = np.searchsorted(BF16_VALUES, low, side="left")
        last = np.searchsorted(BF16_VALUES, high, side="right") - 1
        assert np.all(last >= first)
        widths = np.searchsorted(NIBBLE_BITS, last - first, side="right")
        row_size = (widths.sum(1) + 7) // 8
        local_stops = np.cumsum(row_size)
        local_starts = local_stops - row_size
        payload_sizes.extend(row_size.tolist())
        length = int(local_stops[-1])
        p0, p1 = writer.offsets[page:page + 2]
        assert p1 == p0 + round_line(length)
        assert p0 % LINE == 0
        stored = bytes(writer.rank[p0:p1])
        assert not any(stored[length:])
        padding_bytes += p1 - p0 - length
        starts[rows], stops[rows] = p0 + local_starts, p0 + local_stops

        bit_address = local_starts[:,None] * 8 + np.cumsum(widths, axis=1) - widths
        address = bit_address // 8
        data = np.frombuffer(stored + b"\0\0\0",dtype="u1").astype("u4")
        window = data[address] | (data[address+1] << 8) | (data[address+2] << 16)
        rank = (window >> (bit_address % 8)) & ((1 << widths) - 1)
        assert np.all(rank <= last - first)
        assert np.array_equal(BF16_WORDS[first + rank], raw[rows])

        remainder = widths.sum(1) % 8
        incomplete = remainder != 0
        assert np.all(data[local_stops[incomplete] - 1] >> remainder[incomplete] == 0)
        padding_bits += int(((8 - remainder) % 8).sum())
    changed = (starts // LINE) != ((stops - 1) // LINE)
    report = dict(rank_row_min_B=min(payload_sizes), rank_row_max_B=max(payload_sizes),
        rank_zero_B_rows=payload_sizes.count(0), rank_crossline_rows=int(np.count_nonzero(changed&(stops>starts))),
        rank_tail_padding_bytes=padding_bytes, rank_row_padding_bits=padding_bits,
        fine_exact_mids=fine_bits_equal_mid)
    return bounds, starts, stops, report


def count_lines(starts, ends, m, revealed):
    line_selector = np.zeros(math.ceil(ends[m-1] / LINE),dtype=bool)
    for first, last in zip(starts[:m][revealed], (ends[:m][revealed]-1)):
        if first <= last:
            line_selector[first // LINE:(last // LINE) + 1] = True
    return np.flatnonzero(line_selector)


def digest_lines(lines):
    return prior.sha(np.asarray(lines,dtype="<u4").tobytes())


def check_all(atlas, starts, ends, q, keys, positions, history, signed):
    margins = []
    near_gaps = []
    count = len(history)
    for offset in range(count):
        rec = history[offset]
        source = signed[offset]
        m, n = rec["pool"], rec["pool"]+rec["tail"]
        assert m == ((positions[offset] + 1 - 64) // PAGE) * PAGE
        assert n == positions[offset] + 1
        assert rec["signed_K_B"] == source["signed_query_B"]
        assert rec["stops"] == source["stop"]
        assert rec["transcript"] == source["transcript"]
        tape = ref.ClockForest(ref.dyadic_roots(m),
            ref.seed_for(("smollm3","pg19",65536,17,0,int(positions[offset])),0)).complete(m)
        assert prior.sha(tape.astype("<f8").tobytes()) == source["mark_sha256"]
        query, context = q[offset], keys[:n]
        lo, hi = prior.scores(query, context)
        winner = lo.argmax(axis=1)
        pivot_lower = lo.max(axis=1)
        assert np.array_equal((query @ context.T).argmax(1), winner)
        assert np.all((hi >= pivot_lower[:,None]).sum(1)==1)
        lower, upper = box_scores(query, atlas[0][:m], atlas[1][:m])
        assert np.all(lower[0] <= lo[:,:m]) and np.all(upper[1] >= hi[:,:m])
        fine = np.minimum(upper[1], box_scores(query,atlas[2][:m],atlas[3][:m])[1][1])
        assert np.all(fine >= hi[:,:m])
        piv = (upper[1] >= pivot_lower[:,None]).any(0)
        levels = GRID[rec["stops"]]
        selected = []
        for layer in (upper[1], fine):
            cap = np.minimum(0.0, prior.up(layer - pivot_lower[:,None]))
            weights = np.minimum(1.0, prior.exp_bounds(cap,cap)[1])
            quotient = prior.up(weights / tape)
            used = (quotient >= levels[:,None]).any(0)
            selected.append(used)
            near_gaps.append(float(np.min(np.abs(quotient-levels[:, None]) / levels[:,None])))
        coarse_mask, fine_mask = selected
        assert not np.any(fine_mask & ~coarse_mask)
        reveal = piv | fine_mask
        fine_lines = np.flatnonzero(coarse_mask.reshape(-1, LINE // (D//8)).any(1))
        rank_lines = count_lines(starts, ends, m, reveal)
        paid = m * (BASE_B // PAGE) + (len(fine_lines)+len(rank_lines))*LINE + round_line((m//PAGE+1)*8) + rec["tail"]*ROW
        assert rec["paid_K_B"] == paid
        assert rec["fine_B"] == len(fine_lines) * LINE
        assert rec["rank_B"] == len(rank_lines) * LINE
        assert rec["fine_line_ids_sha256"] == digest_lines(fine_lines)
        assert rec["rank_line_ids_sha256"] == digest_lines(rank_lines)
        assert rec["rank_row_mask_sha256"] == prior.sha(np.packbits(reveal,bitorder="little").tobytes())
        assert rec["coarse_proposals"] == int(coarse_mask.sum())
        assert rec["sample_proposals"] == int(fine_mask.sum())
        assert rec["rank_pool_rows"] == int(reveal.sum())
        assert rec["funded_pivot_rows"] == int(piv.sum())
        margins.append(rec["signed_K_B"]-paid)
        if (offset % 32) == 0:
            print("validated",offset,flush=True)
    print("directed-bound minimum relative threshold gap", float(min(near_gaps)), flush=True)
    return np.array(margins)


def summarize(history, receipts, margins):
    freeze = json.loads(Path("artifacts/kv-cache-reuse/rolling-generalization/freeze.json").read_bytes())
    cells = freeze["cells"]
    cell = next(rec for rec in cells if rec["id"]=="smollm3-pg19-65536")
    offsets = np.array(cell["offsets"])
    assert len(offsets) == 22
    paid = np.array([history[i]["paid_K_B"] for i in sorted(history)])
    signed = np.array([history[i]["signed_K_B"] for i in sorted(history)])
    difference = signed - paid
    assert np.array_equal(margins,difference)
    bf16 = np.array([(history[i]["pool"]+history[i]["tail"])*ROW for i in sorted(history)])
    directory_fused_writes = len(receipts["writer"][1:]) * LINE + round_line(8*(receipts["writer"][0]["pool"]//PAGE+1))
    candidate_matched_fused = sum(sum(stage[f"{key}_write_B"] for key in ("base","fine","rank"))
                                 for stage in receipts["writer"]) + directory_fused_writes
    native = json.loads((subject.PRIOR_PACKET/"receipt.json").read_bytes())
    comparator = [row["signed_selective"]["full_K_B"] - row["signed_selective"]["tail_B"]
                  for row in native["queries"]]
    for panel, idx in (("all", np.arange(len(paid))), ("freeze",offsets)):
        print(panel, dict(count=len(idx),wins=int((difference[idx]>0).sum()), paid_B=int(paid[idx].sum()),
            signed_B=int(signed[idx].sum()), gross_B=int(difference[idx].sum()), range_margin_B=[
                int(difference[idx].min()),int(difference[idx].max())],
            p95_B=np.quantile([paid[idx],signed[idx],bf16[idx]],.95,axis=1).tolist(),
            p95_pair_diff_B=float(np.quantile(difference[idx],.95)),
            worst_offset=int(idx[np.argmin(difference[idx])]), max_candidate_offset=int(idx[np.argmax(paid[idx])]),
            max_signed_offset=int(idx[np.argmax(signed[idx])]), avg_frac=float(paid[idx].sum()/signed[idx].sum())),
            flush=True)
    print("signed sealed backing cold and final", comparator)
    print("candidate fused full construction and append writes", candidate_matched_fused)
    print("candidate directory fused cold/all writes", round_line(8*(receipts["writer"][0]["pool"]//PAGE+1)),
        directory_fused_writes)


def main():
    assert len(sys.argv) == 2
    producer = progressive / "row_reader.py"
    capture = Path(sys.argv[1]).resolve()
    assert prior.digest(capture) == prior.TEST_SHA
    history = {r["offset"]:r for r in map(json.loads,(progressive/"progressive-cadence.jsonl").read_text().splitlines())}
    signed = {r["offset"]:r for r in map(json.loads,(producer.parent/"cadence.jsonl").read_text().splitlines())}
    receipts = json.loads((progressive/"progressive-rows.json").read_text())
    with np.load(capture,allow_pickle=False) as z:
        positions = z["query_positions"]
        q = prior.decode(z["q"][:,:4])
        kw,vw = z["k"][:,0].copy(),z["v"][:,0].copy()
    writer = subject.Writer(subject.load_producer(producer))
    for record in receipts["writer"]:
        assert record == writer.advance(kw,vw,record["pool"])
    atlas,starts,stops,report = codec_audit(writer,kw,writer.pool)
    print("independent codec audit",report,flush=True)
    margins = check_all(atlas,starts,stops,q,prior.decode(kw),positions,history,signed)
    summarize(history,receipts,margins)


if __name__=="__main__":
    main()
