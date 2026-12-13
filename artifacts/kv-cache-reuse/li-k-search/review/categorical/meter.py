"""Replay the native ledgers and independently decode every seeded proposal and bit prefix."""
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from random import Random
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
C = HERE.parents[1]/"categorical"
sys.path.insert(0, str(C))
import packed
from chain_replay import fixture, queries
from prefix_compare import adaptive_query, seal_checkpoints

LINE = 128
DIM = 128
KEY_SCALE = 8192
QUERY_SCALE = 4
DOT_SCALE = KEY_SCALE*QUERY_SCALE
REFERENCE = json.loads((C/"packed-receipt.json").read_text())


def padded(n):
    return ((n + LINE-1)//LINE)*LINE


class Meter:
    """Reader input consists solely of bounded byte requests. Classify aligned lines after use."""
    def __init__(self, buf):
        self._backing = memoryview(buf)
        self._lines = set()

    def get(self, start, length):
        assert 0 <= start <= start+length <= len(self._backing)
        if length:
            self._lines.update(range(start//LINE, 1+(start+length-1)//LINE))
        return self._backing[start:start+length].tobytes()

    def paid(self):
        return LINE*len(self._lines)

    def source_parts(self):
        key = LINE*sum(line % 4 < 2 for line in self._lines)
        return key, self.paid()-key


def check_writer(rows, all_carries):
    n = len(rows)
    opened = []

    def backing(buf):
        opened.append(Meter(buf))
        return opened[-1]

    with patch.object(packed, "Purchaser", backing):
        raw, image, w = packed.publish(rows, all_appends=all_carries)
    builds = [(1 << j, (n >> j) if all_carries else ((n >> j) & 1))
              for j in range(n.bit_length())]
    rows_read = sum(size*count for size, count in builds)
    writes = sum(count*(512+padded(4*size)) for size, count in builds)
    last = padded(16+24*n.bit_count())
    directories = sum(padded(16+24*m.bit_count()) for m in range(1, n)) if all_carries else 0
    assert w["sealed_roots_including_retired"] == len(opened) == sum(c for _, c in builds)
    assert all(m.source_parts()[1] == 0 for m in opened)
    assert w["seal_original_key_read_B"] == rows_read*256 == sum(m.paid() for m in opened)
    assert (w["previous_directory_read_B"], w["directory_write_B"]) == (directories, directories+last)
    assert w["gate_and_permutation_write_B"] == writes
    live_payload = sum(512+padded(4*(1 << j)) for j in range(n.bit_length()) if n & (1 << j))
    assert w["resident_key_only_index_B"] == len(image) == last+live_payload
    assert w["fixture_export_root_read_B"] == live_payload
    assert w["fixture_export_write_B_including_directory_rewrite"] == 2*last+live_payload
    assert w["incoming_KV_read_B"] == w["retained_KV_write_B"] == w["resident_raw_KV_B"] == len(raw)
    assert raw == rows.tobytes()
    return raw, image, w


class BitStream:
    def __init__(self, seed):
        self.rng = Random(seed)
        self.data = bytearray()
        self.pos = 0

    def read(self, width):
        stop = (self.pos+width+7)//8
        while stop > len(self.data):
            self.data.extend(self.rng.randbytes(128))
        start, offset = divmod(self.pos, 8)
        self.pos += width
        return (int.from_bytes(self.data[start:stop], "little") >> offset) & ((1 << width)-1)


@cache
def log_interval(integer):
    if integer == 1:
        return Fraction(0), Fraction(0)
    with localcontext() as ctx:
        ctx.prec = 70
        middle = Decimal(integer).ln()
        return Fraction(middle.next_minus()), Fraction(middle.next_plus())


@cache
def threshold(power, numerator):
    """Directed floor/ceiling of UNIT*sqrt(128)*ln(2^power/numerator)."""
    assert 0 < numerator <= 1 << power
    if numerator == 1 << power:
        return 0, 0
    unit = 1 << 180
    root = isqrt(128*unit*unit)
    log2_lower, log2_upper = log_interval(2)
    lower, upper = log_interval(numerator)
    low = DOT_SCALE*Fraction(root, unit)*(power*log2_lower-upper)
    high = DOT_SCALE*Fraction(root+1, unit)*(power*log2_upper-lower)
    assert low > 0 and low <= high
    return low.__floor__(), high.__ceil__()


def fixture_integers(words, scale):
    # The published fixture and queries admit these small exact denominators.
    decoded = (words.astype("<u4") << 16).view("<f4")
    integers = np.rint(decoded.astype(np.float64)*scale).astype(np.int32)
    assert np.all(integers.astype(np.float64)/scale == decoded)
    return integers


class Ground:
    def __init__(self, rows):
        self.keys = fixture_integers(rows["key"], KEY_SCALE)
        self.values = fixture_integers(rows["value"], 4)
        self.blocks = []
        n = len(rows)
        start = 0
        for j in reversed(range(n.bit_length())):
            if not n & (1 << j):
                continue
            block = self.keys[start:start+(1 << j)]
            order = np.argsort(np.sum(block, axis=1), kind="stable")
            steps = np.diff(block[order], axis=0).astype(np.int64)
            sizes = np.max(abs(steps), axis=1) if len(steps) else np.asarray([])
            active = sizes > 0
            if active.any():
                ratio = 4096*steps[active]
                divisor = sizes[active, None]
                lower = np.min(ratio//divisor, axis=0)
                upper = np.max(-((-ratio)//divisor), axis=0)
            else:
                lower = upper = np.zeros(DIM, dtype=np.int64)
            self.blocks.append((start+order, lower, upper))
            start += len(order)

    def table(self, head, q, image):
        coeffs = [Fraction(int(x)*QUERY_SCALE, 2**133) for x in q]
        assert all(v.denominator == 1 for v in coeffs)
        qint = np.asarray([int(v) for v in coeffs], dtype=np.int64)
        assert sum(abs(int(v)) for v in qint)*int(np.max(abs(self.keys))) < 2**62
        scores = self.keys @ qint
        deficits = int(max(scores))-scores
        n = len(scores)
        order = np.arange(n)
        branch = "uniform_zero_query"
        if any(qint):
            ordered = []
            for ids, lower, upper in self.blocks:
                low = np.where(qint >= 0, lower, upper) @ qint
                high = np.where(qint >= 0, upper, lower) @ qint
                if low < 0 < high:
                    branch = "dense_key_preparation"
                    break
                ordered.append(ids[::-1] if low >= 0 else ids)
            else:
                branch = "ranked_score_cuts"
                order = np.concatenate(ordered)
        assert head.branch == branch
        # On these fixtures the real logarithmic boundaries give exactly the same membership
        # as the protocol's outward integer cuts. Compare all rows, including proposed tails.
        cuts = [threshold(j, 1)[0] for j in range(head.J+1)]
        caps = np.clip(np.searchsorted(cuts, deficits, side="left")-1, 0, head.J)
        actual_ids, actual_caps = [], []
        for span in head.spans:
            length, addr, backwards = span.root
            slots = (np.arange(length) if addr is None else
                     np.frombuffer(image, dtype="<u4", count=length, offset=addr))
            if backwards:
                slots = slots[::-1]
            batch = slots[span.start:span.stop]
            actual_ids.append(batch)
            actual_caps.append(np.full(len(batch), span.exponent, dtype=np.int64))
        assert np.array_equal(np.concatenate(actual_ids), order)
        assert np.array_equal(np.concatenate(actual_caps), caps[order])
        ends = np.cumsum(1 << (head.J - caps[order]), dtype=np.int64)
        assert int(ends[-1]) == head.ends[-1]
        return deficits, order, caps, ends

    def words(self, ids, median):
        ids = np.asarray(ids, dtype=np.int64)
        if median:
            data = self.values[ids[:18585]].reshape(5, 3717, DIM)
            sums = 17*data.sum(axis=1, dtype=np.int64) + data[:, :2347].sum(axis=1, dtype=np.int64)
            numerator = np.sort(sums, axis=0)[2]
            denominator = 4*65536
        else:
            numerator = self.values[ids].sum(axis=0, dtype=np.int64)
            denominator = 4*32768
        assert int(np.max(abs(numerator))) < 2**53
        # This quotient is therefore an exact binary64 input to an IEEE nearest-even cast.
        return (numerator.astype(np.float64)/denominator).astype("<f4").view("<u4")


def check_tape(ground, head, q, image, seed):
    deficits, order, caps, ends = ground.table(head, q, image)
    tickets = [entry[0] for entry in head.trace]
    selected = order[np.searchsorted(ends, tickets, side="right")]
    assert np.array_equal(selected, [entry[1] for entry in head.trace])
    stream = BitStream(seed)
    total = int(ends[-1])
    width = (total-1).bit_length()
    hits = []
    stages = {}
    out_of_range = 0
    for ticket, row, e, success, bits, prefix in head.trace:
        word = stream.read(width)
        while word >= total:
            out_of_range += 1
            word = stream.read(width)
        assert word == ticket and e == caps[row]
        d = int(deficits[row])
        if not bits:
            assert d == 0 and prefix == 0 and success
        else:
            assert bits % 8 == 0
            actual = int.from_bytes(bytes(stream.read(8) for _ in range(bits//8)), "big")
            assert prefix == actual and d > 0
            if success:
                assert d <= threshold(e+bits, prefix+1)[0]
            else:
                assert d >= threshold(e+bits, prefix)[1]
        if success:
            hits.append(row)
            if len(hits) in (18585, 32768):
                stages[len(hits)] = (stream.pos, len(stream.data))
    assert hits == head.accepted
    assert stages[32768] == (head.entropy.used, head.entropy.blocks*128)
    if total > 1:
        assert out_of_range+len(tickets) == head.entropy.range_trials
    return stages, len(tickets), out_of_range


def scan_panel(panel, rows, ground, raw, image, prefix, qset):
    seed = panel["seeds_by_head"]
    with patch.object(packed, "Purchaser", Meter):
        backing = packed.Backing(raw, image)
    heads = [packed.Head(backing, q, s, panel["extra_tail_bits"]) for q, s in zip(qset, seed, strict=True)]
    assert sha256(raw).hexdigest() == panel["source_sha256"]
    assert sha256(image).hexdigest() == panel["key_only_index_sha256"]
    assert sha256(prefix).hexdigest() == panel["prefix_index_sha256"]
    rows_out = {}
    result = {}
    for label, n in (("query_preparation", 0), ("median", 18585), ("mean", 32768)):
        bill = panel[label]
        if n:
            for h in heads:
                h.extend(n)
            rows_out[n] = [h.output(n == 18585) for h in heads]
        k, v = backing.raw.source_parts()
        i = backing.index.paid()
        assert (k, v, i) == tuple(bill[t] for t in ("original_key_read_B", "original_value_read_B", "index_read_B"))
        assert k+v+i == bill["total_cache_read_B"]
        result[label+"_cache_B"] = k+v+i

    # Run the deterministic comparator from a separately cold source and index.
    ps, pi = Meter(raw), Meter(prefix)
    prefix_out = [adaptive_query(ps, pi, q) for q in qset]
    old = panel["signed_prefix_spacing_64"]
    assert ps.source_parts() == (old["key_read_B"], old["value_read_B"])
    assert pi.paid() == old["index_read_B"]
    assert [v["branch"] for _, v in prefix_out] == old["branches"]
    assert [sha256(words.tobytes()).hexdigest() for words, _ in prefix_out] == [
        h["output_FP32_sha256"] for h in old["heads"]]
    result["signed_prefix_cache_B"] = ps.paid()+pi.paid()
    assert result["signed_prefix_cache_B"] == old["total_read_B"]
    assert panel["dense_shared_original_KV_read_B"] == len(rows)*512

    checked = [check_tape(ground, h, q, image, s) for h, q, s in zip(heads, qset, seed, strict=True)]
    for label, n in (("median", 18585), ("mean", 32768)):
        for h, emitted, ref in zip(heads, rows_out[n], panel[label]["heads"], strict=True):
            assert np.array_equal(ground.words(h.accepted, n == 18585), emitted)
            assert sha256(emitted.tobytes()).hexdigest() == ref["output_FP32_sha256"]
        positions, sizes = zip(*(entry[0][n] for entry in checked))
        assert (sum(positions), sum(sizes)) == (panel[label]["entropy_bits_requested"],
                                                panel[label]["entropy_128B_stream_read_B"])
        result[label+"_cache_and_entropy_B"] = result[label+"_cache_B"] + sum(sizes)
        assert result[label+"_cache_and_entropy_B"] == panel[label]["cache_plus_entropy_B"]
    result["row_memberships"] = len(rows)*len(heads)
    result["proposal_tickets_and_decisions"] = sum(ent[1] for ent in checked)
    result["rejected_out_of_range_words"] = sum(ent[2] for ent in checked)
    return result


def main():
    by_name = {p["name"]: p for p in REFERENCE["panels"]}
    q = queries()
    mixed = [q[label] for label in ("diffuse", "concentrated", "reverse", "reverse_diffuse")]
    peaked = [tuple(scale*k for k in q["diffuse"]) for scale in (4096, -4096, 2048, -2048)]
    cases = [(65536, [("matched_mixed", mixed), ("sharply_concentrated", peaked),
                      ("sharply_concentrated_tighter_tail", peaked),
                      ("zero_queries_flat_weights", [(0,)*DIM]*4)]),
             (259, [("mixed_sign_gate_failure", [q["outside"]])])]
    results = {}
    for n, suite in cases:
        rows = fixture(n)
        raw, image, writer = check_writer(rows, all_carries=n == 259)
        name = "small_all_appends_key_only_writer" if n == 259 else "key_only_writer"
        assert writer == REFERENCE[name]
        if n == 259:
            direct_raw, direct_image, _ = check_writer(rows, False)
            assert direct_raw == raw and direct_image == image
        stored, prefix, pwriter = seal_checkpoints(rows, 64)
        assert stored == raw
        if n == 65536:
            assert pwriter == REFERENCE["signed_prefix_writer"]
        ground = Ground(rows)
        for name, group in suite:
            results[name] = scan_panel(by_name[name], rows, ground, raw, image, prefix, group)
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
