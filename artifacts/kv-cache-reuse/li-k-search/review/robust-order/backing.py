"""Independently account public byte ranges and each append before comparing receipts."""
from bisect import bisect_right
from hashlib import sha256
import json
import os
from pathlib import Path
import struct
import sys

SUBJECT = Path(os.environ.get("ROBUST_SUBJECT", Path(__file__).resolve().parents[2] / "robust-order"))
sys.path.insert(0, str(SUBJECT))
import storage
import reader
from panel import heldout
from chain_replay import fixture

ROW = 512
LINE = 128


class Trace:
    def __init__(self, extents):
        self._extents = dict(extents)
        self._starts = sorted(extents)
        self.requests = []

    def get(self, address, size):
        slot = bisect_right(self._starts, address) - 1
        assert slot >= 0 and size >= 0
        base = self._starts[slot]
        data = self._extents[base]
        offset = address - base
        assert 0 <= offset <= offset + size <= len(data)
        self.requests.append((address, size))
        return data[offset:offset + size]


def detached(w):
    return Trace({0: bytes(w.raw)}), Trace(w.arena.extents)


def rounded_intervals(requests):
    spans = sorted((a // LINE, (a + s + LINE - 1) // LINE) for a, s in requests if s)
    merged = []
    for a, b in spans:
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return merged


def bill(source_requests, index_requests):
    def key_count(stop):
        pages, tail = divmod(stop, 4)
        return 2 * pages + min(tail, 2)
    key = value = 0
    for a, b in rounded_intervals(source_requests):
        k = key_count(b) - key_count(a)
        key += k
        value += b - a - k
    index = sum(b - a for a, b in rounded_intervals(index_requests))
    return dict(key_read_B=LINE*key, value_read_B=LINE*value, index_read_B=LINE*index,
                total_read_B=LINE*(key + value + index))


def group_read(w, qs, expected=None):
    s, i = detached(w)
    detail = []
    for nhead, q in enumerate(qs):
        sc, ic = len(s.requests), len(i.requests)
        out, stats = reader.query(s, i, w.handle, q)
        sr, ir = s.requests[sc:], i.requests[ic:]
        dense_request = (0, len(w.raw))
        if stats["branch"] == "dense_after_key_budget":
            assert sr[-1] == dense_request and dense_request not in sr[:-1]
            attempted = sr[:-1]
        else:
            attempted = sr
        key_rows = {a // ROW for a, sz in attempted if a % ROW == 0 and sz == ROW//2}
        assert len(key_rows) == stats["distinct_attempted_original_keys"]
        cold = bill(sr, ir)
        out_hash = sha256(out.tobytes()).hexdigest()
        if expected is not None:
            published = expected["individual_heads"][nhead]
            assert published["cold"] == cold and published["reader"] == stats
            assert published["dense_observer"]["output_FP32_sha256"] == out_hash
        detail.append(dict(branch=stats["branch"], attempted_keys=len(key_rows), cold=cold,
                           pre_completion=bill(attempted, ir), output_sha256=out_hash))
    total = bill(s.requests, i.requests)
    if expected is not None:
        assert expected["new_four_head_shared"] == total
    return dict(shared=total, heads=detail)


def read_directory(data):
    count, levels = struct.unpack_from("<QQ", data)
    entries = [struct.unpack_from("<QQQ", data, 16 + 24*j) for j in range(levels)]
    assert len(data) == LINE*((16 + 24*levels + LINE - 1)//LINE)
    return count, entries


def audit_appends(rows):
    w = storage.Writer()
    raw = w.source_read
    put, drop, get = w.arena.put, w.arena.drop, w.arena.read
    source, writes, directory_reads, removals = [], [], [], []

    def source_read(a, s):
        source.append((a,s))
        return raw(a,s)

    def publish(data):
        address = put(data)
        writes.append((address,len(w.arena.extents[address])))
        return address

    def retire(a):
        removals.append(a)
        drop(a)

    def read(a, s):
        directory_reads.append((a,s))
        return get(a,s)

    w.source_read = source_read
    w.arena.put, w.arena.drop, w.arena.read = publish, retire, read
    root_writes = old_reads = new_writes = seals = seal_reads = peak = 0
    prev_dir, prev_nbytes, old_roots = None, 0, {}
    watermark = 0
    for n, row in enumerate(rows, 1):
        source.clear()
        writes.clear()
        directory_reads.clear()
        removals.clear()
        previous_resident = sum(len(w.arena.extents[a]) for a in old_roots.values() if a) + prev_nbytes
        w.append(row)
        root_n = n & -n
        assert source == ([(ROW * (n-root_n), ROW * root_n)] if root_n >= 64 else [])
        seal_reads += sum(size for _, size in source)
        count, entries = read_directory(w.arena.extents[w.handle])
        assert count == n
        assert [sz for _,sz,_ in entries] == [1<<j for j in reversed(range(n.bit_length())) if n>>j & 1]
        pos = 0
        new_roots = {}
        for start, size, addr in entries:
            assert start == pos
            pos += size
            if (start,size) in old_roots:
                assert addr == old_roots[start,size]
            else:
                assert size == root_n and (bool(addr) == (size >= 64))
            new_roots[start,size] = addr
        assert pos == n
        assert directory_reads == ([] if prev_dir is None else
            [(prev_dir,16), (prev_dir+16,24*(n-1).bit_count())])
        assert sum(b-a for a,b in rounded_intervals(directory_reads))*LINE == prev_nbytes
        old_reads += prev_nbytes
        assert writes[-1][0] == w.handle
        assert len(writes) == 1 + (root_n >= 64)
        for addr, size in writes:
            assert addr >= watermark and addr % LINE == 0 and size % LINE == 0
            watermark = addr + size
        if root_n >= 64:
            assert writes[0][0] == new_roots[n-root_n,root_n]
            root_writes += writes[0][1]
            seals += 1
        expected_retires = {prev_dir} | (set(old_roots.values()) - set(new_roots.values()))
        expected_retires.discard(None)
        expected_retires.discard(0)
        assert set(removals) == expected_retires and len(removals) == len(expected_retires)
        live = {w.handle} | {a for a in new_roots.values() if a}
        assert set(w.arena.extents) == live
        assert sum(len(w.arena.extents[a]) for a in live) == w.arena.resident
        peak = max(peak, previous_resident + sum(size for _, size in writes))
        new_writes += writes[-1][1]
        prev_dir, prev_nbytes, old_roots = w.handle, writes[-1][1], new_roots
    n = len(rows)
    assert len(rows.tobytes()) == n*ROW and w.raw == rows.tobytes()
    measured = dict(appends=n, incoming_KV_read_B=n*ROW, retained_KV_write_B=n*ROW,
                    sealed_large_roots=seals, direct_small_roots=n-seals,
                    seal_source_read_B=seal_reads, previous_directory_read_B=old_reads,
                    directory_write_B=new_writes, root_write_B=root_writes,
                    peak_published_index_B=peak, resident_index_B=w.arena.resident,
                    resident_source_B=len(w.raw))
    assert measured == w.receipt()
    w.source_read, w.arena.put, w.arena.drop, w.arena.read = raw, put, drop, get
    return w, measured


def main():
    rows = fixture(65536)
    w, measured = audit_appends(rows)
    expected = json.loads((SUBJECT / "receipts/cycle-65536.json").read_text())
    assert expected["source_sha256"] == sha256(rows.tobytes()).hexdigest()
    assert measured == expected["writer"]
    _, ((_, n, base),) = read_directory(w.arena.extents[w.handle])
    blob = w.arena.extents[base]
    projection, perm, widths, sums, boxes, _ = struct.unpack_from("<6Q", blob)
    lengths = [projection, perm-projection, widths-perm, sums-widths, boxes-sums, len(blob)-boxes]
    assert lengths == [128, 131072, 262144, 128, 264192, 524032]
    # The single root covers the exact cycling path. Validate the sign-uniform bound
    # directly from its 127 paid coordinate widths, using integer BF16 lattice units.
    shift, = struct.unpack_from("<H", blob, boxes)
    lo = struct.unpack_from("<127b", blob, boxes+2)
    hi = struct.unpack_from("<127b", blob, boxes+129)
    assert len(set(lo)) == 1 and set(hi) == {0} and (-lo[0] << shift) == 1 << 123
    rid, = struct.unpack_from("<I", blob, perm)
    assert len(set(rows["key"][rid])) == 1
    result = dict(registered_groups={}, source_sha256=expected["source_sha256"], writer=measured,
                  extra_all_append_B=sum(measured[k] for k in
                      ("seal_source_read_B","previous_directory_read_B","directory_write_B","root_write_B")),
                  final_root_header_anchor_id_width_checkpoint_box_B=lengths,
                  directory_B=len(w.arena.extents[w.handle]), box_width_per_non_anchor_in_BF16_lattice=hex(1<<123))
    for group, qs in heldout().items():
        result["registered_groups"][group] = group_read(w, qs, expected["groups"][group])
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
