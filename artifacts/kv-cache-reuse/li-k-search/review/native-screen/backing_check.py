"""Trace each reader to its full-source purchase and audit the actual published extents."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import struct
import sys

import numpy as np

from projection_check import SCREEN, dot_wide, integer_grid, physical


sys.path.insert(0, str(SCREEN.parent / "review/robust-order"))
from backing import Trace, audit_appends, bill, read_directory, reader, storage
from prefix_compare import adaptive_query, seal_checkpoints
sys.path.insert(0, str(SCREEN.parent / "projection"))
import projection


class CompletionRequested(Exception):
    pass


class Source(Trace):
    def __init__(self, raw):
        super().__init__({0: raw})
        self.nbytes = len(raw)

    def get(self, address, size):
        data = super().get(address, size)
        if address == 0 and size == self.nbytes:
            raise CompletionRequested
        return data


def until_completion(fn, *args):
    try:
        fn(*args)
    except CompletionRequested:
        return
    raise AssertionError("expected a costed full-prefix read")


def packing(rows, directory, extents):
    n, entries = read_directory(directory)
    (a, count, root), (end, tail, no_root) = entries
    assert a == 0 and end == count and tail in (1, 2) and no_root == 0
    assert n == len(rows) == count + tail
    body = extents[root]
    anchor, ids, widths, sums, boxes, _ = struct.unpack_from("<6Q", body)
    words = rows["key"][:count]
    keys, _ = integer_grid(physical(words))
    order = np.lexsort((np.arange(count), keys.sum(axis=1), keys[:, 0]))
    stored_ids = np.frombuffer(body, "<u4", count, offset=ids)
    stored_anchors = np.frombuffer(body, "<u2", count, offset=anchor)
    assert np.array_equal(stored_ids, order) and np.array_equal(stored_anchors, words[order, 0])
    stride = sum(body[widths:widths + 128])
    align = lambda x: ((x + 127) // 128) * 128
    object_sizes = list(np.diff([0, anchor, ids, widths, sums, boxes, len(body)]).astype(int))
    assert object_sizes == [128, align(2 * count), align(4 * count), 128,
                            align(count // 64 * stride), 256 * (2 * count // 64 - 1)]
    return {"large_root_rows": count, "direct_tail_rows": tail, "directory_B": len(directory),
            "header_anchor_ids_widths_sums_boxes_B": list(map(int, object_sizes))}


def audit(layer, table):
    with np.load(SCREEN / f"capture/layer-{layer:02}.npz", allow_pickle=False) as archive:
        z = {k: archive[k] for k in archive.files}
    rows = np.empty(len(z["key_words"]), dtype=storage.SOURCE_ROW)
    rows["key"], rows["value"] = z["key_words"], z["value_words"]
    first = json.loads((SCREEN / f"receipts/reader-{layer:02}.json").read_text())
    fixed = json.loads((SCREEN / f"receipts/fixed-projection-{layer:02}.json").read_text())
    report = []
    for j, p in enumerate(z["query_positions"]):
        n = int(p) + 1
        saved, axis = first["calls"][j], fixed["calls"][j]
        assert saved["cache_rows"] == axis["cache_rows"] == n
        assert saved["native_group_size"] == 2 and saved["supplied_queries_B"] == 512 and saved["emitted_outputs_B"] == 1024
        # Every append is checked against its reads, writes, live root addresses and reclamation.
        writer, writer_counts = audit_appends(rows[:n])
        assert writer_counts == saved["causal_writer_through_this_prefix"]
        directory = writer.arena.extents[writer.handle]
        objects = packing(rows[:n], directory, writer.arena.extents)
        raw = bytes(writer.raw)
        assert raw == np.stack((z["key_words"][:n], z["value_words"][:n]), axis=1).tobytes()
        assert sha256(raw).hexdigest() == saved["source_sha256"] == axis["source_sha256"]
        oldraw, oldidx, previous_seal = seal_checkpoints(rows[:n], 64)
        assert oldraw == raw and previous_seal == saved["previous_index_single_seal"]
        assert sha256(oldidx).hexdigest() == saved["previous_index_sha256"]
        files, _, projection_seal = projection.seal(rows[:n], "adaptive", 64, 0)
        assert files["source"] == raw and projection_seal == axis["single_seal_writer"]
        assert saved["dense_shared_KV_B"] == axis["dense_shared_KV_B"] == 512 * n == len(raw)
        keys, kshift = integer_grid(physical(z["key_words"][:n]))
        span = keys.max(axis=0) - keys.min(axis=0)
        large = objects["large_root_rows"]
        order = np.argsort(keys[:large].sum(axis=1), kind="stable")
        unions = {key: ([], []) for key in ("new", "old", "fixed")}
        outputs = []
        for h, query_words in enumerate(z["query_words"][j]):
            q, qshift = integer_grid(physical(query_words))
            supplied = tuple(int(v) << (133 - qshift) for v in q)
            new, old, projected = saved["heads"][h]["approximate_order"], saved["heads"][h]["previous_exact_order"], axis["heads"][h]
            assert new["reader"]["branch"] == "dense_after_key_budget" and old["reader"]["branch"] == "dense"
            assert projected["reader"]["branch"] == "original_dense"
            ns, ni = Source(raw), Trace(writer.arena.extents)
            until_completion(reader.query, ns, ni, writer.handle, supplied)
            os, oi = Source(raw), Trace({0: bytes(oldidx)})
            until_completion(adaptive_query, os, oi, supplied)
            fs = Source(raw)
            ports = {k: Trace({0: data}) for k, data in files.items() if k != "source"}
            until_completion(projection.query, dict(ports, source=fs), supplied, "adaptive")
            assert ports["aux"].requests == ports["scalar"].requests == []
            assert ports["common"].requests == [(0, 24), (24, 512)]
            assert os.requests == fs.requests == [(0, 512 * n)]
            key_reads = ns.requests[:-1]
            assert ns.requests[-1] == (0, 512 * n) and all(a % 512 == 0 and s == 256 for a, s in key_reads)
            assert len({a for a, _ in key_reads}) == new["reader"]["distinct_attempted_original_keys"] == max(256, n // 8)
            assert sum(size == 256 for _, size in ni.requests) == new["reader"]["boxes_purchased"]
            for kind, s, i in (("new", ns, ni), ("old", os, oi), ("fixed", fs, ports["common"])):
                unions[kind][0].extend(s.requests)
                unions[kind][1].extend(i.requests)
            assert bill(ns.requests, ni.requests) == new["cold"]
            assert bill(os.requests, oi.requests) == old["cold"]
            assert bill(fs.requests, ports["common"].requests)["total_read_B"] == projected["bill"]["total_read_B"]
            full = sum(abs(int(t)) * int(d) for t, d in zip(q, span, strict=True))
            residual = full - abs(int(q[0])) * int(span[0])
            assert projected["reader"]["full_width_dot_units"] == full << (266 - kshift - qshift)
            assert projected["reader"]["residual_width_dot_units"] == residual << (266 - kshift - qshift)
            # A pair of increasing and decreasing neighboring scores in the old
            # rank order rules out exact monotonicity in either orientation.
            sorted_scores = dot_wide(keys[:large], q.astype(object))[order]
            deltas = np.diff(sorted_scores)
            assert np.any(deltas > 0) and np.any(deltas < 0)
            out = saved["heads"][h]["dense_output_FP32_sha256"]
            assert new["dense_observer"] == projected["original_RMS_observer"]
            assert out == new["dense_observer"]["output_FP32_sha256"] == old["output_FP32_sha256"]
            assert saved["heads"][h]["new_words_equal_dense_words"]
            outputs.append(out)
        bills = {k: bill(*v) for k, v in unions.items()}
        assert bills["new"] == saved["approximate_order_shared"] and bills["old"] == saved["previous_exact_order_shared"]
        assert bills["fixed"]["total_read_B"] == axis["two_head_shared"]["total_read_B"] == 512 * n + 640
        assert table[layer, n] == (bills["new"]["total_read_B"], bills["old"]["total_read_B"], 512 * n)
        extra = sum(writer_counts[k] for k in ("directory_write_B", "previous_directory_read_B", "seal_source_read_B", "root_write_B"))
        report.append({"rows": n, "large_root": objects, "measured_group_bills": bills,
                       "original_FP32_output_hashes": outputs,
                       "all_append_index_traffic_B": extra, "live_index_B": writer_counts["resident_index_B"]})
    return {"layer": layer, "calls": report}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pattern = r"^\| (\d+) \| ([\d,]+) \| ([\d,]+) B \| ([\d,]+) B \| ([\d,]+) B \|$"
    table = {}
    for row in re.findall(pattern, (SCREEN / "README.md").read_text(), re.M):
        layer, n, new, old, dense = (int(m.replace(",", "")) for m in row)
        table[layer, n] = new, old, dense
    assert len(table) == 12
    args.output.write_text(json.dumps([audit(layer, table) for layer in (0, 13, 27)], indent=2) + "\n")
