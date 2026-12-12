"""Supply an actual 256-cell opening to the unchanged two-head compact cap loop."""
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from archive8 import DIM, I64, RAW, read_view
from upstream8 import LEAF, ROW, PaidRows, digest, p, require, screen


def supports(block, q, grid):
    words = np.frombuffer(block.endpoints, dtype="<u2").reshape(2, DIM)
    p.native_grid(words)  # reject a nonfinite endpoint before any integer conversion
    lo, hi = p.integers(words, grid)
    span = hi-lo
    require(np.all(span >= 0), "inverted extrema")
    cells = np.frombuffer(block.codes, dtype=np.uint8).reshape(LEAF, DIM)
    require(not np.any(cells[:, span == 0]), "noncanonical constant coordinate")
    norm = max(sum(abs(int(x)) for x in row) for row in q)
    size = norm*int(span.max())
    # Bound every partial sum in the matrix products, positive correction, negation
    # for integer ceiling, and the final addition. Promotion keeps the same support.
    fast = 256*size < I64 and norm*int(np.abs(lo).max())+size+1 < I64
    if not fast:
        lo, span, q = lo.astype(object), span.astype(object), q.astype(object)
    bottom = lo @ q.T
    slopes = span*q
    positive = (span*np.maximum(q, 0)).sum(axis=1)
    num = cells @ slopes.T + positive
    upper = bottom - ((-num)//256)
    if not fast:
        require(all(-I64 <= x <= I64 for x in upper.flat), "support outside signed dot table")
        upper = upper.astype(np.int64)
    return upper, not fast


class FullReader:
    def __init__(self, blocks, view, q, tail_grid):
        self.blocks = blocks
        self.pool = len(blocks)*LEAF
        self.grid = min(view["prefix_grid"], tail_grid) if blocks else tail_grid
        self.q = q
        self.upper = np.empty((self.pool, len(q)), dtype=np.int64)
        # prepare() uses four-row backed flags to distinguish fetched support from
        # lazy support. Every entry is backed by the actual complete frame scan.
        self.paid = np.ones(self.pool//4, dtype=bool)
        self.promoted = 0
        for i, block in enumerate(blocks):
            upper, promoted = supports(block, q, self.grid)
            self.upper[i*LEAF:(i+1)*LEAF] = upper
            self.promoted += int(promoted)

    def refine(self, page):
        raise AssertionError("full uint8 codes have already been fetched")


def stage8(archive, keys, query, n):
    count = max(0, (n-64)//LEAF)
    pool = count*LEAF
    require(query.shape == (2, DIM) and len(keys) == n and pool < n, "query or causal support extent")
    blocks, view = read_view(archive.root, archive.ends, archive.body, count)
    qgrid = p.native_grid(query)
    q = p.integers(query, qgrid)
    reader = FullReader(blocks, view, q, p.native_grid(keys[pool:]))
    source, maxima, max_steps = p.prepare(reader, keys)
    number = p.Tickets(reader.grid+qgrid)
    caphi = p.ticket_bounds(number, p.effective(reader, source), maxima)[1]
    floor = np.zeros((n, len(q)), dtype=np.int64)
    upper = np.zeros_like(floor)
    floor[source.seen], upper[source.seen] = p.ticket_bounds(number, source.dots[source.seen], maxima)
    seed = np.arange(pool, n)
    rest = np.flatnonzero(~source.seen[:pool])
    ranking = rest[np.argsort(-caphi[rest].max(axis=1), kind="stable")]
    opening = {"cells_per_coordinate":256, "initial_K":int(source.seen.sum()), "initial_V":len(seed),
               "initial_K_ID_sha256":p.digest_ids(np.flatnonzero(source.seen)),
               "pool_hit_IDs":[], "actual_max_dot":maxima.tolist(), "max_search":max_steps,
               "seed_ID_order_sha256":p.digest_ids(seed), "probe_order_sha256":p.digest_ids(ranking),
               "prepaid_four_row_groups":len(reader.paid),"base_code_B":view["cold_fine_B"],
               "base_layout":"full_uint8_append_frames", "base_wire_sha256":view["stored_prefix_sha256"],
               "external_tape_B":0, "exact_support_dot_table_sha256":digest(reader.upper.astype("<i8").tobytes()),
               "support_rows_per_head":pool, "support_heads":len(q),
               "support_code_coordinate_visits":pool*DIM, "support_code_by_head_coordinate_terms":pool*DIM*len(q),
               "support_blocks_with_promoted_numerator":reader.promoted,
               "frozen_firstlevel_source_index_B":view["cold_fine_B"]+ROW*(int(source.seen.sum())+len(seed))}
    return (reader, source, maxima, number, seed, ranking, floor, upper, qgrid, opening), view


def common_storage(reader, source, lo, hi, caps, ranks, store, norm, number):
    fields = {"raw_native_dot_table_B":source.dots.nbytes,"original_K_seen_bitmap_B":source.seen.nbytes,
              "retained_lower_upper_tick_tables_B":lo.nbytes+hi.nbytes, "native_support_cap_tickets_B":caps.nbytes,
              "raw_8bit_support_dot_table_B":reader.upper.nbytes, "all_backed_four_row_flags_B":reader.paid.nbytes,
              "probe_order_IDs_B":ranks.nbytes, "original_V_staging_capacity_B":store.staged.nbytes,
              "original_V_seen_bitmap_B":store.seen.nbytes,"prepaid_decoded_block_payload_B":len(reader.blocks)*RAW,
              "exact_query_integers_B":reader.q.nbytes, "decoded_norms_B":0 if norm is None else norm.nbytes}
    return {"named_common_buffers_B":fields, "sum_named_common_buffers_B":sum(fields.values()),
            "native_exp_cache_entries":number.point.cache_info().currsize,
            "native_exp_factor_interval_count":8*256}


def cold8(kind, layer, n, query, archive, work, trace=False):
    keys, values = PaidRows(work/"K",n), PaidRows(work/"V",n)
    norm = (work/"norms.bin").read_bytes() if kind == "RMS_value" else b""
    captured = []
    def opening(_packet, _layout, _legacy_full_selector, k, q, _layer, rows, use_marks=True):
        # The old entry point sends its private 16-cell full-read selector here.
        # None of the old code/Reader is invoked. stage8 receives no selector.
        require(not use_marks and _layer == layer and rows == n, "unexpected frozen opening mode")
        ret, view = stage8(archive, k, q, rows)
        captured.append((ret[0].upper, view))
        return ret
    try:
        # The process executes a single decision at a time. Both bindings are
        # restored before any observer starts. The cap update/issuer is unmodified.
        with patch.object(p, "stage", opening), patch.object(screen, "common_storage", common_storage):
            info, orders, geometry = screen.cold("cap", kind, None, None, SimpleNamespace(size=0),
                                                  keys, values, query, norm, layer, n, None, trace)
        require(len(captured) == 1, "archive scan count")
        raw_caps, view = captured[0]
        require(len(norm) == (2*view["count"]*LEAF if kind == "RMS_value" else 0), "norm extent")
        fields = {**view["source_bytes"],"spectral_summary_B":0,"external_tape_B":0,
                  "value_norm_metadata_B":len(norm),"original_K_B":keys.read_B,"original_V_B":values.read_B}
        assert sum(fields.values()) == info["cold_source_index_B"]
        assert info["charged_sources"]["globally_packed_fine_index_B"] == view["cold_fine_B"]
        for port, label, count in ((keys, "bought_K_ID_sha256", "bought_original_K_rows"),
                                   (values, "retained_ID_union_sha256", "bought_original_V_rows")):
            assert info[label] == p.digest_ids(sorted(port.fetched))
            assert port.read_B == len(port.fetched)*ROW == info[count]*ROW
        trace_result = info.pop("whole_cold_query_tracemalloc_live_peak_B")
        rec = {"status":"issued", "method":"cap8", "criterion":kind, "cold_B":sum(fields.values()),
               "sources":fields, "cold_archive":view, "source_port_cache_payload_B":keys.read_B+values.read_B,
               "max_K_gather_payload_B":keys.max_gather_B,"max_V_gather_payload_B":values.max_gather_B,
               "opening":info["opening"], "common_scratch":info["common_scratch"], "heads":info["head_results"],
               "initial_unopened_bounds_by_head":info["initial_unopened_bounds_by_head"],
               "norm_common_divisor":info["norm_common_divisor"],"key_grid":geometry[0],"query_grid":geometry[1]}
        for field in ("bought_K_ID_sha256", "retained_ID_union_sha256", "bought_original_K_rows",
                      "bought_original_V_rows","postdecision_original_K_words_in_ID_order_sha256",
                      "postdecision_original_V_words_in_ID_order_sha256"):
            rec[field] = info[field]
        address_lists = [list(keys.fetched), list(values.fetched), orders[0][0], orders[1][0]]
        return rec, info, orders, geometry, raw_caps, address_lists, trace_result
    finally:
        keys.io.close()
        values.io.close()
