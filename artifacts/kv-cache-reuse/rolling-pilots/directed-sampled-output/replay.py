#!/usr/bin/env python3
"""Paid progressive exact-sample replay with a directed final-word issuer."""
import argparse
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


def load_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def hash_array(a):
    return p.prior.sha(a.tobytes())


class TapeOracle:
    """Expose minimum mark words on the paid path of the addressed discrete field."""
    def __init__(self, m, seed):
        self.partition = p.ref.dyadic_roots(m)
        self.forest = p.ref.ClockForest(self.partition, seed)
        self.exposed = self.forest.clock

    def children(self, node):
        return self.forest.children(node)

    def minimum_word(self, node):
        return -math.expm1(-self.forest.clock[node])


def mark(clock, node):
    u = clock.minimum_word(node)
    assert 0 < u <= 1
    return u


def entry_bounds(wlo, whi, marks):
    # This supports either the discrete word itself or a true real mark
    # inside its adjacent binary64 words. A zero lower endpoint yields no
    # negative classification from the upper ratio.
    ulo, uhi = np.maximum(0., iv.down(marks)), np.minimum(1., iv.up(marks))
    upper_ratio = np.divide(whi, ulo, out=np.full_like(whi, np.inf), where=ulo > 0)
    return (np.searchsorted(-glo, -iv.up(upper_ratio)),
            np.searchsorted(-ghi, -np.maximum(0., iv.down(wlo / uhi))))


def exact_paid_weights(keys, ids, pivot):
    words = p.prior.decode(np.asarray([keys.loaded[i] for i in ids]))
    raw = np.concatenate([block for _, block in iv.iter_bf16_dots(keys.q, words)], axis=1)
    assert np.all(raw <= pivot[:, None])
    wlo, whi = iv.exp_bounds(*iv.shifted_dot_bounds(raw, pivot, p.D))
    return wlo, np.minimum(1., whi)


def pivot_and_check(keys):
    shift, shift_lo, winners = keys.pivot()
    w = p.prior.decode(np.asarray([keys.loaded[i] for i in winners]))
    raw = next(iv.iter_bf16_dots(keys.q, w))[1].diagonal().copy()
    # Independently check each unpaid pivot exclusion against the winning
    # score lower endpoint. exact_paid_weights checks every paid competitor.
    unseen = ~keys.paid[:keys.m]
    if unseen.any():
        assert np.all(keys.reader.upper[:, unseen] < shift_lo[:, None])
    return shift, shift_lo, winners, raw


class ValueStore:
    def __init__(self, source, m):
        self.source, self.stored = source[:m], {}
        self.tail = p.prior.decode(source[m:])

    def rows(self, ids):
        new = [int(i) for i in ids if i not in self.stored]
        if new:
            self.stored.update(zip(new, p.prior.decode(self.source[new])))
        return np.asarray([self.stored[i] for i in ids], dtype=np.float64).reshape(-1, p.D)


def emitted(head, j, ticks, nominal_weights, selected, hot):
    wh, vh = nominal_weights[hot], selected[hot]
    den = ticks[0][head] + wh.sum()
    num = ticks[1][head] + wh @ vh
    light = selected[~hot]
    return ((num + p.GRID[j] * light.sum(axis=0)) / (den + p.GRID[j] * len(light))).astype(np.float32)


def paid_query(writer, q, tail_keys, values, clock):
    # tail_keys and ValueStore are the only raw operands exposed to query code.
    h, n, m = len(q), len(values), writer.pool
    keys = p.Keys(p.Reader(writer, q), tail_keys)
    shift, shift_lo, winners, pivot = pivot_and_check(keys)
    pivot_count = int(keys.paid[:m].sum())
    base = p.wire.upper_weights(keys.reader.upper, shift_lo)
    wlo, whi = np.full((2, h, n), np.nan)
    bought = np.flatnonzero(keys.paid)
    wlo[:, bought], whi[:, bought] = exact_paid_weights(keys, bought, pivot)
    th = slice(m, n)
    value = ValueStore(values, m)
    nominal_tail = np.exp(keys.nominal[:, th] - shift[:, None])
    ticks = nominal_tail.sum(1), nominal_tail @ value.tail
    todo, path = [], []
    active = np.ones(h, dtype=bool)
    first_lo, first_hi, hot_lo, hot_hi = np.full((4, h, m), p.END, dtype=np.uint16)
    marks = np.zeros(m)
    anchors = [None] * h
    stops = np.full(h, p.END)
    output = np.empty((h, p.D), dtype="<f4")
    final_hot = np.zeros((h, m), dtype=bool)
    receipts = [[] for _ in range(h)]
    peak = tests = 0

    def schedule(node, fine=False):
        nonlocal peak, tests
        start, size = node
        if fine:
            high = keys.reader.fine_bound(start)
            cap = p.wire.upper_weights(high[:, None], shift_lo)[:, 0]
        else:
            cap = base[:, start:start + size].max(axis=1)
        # An ancestor has upper weight >= every row weight and its minimum
        # mark <= every descendant mark. Upward quotient, lower threshold.
        ulo = max(0., float(iv.down(mark(clock, node))))
        ratio = iv.up(cap / ulo) if ulo else np.full_like(cap, np.inf)
        stage = np.searchsorted(-glo, -ratio)
        future = int(stage[active].min())
        tests += 1
        if future < p.END:
            heapq.heappush(todo, (future, start, size, fine, stage))
            peak = max(peak, len(todo))

    for node in p.wire.subnodes(clock, p.PAGE):
        schedule(node)
    for j in range(p.END):
        discovered = []
        while todo and todo[0][0] <= j:
            _, start, size, fine, stage = heapq.heappop(todo)
            future = int(stage[active].min())
            if future > j:
                if future < p.END:
                    heapq.heappush(todo, (future, start, size, fine, stage))
            elif size > 1:
                node = start, size
                children = clock.children(node)
                assert min(mark(clock, c) for c in children) == mark(clock, node)
                for child in children:
                    schedule(child)
            elif not fine:
                schedule((start, size), fine=True)
            else:
                discovered.append(start)
        if discovered:
            ids = np.asarray(discovered, dtype=np.int64)
            assert not np.any(marks[ids])
            fresh = ids[~keys.paid[ids]]
            keys.fetch(ids)
            if len(fresh):
                wlo[:, fresh], whi[:, fresh] = exact_paid_weights(keys, fresh, pivot)
            marks[ids] = [mark(clock, (i, 1)) for i in discovered]
            first_lo[:, ids], first_hi[:, ids] = entry_bounds(wlo[:, ids], whi[:, ids], marks[ids])
            hot_lo[:, ids] = np.searchsorted(-glo, -whi[:, ids])
            hot_hi[:, ids] = np.searchsorted(-ghi, -wlo[:, ids])
        for head in np.flatnonzero(active):
            assert np.array_equal(first_lo[head] <= j, first_hi[head] <= j), "indeterminate membership"
            hits = np.flatnonzero(first_hi[head] <= j)
            hot = hot_hi[head, hits] <= j
            assert np.array_equal(hot, hot_lo[head, hits] <= j), "indeterminate heavy"
            assert np.array_equal(first_lo[head, hits], first_hi[head, hits]), "indeterminate first-entry"
            hot_ids = hits[hot]
            v = value.rows(hits)
            nominal = np.exp(keys.nominal[head, hits] - shift[head])
            x = emitted(head, j, ticks, nominal, v, hot)
            wh = [np.concatenate((w[head, th], w[head, hot_ids])) for w in (wlo, whi)]
            known_v = np.concatenate((value.tail, v[hot]))
            light = hits[~hot]
            rec, anchors[head] = gate.check(j, (glo, ghi), writer.vmax, wh, known_v, v[~hot],
                                            first_hi[head, light], marks[light], x, anchors[head])
            rec.update(head=int(head), heavy_ids_sha256=hash_array(hot_ids.astype("<u4")),
                       hits_sha256=hash_array(hits.astype("<u4")))
            path.append((head, j, hits, hot_ids))
            receipts[head].append(rec)
            if rec["passed"]:
                active[head] = False
                stops[head], output[head], final_hot[head, hot_ids] = j, x, True
        if not active.any():
            break
    assert not active.any(), "Unavailable at grid exhaustion"
    entries = np.where(first_hi <= stops[:, None], first_hi, p.END)
    reader = keys.reader
    rank_B, fine_B = len(reader.rank_lines) * p.LINE, len(reader.fine_upper) * p.LINE
    dir_B = p.ceil_line(len(reader.header_array))
    paid_K_B = len(writer.base) + fine_B + rank_B + dir_B + (n - m) * p.ROW
    output_hex = [a.tobytes().hex() for a in output]
    certarrays = sum(a.nbytes for a in (wlo, whi, first_lo, first_hi, hot_lo, hot_hi, marks,
                                        base, nominal_tail, output, final_hot))
    bill = dict(base_B=len(writer.base), rank_B=rank_B, fine_B=fine_B, directory_B=dir_B,
                K_tail_B=(n-m)*p.ROW, paid_K_B=paid_K_B, pool_rows_with_rank=int(keys.paid[:m].sum()),
                pivot_pool_rows=pivot_count, proposals=int((marks > 0).sum()), V_union_rows=len(value.stored),
                V_B=(len(value.stored)+n-m)*p.ROW, norm_read_B=p.LINE, score_cert_and_event_arrays_B=certarrays,
                mark_states=len(clock.exposed), cap_checks=tests, peak_frontier=peak,
                rank_line_ids_sha256=hash_array(np.array(sorted(reader.rank_lines), dtype="<u4")),
                fine_line_ids_sha256=hash_array(np.array(sorted(reader.fine_upper), dtype="<u4")))
    # No completed field, dense scores, archived stop, or dense output in the issuer.
    result = dict(stops=stops.tolist(), anchors=anchors, pivot=winners, bill=bill, vmax=writer.vmax,
                  transcript=p.prior.transcript(entries, final_hot), output_sha256=hash_array(output),
                  output_words_little_endian_hex=output_hex, head_checks=receipts)
    return result, (clock, marks, path, shift_lo, keys.hi[np.arange(h), winners], output, keys.loaded)


def posthoc_audit(result, transient, q, k, v, m, row, original):
    clock, marks, path, plo, phi, output, paid = transient
    # Dense truth and the completed tape first become available here.
    tape = p.ref.ClockForest(clock.partition, p.ref.seed_for(tuple(row[k] for k in (
        "model", "workload", "nominal", "layer", "group", "position")), 0)).complete(m)
    assert np.all((tape > 0) & (tape <= 1))
    assert np.array_equal(tape[marks > 0], marks[marks > 0])
    assert all(tape[a:a+b].min() == mark(clock, (a, b)) for a, b in clock.exposed)
    assert all(np.array_equal(w, k[i]) for i, w in paid.items())
    sha = hash_array(tape.astype("<f8"))
    assert sha == row["replicas"][0]["shared_mark_sha256"]
    keys = p.prior.decode(k)
    low, high = iv.scores(q, keys[:m])
    wl, wu = iv.exp_bounds(np.minimum(0., iv.down(low - phi[:, None])),
                           np.minimum(0., iv.up(high - plo[:, None])))
    wu = np.minimum(1., wu)
    for h, pivot in enumerate(result["pivot"]):
        if pivot < m:
            wl[h, pivot] = wu[h, pivot] = 1.
    fl, fh = entry_bounds(wl, wu, tape)
    hl, hh = np.searchsorted(-glo, -wu), np.searchsorted(-ghi, -wl)
    for head, level, hits, hot in path:
        assert np.array_equal(fl[head] <= level, fh[head] <= level)
        assert np.array_equal(hl[head] <= level, hh[head] <= level)
        assert np.array_equal(hits, np.flatnonzero(fh[head] <= level))
        assert np.array_equal(hot, np.flatnonzero(hh[head] <= level))
    denw = q @ keys.T / math.sqrt(p.D)
    denw = np.exp(denw - denw.max(1)[:, None])
    vals = p.prior.decode(v)
    den = denw.sum(1)
    ref_out = (denw @ vals) / den[:, None]
    rms = np.sqrt((denw @ np.einsum("ij,ij->i", vals, vals)) / den)
    errors = (np.linalg.norm(output.astype(np.float64) - ref_out, axis=1) / rms).tolist()
    return dict(all_pool_rows=m, all_executed_head_levels=len(path), certified_true_hits_and_heavies=True,
                covered_materialized_node_minima=len(clock.exposed), tape_sha256=sha, empirical_only_error_RMS=errors,
                equals_nominal_stops=result["stops"] == original["stops"],
                equals_nominal_transcript=result["transcript"] == original["transcript"],
                equals_nominal_K_B=result["bill"]["paid_K_B"] == original["paid_K_B"],
                equals_nominal_V_B=result["bill"]["V_B"] == original["common_V_B"],
                equals_nominal_rank_lines=result["bill"]["rank_line_ids_sha256"] == original["rank_line_ids_sha256"],
                equals_nominal_fine_lines=result["bill"]["fine_line_ids_sha256"] == original["fine_line_ids_sha256"])


def main():
    global p, iv, gate, glo, ghi
    if not __debug__:
        raise RuntimeError("the certificate replay requires assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reader", "producer", "archive", "original_receipt", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    p = load_file("progressive_module", args.reader)
    import kv_cert_intervals as iv
    import gate
    expected = {args.archive: "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495",
                args.reader: "d322db68eb111869dfc0369eb09d0c612ee8a5a41615834f31664e32484f991e",
                args.producer: "ae63856ad08cf724425941b81629b548bb69f1b11665423282cb2979851e3b4b"}
    for path, digest in expected.items():
        assert p.prior.digest(path) == digest
    glo, ghi = gate.exact_grid(p.GRID)
    rows_path = p.REPO / p.prior.INDEX / "rows/smollm3/pg19-65536/layer_17.json.gz"
    rows = p.prior.read_json_gz(rows_path)["rows"]
    original = json.loads(args.original_receipt.read_bytes())
    with np.load(args.archive, allow_pickle=False) as z:
        pos = z["query_positions"]
        queries = p.prior.decode(z["q"][[0, -1], :4])
        keys, values = z["k"][:, 0].copy(), z["v"][:, 0].copy()
    assert pos[[0, -1]].tolist() == [r["position"] for r in rows]
    ends = np.unique((pos + 1 - 64) // p.PAGE * p.PAGE).tolist()
    writer = p.Writer(p.load_producer(args.producer))
    results, seals = [], []
    for i, end in enumerate(ends):
        seals.append(writer.advance(keys, values, end))
        if i not in (0, 3):
            continue
        t = int(i == 3)
        row = rows[t]
        m, n = row["m"], row["n"]
        assert m == end
        identity = tuple(row[key] for key in ("model", "workload", "nominal", "layer", "group", "position"))
        oracle = TapeOracle(m, p.ref.seed_for(identity, 0))
        res, meta = paid_query(writer, queries[t], keys[m:n], values[:n], oracle)
        res.update(offset=row["offset"], position=row["position"], pool=m, suffix=n-m)
        res["audit"] = posthoc_audit(res, meta, queries[t], keys[:n], values[:n], m,
                                    row, original["queries"][t])
        results.append(res)
        print("offset", row["offset"], "stops", res["stops"], "paid K", res["bill"]["paid_K_B"],
              "V", res["bill"]["V_B"], "checks", res["audit"]["all_executed_head_levels"], flush=True)
    versions = {k.name:v for k,v in expected.items()}
    for name, path in (("issuer_source", __file__), ("gate_source", gate.__file__),
                       ("interval_helpers", iv.__file__), ("original_paid_receipt", args.original_receipt),
                       ("reference_tape_receipt", rows_path)):
        versions[name] = p.prior.digest(Path(path))
    assert seals == original["writer"]
    p.prior.save_json(args.output, dict(versions=versions, numpy=np.__version__, python=sys.version,
                                      issue_target="per-head Pr(issuing error > original RMS / 20) <= 1/20 under independent ideal row uniforms",
                                      mark_interface="every node/leaf true minimum lies between the binary64 predecessor/successor of its word, clipped to [0,1]",
                                      sealed_indexes=seals, queries=results))


if __name__ == "__main__":
    main()
