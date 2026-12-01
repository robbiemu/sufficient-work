#!/usr/bin/env python3
"""Upgrade mean-only value pages and mixed-radix BF16 key boxes under one six-head certificate."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import struct
from time import process_time
from unittest.mock import patch

import numpy as np

from kv_boxed_value_pages import CompactMeans, Headers, boxed_certificate, plus_hi, split_passes
from kv_capped_staging import BIN_BYTES, BudgetPolicy, SparseKeyTiles
from kv_cert_intervals import down, norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_guarded_e8_values import BY_NAME, decode_columns, encode_columns, radius_values, validate_descriptor
from kv_mixed_rank_native import pack_keys
from replay_kv_adaptive_rank_values import eligible
import replay_kv_channel_rank_suffix as rank_reader
from replay_kv_channel_rank_suffix import append_stream
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import RADIUS_CALIBRATION, account, codecs, exact_key_size, jobs_for, read_input
from replay_kv_refined_key_scan import Values
from replay_kv_selective_lattice import ARTIFACTS, IDENTITY, NORM_BYTES, digest, identity, joint, precision_output, stream_name
from replay_kv_streaming_lattice import select_panel


PAGE = 128
POLICY = BY_NAME["refit_page_calibrated"]
SCHEMA = struct.pack("<4sBBB9x", b"BPW1", 1, 7, 2)
SCHEMA_BYTES = len(SCHEMA)


class Windows:
    def __init__(self, columns, n, cap, short, long, choice, levels):
        validate_descriptor(columns[0], POLICY, choice, levels)
        self.columns = columns
        self.cap = cap
        self.codecs = short, long, choice, levels
        self.n = n
        self.tags = np.unpackbits(np.frombuffer(columns[1], np.uint8, count=(n+7)//8),
                                 count=n, bitorder="little").astype(bool)
        self.ends = np.r_[0, np.cumsum(self.tags, dtype=np.int64)]
        if not np.array_equal(self.ends[PAGE::PAGE], np.frombuffer(columns[2], "<u4", count=n//PAGE)):
            raise ArithmeticError("value payload offsets disagree with the physical directory")
        self.fields = dict(descriptor=16, tags=(n+7)//8, directory=(n//PAGE)*4, radius_words=0,
                           page_headers=n//PAGE, short_payload=66*int(self.ends[-1]),
                           long_payload=79*(n-int(self.ends[-1])))
        self.metadata = sum(self.fields[k] for k in ("descriptor", "tags", "directory", "page_headers"))
        self.cost = np.array([self.byte_cost(j, min(j+PAGE, n)) for j in range(0, n, PAGE)])

    def byte_cost(self, a, b):
        s = int(self.ends[b]-self.ends[a])
        return 66*s + 79*(b-a-s)

    def decode(self, a, b):
        if a % PAGE or b > min(self.n, a+PAGE):
            raise ValueError("expected one page-aligned visible window")
        h, tags, _, sp, lp, _, page = self.columns
        begin, end = self.ends[[a, b]]
        size = b-a
        # Rebase the already-fetched directory; the copied windows below
        # access only the rank/short bytes of this selected value record.
        local = (h, tags[a//8:(b+7)//8], np.array([end-begin], "<u4").tobytes() if size == PAGE else b"",
                 sp[66*begin:66*end], lp[79*(a-begin):79*(b-end)], b"",
                 page[a//PAGE:a//PAGE+1] if size == PAGE else b"")
        return decode_columns(local, size, self.cap, POLICY, *self.codecs)


def growing(query, key_tail, local, cap, packed, n, headers, wire, fixed_split, fine_batches=False):
    cap_lo, cap_hi = cap
    heads, width = query.shape
    full = n // PAGE
    headers = headers.prefix(n)
    if cap_hi == 0.:
        from replay_kv_refined_key_scan import Certificate
        return Certificate.zero(heads, width), dict(backing_bytes=NORM_BYTES, zero=True)
    tiles = SparseKeyTiles(packed, key_tail, n, BudgetPolicy(records=full))
    lo, hi = (np.empty((heads, n+1)) for _ in range(2))
    key_open = tiles.tags.copy()
    value_open = np.zeros(full, dtype=bool)
    mean_points = headers.mean_points()
    raw_radius = radius_values(headers.raw)
    point = np.empty((n+1, width))
    norm, radius = np.empty(n+1), np.empty(n+1)
    point[:full*PAGE] = np.repeat(mean_points, PAGE, axis=0)
    norm[:full*PAGE] = np.repeat(norm_bounds(mean_points)[1], PAGE)
    radius[:full*PAGE] = np.repeat(plus_hi(raw_radius[:, 0], raw_radius[:, 1]), PAGE)
    for b in range(full+1):
        block = slice(b*PAGE, (b+1)*PAGE if b < full else n+1)
        intervals, tile = tiles.prefix(query, b)
        lo[:, block], hi[:, block] = intervals
        if tile is not None:
            tiles.cache[b] = tile, None
    initial_cache = sum(sum(a.nbytes for a in tile) for tile, _ in tiles.cache.values())
    if n % PAGE:
        point[full*PAGE:n], norm[full*PAGE:n], radius[full*PAGE:n] = wire.decode(full*PAGE, n)
    point[n] = local
    norm[n], radius[n] = norm_bounds(local)[1], 0.
    values = Values(point, norm, radius, cap_lo, cap_hi)
    base_values = wire.metadata + SCHEMA_BYTES + full*(headers.mean_row_bytes+4+4)
    value_read = base_values + (int(wire.cost[-1]) if n % PAGE else 0)
    key_batches, value_batches, actions = [], [], []
    reread = 0
    completion = False
    split_escape = False
    while True:
        left, right = shifted_weights((lo, hi), hi.max(axis=1))
        cert, detail = boxed_certificate(left, right, values, headers, value_open)
        if eligible(cert) and (not fixed_split or split_passes(cert)):
            break
        ids_k, ids_v = np.flatnonzero(~key_open), np.flatnonzero(~value_open)
        if not len(ids_k) and not len(ids_v):
            split_escape = fixed_split
            if not eligible(cert):
                cert = precision_output(query, key_tail[-1], key_tail[:-1], packed, n, values)
                completion = True
                reread += value_read
            break
        choices = []
        bad = cert.upper > down(.05)
        kbad = plus_hi(cert.key_upper, cert.numeric_upper) > down(3/200) if fixed_split else bad
        vbad = cert.value_upper > down(7/200) if fixed_split else bad
        if detail is not None:
            error, after, z = detail
            # These scores prioritize reads. They are never used to certify
            # a vector; the next test uses the actual changed points and boxes.
            denom = np.maximum(z * cap_lo, np.finfo(float).tiny)
            kp = (cert.mass_radius[:, :full*PAGE] * cert.rough_distance[:, :full*PAGE]).reshape(
                heads, full, PAGE).sum(axis=2)
            kp = np.max(np.where(kbad[:, None], kp/denom[:, None], 0.), axis=0)
            vp = np.max(np.where(vbad[:, None], np.maximum(0., error-after)/denom[:, None], 0.), axis=0)
        else:
            kp = vp = np.zeros(full)
        for kind, ids, priority, cost in (("key", ids_k, kp, tiles.rank_lengths),
                                           ("value", ids_v, vp, wire.cost)):
            for b in ids:
                score = float(np.nan_to_num(priority[b] / max(1, int(cost[b]))))
                choices.append((-score, kind, int(b)))
        # Positive predictions are optional; two finite monotone sets give
        # progress when a heuristic predicts a zero improvement everywhere.
        choices.sort()
        pos = [c for c in choices if c[0] < 0.]
        count = 8
        if fine_batches and cert.upper.max() <= .08:
            count = 1 if cert.upper.max() <= .06 else 2
        chosen = (pos if pos else choices)[:count]
        reread += value_read
        keys_now, values_now = [], []
        for _, kind, b in chosen:
            a, end = b*PAGE, (b+1)*PAGE
            if kind == "key":
                lo[:, a:end], hi[:, a:end] = tiles.exact(query, b)
                key_open[b] = True
                keys_now.append(b)
            else:
                point[a:end], norm[a:end], radius[a:end] = wire.decode(a, end)
                value_open[b] = True
                value_read += int(wire.cost[b])
                values_now.append(b)
        key_batches.append(keys_now)
        value_batches.append(values_now)
        actions.append([cert.upper.tolist(), cert.value_upper.tolist()])
    if not eligible(cert):
        raise ArithmeticError("joint key/value upgrades ended without a certificate")
    directory = tiles.offsets.nbytes
    key_bytes = tiles.base + directory + tiles.rank
    if completion:
        key_bytes += exact_key_size(packed, n)
    return cert, dict(backing_bytes=NORM_BYTES+key_bytes+value_read, key_bytes=key_bytes, value_bytes=value_read,
                      key_initial_bytes=tiles.base, key_directory_bytes=directory, key_suffix_bytes=tiles.rank,
                      value_header_and_layout_bytes=base_values, value_tail_bytes=wire.byte_cost(full*PAGE, n),
                      stored_key_bytes=exact_key_size(packed, n), stored_value_bytes=sum(wire.fields.values())
                      + SCHEMA_BYTES + full*(headers.mean_row_bytes+4+4), mean_row_bytes=headers.mean_row_bytes,
                      open_keys=key_batches, open_values=value_batches,
                      thresholds_before_reads=actions, opened_value_records=int(value_open.sum()),
                      refined_key_records=int((key_open & ~tiles.tags).sum()), batch_count=len(actions),
                      packed_bin_cache_bytes=initial_cache, cold_bin_reread_bytes=(key_open & ~tiles.tags).sum().item()*BIN_BYTES,
                      packed_value_reread_bytes=reread, exact_completion=completion, split_fallback=split_escape,
                      decoded_point_array_bytes=point.nbytes, value_norm_radius_bytes=norm.nbytes+radius.nbytes,
                      key_endpoint_array_bytes=lo.nbytes+hi.nbytes, certified_per_head=cert.upper.tolist(),
                      value_upper_max=float(cert.value_upper.max()), key_upper_max=float(cert.key_upper.max()))


def run_one(args, rows):
    row = rows[0]
    name = stream_name(row)
    nmax = max(r["position"] for r in rows)
    keys, words, queries, source = read_input(args, row, nmax)
    short, long, choice = codecs(args.short_library, args.long_library, args.artifacts, False)
    levels = np.array(json.loads((args.artifacts/RADIUS_CALIBRATION).read_bytes())["levels"])/1024
    raw = expand_bf16(words)
    low, high = norm_bounds(raw)
    start = process_time()
    columns = encode_columns(words[:nmax], POLICY, short, long, choice, levels)
    value_append = process_time()-start
    decoded = decode_columns(columns, nmax, high.max(), POLICY, short, long, choice, levels)[0]
    start = process_time()
    head = Headers.build(raw[:nmax], decoded)
    header_secs = process_time()-start
    compact = CompactMeans.from_headers(head, long) if args.scope == "residual" else None
    ordinary = append_stream(keys[:nmax], 8)[0]
    packed = pack_keys(keys[:nmax], mixed_library=args.mixed_library, ordinary=ordinary)
    output = dict(stream={k: row[k] for k in ("cohort", "workload", "prompt", "layer", "group")},
                  rows=nmax, source_layer_sha256=source, value_append_cpu_s=value_append,
                  page_header_cpu_s=header_secs, value_stream_sha256=digest(b"".join(columns)),
                  header_sha256=digest(head.means.tobytes()+head.raw.tobytes()+head.decoded.tobytes()), groups=[])
    if compact is not None:
        output["compact_header_sha256"] = digest(compact.means.tobytes()+compact.raw.tobytes()+compact.decoded.tobytes())
    for r in rows:
        n = r["position"]
        q, local = queries[n], raw[n]
        history = low[:n].max(), high[:n].max()
        cap = low[:n+1].max(), high[:n+1].max()
        wire = Windows(columns, n, cap[1], short, long, choice, levels)
        selected_head = head.prefix(n)
        all_open = np.ones(n//PAGE, bool)
        point, norm, radius = decode_columns(columns, n, cap[1], POLICY, short, long, choice, levels)
        reference = dense_reference_bounds(q, expand_bf16(keys[:n+1]), raw[:n+1])
        tail = keys[n//PAGE*PAGE:n+1]
        d = {**{k: r[k] for k in IDENTITY}, "dense_bytes": n*512, "panel": r["panel"], "methods": {}}
        methods = (("row_only", "free_joint", "fine_joint", "compact_joint", "compact_fine_joint")
                   if compact is not None else ("row_only", "decoded_box", "free_joint", "split_joint"))
        for method in methods:
            start = process_time()
            if method in ("row_only", "decoded_box"):
                def serve():
                    return joint(q, keys, n, local, history, point, norm, radius, packed, 79)
                fields = dict(wire.fields)
                if method == "decoded_box":
                    def box_test(lo, hi, vals):
                        return boxed_certificate(lo, hi, vals, selected_head, all_open)[0]
                    # The archival rank loop has a module-level certificate call.
                    # This isolated process runs one replay at a time; replacement
                    # is scoped to this call and leaves the archived files unchanged.
                    with patch.object(rank_reader, "weight_certificate", box_test):
                        cert, entry = serve()
                    fields.update(residual_descriptor=SCHEMA_BYTES, residual_headers=4*(n//PAGE))
                else:
                    cert, entry = serve()
                account(entry, fields, n, cap[1])
            else:
                used = compact if method.startswith("compact") else head
                cert, entry = growing(q, tail, local, cap, packed, n, used, wire,
                                      method == "split_joint", "fine" in method)
            entry["query_cpu_s"] = process_time()-start
            direct = reference_error_bounds(cert.output, reference)[1]
            if not eligible(cert) or np.any(direct > cert.upper):
                raise ArithmeticError("independent dense arithmetic rejected a joint output")
            entry["directed_dense_error_per_head"] = direct.tolist()
            d["methods"][method] = entry
        output["groups"].append(d)
    path = args.scratch/(name+".json")
    partial = path.with_suffix(".partial")
    def numeric(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(f"unsupported ledger field {type(x).__name__}")
    partial.write_text(json.dumps(output, allow_nan=False, separators=(",", ":"), default=numeric)+"\n")
    partial.replace(path)
    return name


def planned(artifacts, scope, previous=None):
    all_jobs = jobs_for(artifacts, "panel")
    archived = {identity(r) for r in select_panel(artifacts)}
    lookup = {identity(r): r for job in jobs_for(artifacts, "all") for r in job}
    regular = [r for job in all_jobs for r in job if "regular" in r["panel"]]
    frontier = [r for job in all_jobs for r in job if "frontier" in r["panel"]]
    picked = set(archived)
    residual = set()
    for group in (regular, frontier):
        for stratum in {(r["cohort"], r["workload"]) for r in group}:
            subset = [r for r in group if (r["cohort"], r["workload"]) == stratum]
            best = min(subset, key=lambda r: sha256(("boxed-values-v1|"+repr(identity(r))).encode()).digest())
            picked.add(identity(best))
    if scope == "frontier":
        picked |= set(map(identity, frontier))
    if scope == "residual":
        if previous is None:
            raise ValueError("residual replay requires completed frontier shards")
        prior = [g for job in planned(artifacts, "frontier") for g in json.loads(
            (previous/(stream_name(job[0])+".json")).read_bytes())["groups"]]
        if len({identity(g) for g in prior if "frontier" in g["panel"]}) != 106:
            raise ValueError("incomplete earlier frontier")
        residual = {identity(g) for g in prior if "frontier" in g["panel"] and all(
            v["backing_bytes"]*100 > 44*g["dense_bytes"] for v in g["methods"].values())}
        picked = set(residual)
        # One previously frozen identity-hashed regular control in every stratum.
        for stratum in {(r["cohort"], r["workload"]) for r in regular}:
            subset = [r for r in regular if (r["cohort"], r["workload"]) == stratum]
            picked.add(identity(min(subset, key=lambda r: sha256(("boxed-values-v1|"+repr(identity(r))).encode()).digest())))
    jobs = {}
    for k in sorted(picked):
        row = lookup[k].copy()
        row["panel"] = [*row["panel"], *(["archived_quartiles"] if k in archived else []),
                        *(["residual_44"] if k in residual else [])]
        jobs.setdefault(stream_name(row), []).append(row)
    return list(jobs.values())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--follow-up", type=Path, required=True)
    p.add_argument("--long-library", type=Path, required=True)
    p.add_argument("--short-library", type=Path, required=True)
    p.add_argument("--mixed-library", type=Path, required=True)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--scope", choices=("pilot", "frontier", "residual"), default="pilot")
    p.add_argument("--previous", type=Path)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    jobs = planned(args.artifacts, args.scope, args.previous)
    pending = []
    for rows in jobs:
        path = args.scratch/(stream_name(rows[0])+".json")
        if not path.exists():
            pending.append(rows)
        elif {identity(r) for r in json.loads(path.read_bytes())["groups"]} != set(map(identity, rows)):
            raise ValueError("incompatible restart shard")
    print(len(jobs), "streams,", sum(map(len, jobs)), "groups,", len(pending), "pending", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, args, rows) for rows in pending]
        for i, f in enumerate(as_completed(futures), 1):
            name = f.result()
            if i <= 4 or i % 20 == 0 or i == len(pending):
                print(i, name, flush=True)


if __name__ == "__main__":
    main()
