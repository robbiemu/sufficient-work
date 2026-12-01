#!/usr/bin/env python3
"""Pair direct and canonical lattice values under the same bounded key policies."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import cache
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from time import process_time

import numpy as np

from analyze_kv_lattice_frontier import IDENTITY, read_groups
from kv_capped_staging import SplitRadiusTiles, run_capped
from kv_cert_intervals import distance_upper
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_lattice_residue import ResidueCodec, ResidueStream, line
from kv_lattice_plane_arenas import ArenaStream, transpose
from kv_lattice_scale_planes import ScalePlaneCodec, ScalePlaneStream, covered
from kv_mixed_rank_native import pack_keys
from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_capped_staging import ARTIFACTS, VARIANTS, cases, lattice_codec, norms_for
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16


POLICIES = ("mixed64-f16-tags", "mixed-full-f32-tags")


def selectors(packed, n):
    bits = np.unpackbits(packed, count=2*n, bitorder="little").reshape(-1, 2)
    return bits[:, 0] + 2 * bits[:, 1]


class DirectRadiusTiles(SplitRadiusTiles):
    """A physical direct wire and a charged separately readable copy of scales and tags."""

    def __init__(self, common, payload, codec):
        super().__init__(common.scales, None, common.current, None, tags=common.tags)
        self.selectors = selectors(common.tags, len(payload))
        self.codec = codec
        wire = codec.encode(payload, padded=True, tags=self.selectors).wire()
        self.stream = ResidueStream.from_wire(wire, len(payload), True)
        self.padded_sizes = [int(end) - int(start)
                             for start, end in zip(self.stream.directory[:-1], self.stream.directory[1:], strict=True)]
        self.logical_sizes = [0]*len(self.padded_sizes)
        self.directory_state = self.stream.directory.nbytes
        self.wire_bytes = len(wire)
        if self.wire_bytes != line(self.directory_state) + sum(self.padded_sizes):
            raise ValueError("the parsed record directory did not account for the wire")
        self.rank_reads = self.directory_state
        self.first_rank_logical = self.directory_state

    @property
    def full_rank_padded(self):
        return self.wire_bytes

    def repeat_rank_padded(self, record):
        return self.padded_sizes[record]

    def read(self, block):
        start = 128 * block
        n = min(128, len(self.scales) - start)
        if n:
            offset = int(self.stream.directory[block])
            desc = self.stream.data[offset:offset+n]
            used = 144 + int(np.where(desc == 0, 79, desc).sum())
            if line(used) != self.padded_sizes[block]:
                raise ValueError("the residue descriptors do not account for the paid extent")
            self.logical_sizes[block] = used
            point, tag = self.codec.decode(self.stream, start, n)
            if not np.array_equal(tag, self.selectors[start:start+n]):
                raise ArithmeticError("scale/tag synopsis disagrees with a decoded residue record")
            self.rank_reads += used
            self.decode_calls += 1
        else:
            point = np.empty((0, 128), dtype=np.float64)
        return np.vstack((point, self.current)) if block == len(self.scales)//128 else point


class PlaneRadiusTiles(SplitRadiusTiles):
    """A compressed scale/tag header and addressable body in the same value wire."""

    def __init__(self, common, payload, codec):
        self.codec = codec
        expected = selectors(common.tags, len(payload))
        wire = codec.encode(payload, padded=True, tags=expected).wire()
        self.stream = ScalePlaneStream.from_wire(wire, len(payload), True)
        scales, self.selectors = codec.headers(self.stream)
        if not np.array_equal(scales, common.scales) or not np.array_equal(self.selectors, expected):
            raise ArithmeticError("integrated header changed canonical scale words or radius tags")
        packed = np.packbits((self.selectors[:, None] >> np.arange(2)) & 1, bitorder="little")
        super().__init__(scales, None, common.current, None, tags=packed)
        # Use the outer padded directory and scale header for planning.
        # The inner width directory lives in the body and is read with it.
        offsets = self.stream.directory.astype(np.int64)
        self.directory_state = self.stream.directory.nbytes
        counts = np.minimum(128, len(payload)-np.arange(len(offsets)-1)*128)
        bits = self.stream.data[offsets[:-1]+2].astype(np.int64)
        header_extent = 36 + 16 * bits
        self.body_offsets = offsets[:-1] + header_extent
        self.padded_sizes = (np.diff(offsets) - header_extent//128 * 128).tolist()
        self.logical_sizes = [0]*len(self.padded_sizes)
        deltas = (bits * counts + 7)//8
        self.header_useful = int((4+(counts+3)//4+deltas).sum())
        self.header_lines = sum(covered((int(pos), 4+int(n+3)//4), (int(pos)+36, int(delta)))
                                for pos, n, delta in zip(offsets[:-1], counts, deltas, strict=True))
        self.wire_bytes = len(wire)
        self.first_rank_logical = 0
        # The reference reader keeps unpacked header fields for native body
        # calls, packed radius tags for the shared prepass, and indices.
        lookup = self.body_offsets.nbytes + 8*len(self.padded_sizes)
        self.resident_header_bytes = (self.scales.nbytes + self.selectors.nbytes + self.tags.nbytes
                                      + self.directory_state + lookup)

    @property
    def header_bytes(self):
        return int(self.directory_state + self.header_useful)

    @property
    def header_padded(self):
        return int(line(self.directory_state) + self.header_lines)

    @property
    def full_rank_padded(self):
        return sum(self.padded_sizes)

    def repeat_rank_padded(self, record):
        return self.padded_sizes[record]

    def read(self, block):
        if block < len(self.logical_sizes):
            body = self.stream.data[self.body_offsets[block]:self.stream.directory[block+1]]
            window = slice(128*block, min(128*(block+1), len(self.scales)))
            n = window.stop - window.start
            flag = int(body[3])
            bits = flag & 15
            directory = 18 + 16*bits
            if flag & 32:
                widths = np.where(body[18:18+n] == 0, 77, body[18:18+n])
            else:
                code = np.zeros(n, dtype=np.uint16)
                if bits:
                    unpack = np.unpackbits(body[18:directory], count=bits*n, bitorder="little").reshape(n, bits)
                    code = np.sum(unpack.astype(np.uint16) << np.arange(bits, dtype=np.uint16), axis=1, dtype=np.uint16)
                widths = np.where(bool(flag & 16) & (code == (1 << bits)-1), 77, int(body[2]) + code)
            used = directory + int(widths.sum())
            if not used <= len(body) < used + 128:
                raise ArithmeticError("the advertised body fits neither the descriptor nor the padded extent")
            self.logical_sizes[block] = used
            point = self.codec.decode_body(body[:used], self.scales[window], self.selectors[window])
            self.rank_reads += used
            self.decode_calls += 1
        else:
            point = np.empty((0, 128), dtype=np.float64)
        return np.vstack((point, self.current)) if block == len(self.scales)//128 else point


class ArenaRadiusTiles(PlaneRadiusTiles):
    """Coalesced synopsis from the same scale plane and a separate aligned body arena."""

    def __init__(self, common, payload, codec):
        self.codec = codec
        expected = selectors(common.tags, len(payload))
        original = codec.encode(payload, padded=False, tags=expected)
        # The encoder uses exact extents to arrange the persisted fields.
        # The query planner relies only on the coalesced header and padded offsets.
        layout = codec.layout(original)
        wire = transpose(original, layout, padded=True).wire()
        self.arena = ArenaStream.from_wire(wire, len(payload), True)
        scales, self.selectors = self.arena.complete_headers(codec)
        if not np.array_equal(scales, common.scales) or not np.array_equal(self.selectors, expected):
            raise ArithmeticError("two arenas changed canonical scale words or radius tags")
        packed = np.packbits((self.selectors[:, None] >> np.arange(2)) & 1, bitorder="little")
        SplitRadiusTiles.__init__(self, scales, None, common.current, None, tags=packed)
        self.stream = ScalePlaneStream(len(payload), True, self.arena.bdir, self.arena.bodies)
        self.body_offsets = self.arena.bdir[:-1]
        self.padded_sizes = np.diff(self.arena.bdir.astype(np.int64)).tolist()
        self.logical_sizes = [0]*len(self.padded_sizes)
        self.expected_body_sizes = layout.body.tolist()
        dirs = self.arena.hdir.nbytes + self.arena.bdir.nbytes
        tail = len(payload) % 128
        useful = len(self.arena.headers) - (256-2*tail+32-(tail+3)//4 if tail else 0)
        self.directory_state = dirs
        self.header_useful = useful
        touched = len(self.arena.headers) - (256-2*tail if tail else 0)
        self.arena_header_lines = 2*self.arena.directory_span+line(touched)
        self.first_rank_logical = 0
        self.wire_bytes = len(wire)
        self.resident_header_bytes = scales.nbytes + self.selectors.nbytes + self.tags.nbytes + dirs + 8*len(self.padded_sizes)

    @property
    def header_padded(self):
        return int(self.arena_header_lines)

    def audit_points(self, decoded):
        if self.logical_sizes != self.expected_body_sizes:
            raise ArithmeticError("arena body observations do not agree with the independent append inspector")
        points = [self.arena.record(i, self.codec, self.scales, self.selectors)
                  for i in range(len(self.logical_sizes))]
        if not np.array_equal(np.concatenate(points), decoded):
            raise ArithmeticError("stored two-arena payload changed lattice values")


def chosen(args):
    old = read_groups(args.artifacts / "kv_lattice_target_groups_16k.csv.gz")
    residual = json.loads((args.artifacts / "kv_lattice_followup_union_16k.json").read_text())
    hard = {tuple(row) for row in residual["budgets"]["44"]["compact_misses_after_all_alternatives"]}
    if len(old) != 7168 or len(hard) != 106 or not hard <= old.keys():
        raise ValueError("unexpected frozen panel")
    regular = defaultdict(list)
    for item, row in old.items():
        if row["uncovered_44"] == "0":
            regular[item[:2]].append(item)
    rows = sorted((row, True) for row in hard)
    for items in regular.values():
        rows.extend((row, False) for row in sorted(items, key=lambda x: sha256(repr(x).encode()).digest())[:24])
    if len(rows) != 202:
        raise ValueError("expected 106 hard identities plus 24 from each of the four regular strata")
    if args.hard_only:
        rows = [(row, difficult) for row, difficult in rows if difficult]
    if args.limit:
        rows = sorted(rows, key=lambda entry: sha256(repr(entry).encode()).digest())[:args.limit]
    jobs = defaultdict(list)
    for key, hard_group in rows:
        cohort, _, prompt, layer, _, group = key
        jobs[cohort, prompt, int(layer), int(group)].append((key, hard_group))
    return list(jobs.items())


@cache
def residue_codec(library):
    return ResidueCodec(library)


@cache
def scale_plane_codec(library):
    return ScalePlaneCodec(library)


def replay(task):
    (cohort, prompt, layer, group), cases_to_run, args = task
    trace = (args.traces if cohort == "original" else args.follow_up) / prompt
    local = json.loads((trace / "prompt.json").read_text())
    hashes = prompt_layer_hashes(trace, local, cases(args.artifacts, cohort))
    filename = f"layer_{layer:02d}.npz"
    with verified_layer(trace / filename, hashes) as data:
        q, k, v, positions = (data[name] for name in ("q", "k", "v", "query_positions"))
    max_n = max(int(key[4]) for key, _ in cases_to_run)
    keys, values = (np.ascontiguousarray(a[:max_n+1, group]) for a in (k, v))
    raw = expand_bf16(values)
    cap_lower, cap_upper = norms_for(raw)
    packer = lattice_codec(args.lattice_library)
    codec = {}
    if "direct" in args.layouts:
        codec["direct"] = residue_codec(args.residue_library)
    for name in ("integrated", "arena"):
        if name in args.layouts:
            codec[name] = scale_plane_codec(args.scale_plane_library)
    canonical = packer.pack(values[:max_n])
    decoded = packer.decode(canonical)
    residual = distance_upper(raw[:max_n], decoded)
    sides = SplitRadiusTiles.encode_frames(canonical, residual, raw[max_n], packer.decode)
    physical_keys = pack_keys(keys[:max_n], mixed_library=args.key_library)
    output = []
    for key, hard in cases_to_run:
        n = int(key[4])
        query = expand_bf16(q[positions.tolist().index(n), 6*group:6*(group+1)])
        exact_keys = expand_bf16(keys[:n+1])
        dense = independent_dense(query, exact_keys, raw[:n+1])
        exact = dense_reference_bounds(query, exact_keys, raw[:n+1])
        cap = float(cap_lower[n]), float(cap_upper[n])
        exact_tail = keys[n//128*128:n+1]
        frames = {}
        wire_info = {}
        for layout, constructor in (("direct", DirectRadiusTiles), ("integrated", PlaneRadiusTiles),
                                    ("arena", ArenaRadiusTiles)):
            if layout not in args.layouts:
                continue
            start = process_time()
            frame = constructor(sides.query_view(n, raw[n]), canonical[:n], codec[layout])
            wire_seconds = process_time() - start
            frames[layout] = frame
            wire_info[layout] = {"append_transcode_cpu_s": wire_seconds, "stored_wire_bytes": frame.wire_bytes,
                                 "header_logical_bytes": int(frame.header_bytes), "header_padded_bytes": int(frame.header_padded),
                                 "full_rank_padded_bytes": int(frame.full_rank_padded)}
        methods = {}
        for name in POLICIES:
            policy = replace(VARIANTS[name][0], budget=args.budget)
            for mode in args.layouts:
                view = sides.query_view(n, raw[n]) if mode == "canonical" else frames[mode]
                view.rank_reads = 0 if mode == "canonical" else view.first_rank_logical
                view.decode_calls = 0
                start = process_time()
                cert, reads = run_capped(query, physical_keys, exact_tail, view, cap, policy)
                seconds = process_time() - start
                directed = reference_error_bounds(cert.output, exact)[1]
                if np.any(directed > cert.upper) or np.any(cert.upper > .05):
                    raise ArithmeticError("directed attention replay exceeded its claimed certificate")
                if mode != "canonical" and not reads["completion"]:
                    post = [b for part in reads["batches"] for b in part][reads["pivot_records"]:]
                    expected = view.first_rank_logical + sum(view.logical_sizes)
                    expected += sum(view.logical_sizes[b] for b in post)
                    expected_aligned = view.full_rank_padded + sum(view.padded_sizes[b] for b in post)
                    if reads["value_ranks"] != expected or reads["padded_value_ranks"] != expected_aligned:
                        raise ArithmeticError("direct read ledger does not match charged record offsets")
                if mode == "integrated":
                    # The independent offline inspector can now use all inner widths.
                    billed = view.codec.layout(view.stream)
                    if (billed.body.tolist() != view.logical_sizes or billed.body_lines.tolist() != view.padded_sizes
                            or billed.header.sum() + billed.directory != view.header_bytes
                            or billed.header_lines.sum() + billed.directory_lines != view.header_padded):
                        raise ArithmeticError("header-only planning and native offline billing disagree")
                methods[f"{mode}/{name}"] = {**reads, "query_cpu_s": seconds, "directed": directed.tolist(),
                    "upper": cert.upper.tolist(), "observed": (np.linalg.norm(cert.output-dense, axis=1)/cap[0]).tolist(),
                    "output_sha256": sha256(cert.output.tobytes()).hexdigest()}
        for layout, frame in frames.items():
            if layout == "arena":
                frame.audit_points(decoded[:n])
                continue
            decoded_full, level = codec[layout].decode(frame.stream)
            if not np.array_equal(decoded_full, decoded[:n]) or not np.array_equal(level, frame.selectors):
                raise ArithmeticError("residue frame changed the fixed canonical values or radius tags")
        output.append({**dict(zip(IDENTITY, key, strict=True)), "old_union_miss": hard, "dense_bytes": 512*n,
            "source": hashes[filename], "wires": wire_info, "methods": methods})
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--follow-up", type=Path, required=True)
    p.add_argument("--lattice-library", type=Path, required=True)
    p.add_argument("--key-library", type=Path, required=True)
    p.add_argument("--residue-library", type=Path)
    p.add_argument("--scale-plane-library", type=Path)
    p.add_argument("--layouts", choices=("canonical", "direct", "integrated", "arena"), nargs="+",
                   default=("canonical", "direct"))
    p.add_argument("--hard-only", action="store_true")
    p.add_argument("--budget", type=int, choices=(44, 46), default=44)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--limit", type=int)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if ("direct" in args.layouts and not args.residue_library or
            {"integrated", "arena"} & set(args.layouts) and not args.scale_plane_library):
        p.error("the requested value layout needs its compiled native library")
    jobs = [(key, rows, args) for key, rows in chosen(args)]
    with ProcessPoolExecutor(args.workers) as pool, args.output.open("wb") as raw, \
            gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as stream, \
            io.TextIOWrapper(stream, encoding="utf-8") as text:
        for i, result in enumerate(pool.map(replay, jobs, chunksize=1), start=1):
            for row in result:
                text.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")
            text.flush()
            if i % 10 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} streams", flush=True)


if __name__ == "__main__":
    main()
