#!/usr/bin/env python3
"""Replay packed pointwise caps on sealed BF16 cache chunks at fixed Li levels."""

import argparse
from dataclasses import dataclass
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

import replay_li_levels as li
from kv_cert_intervals import (
    _inverse_sqrt_bounds, box_scores, distance_upper, down, exp_bounds,
    norm_bounds, scores, up,
)
from kv_region_tree import round_bf16
from replay_leaf_width import CHUNK, KEY_BYTES, read_operands, split_once, stats
from replay_kv_region_index import spatial_members


D = 128
TILE_ROWS = 128
MODELED_SCAN_BYTES = 84
CANDIDATE_STAGES = (0.05, 0.2, 0.3)
GRIDS = {"li": tuple(range(161)), "li_dyadic": tuple(range(0, 161, 4)),
         "bennett": tuple(range(161)), "bennett_blind": tuple(range(161))}
LIGHT_ALLOWED = frozenset(("li", "li_dyadic", "bennett_blind"))


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def bf16_words(keys):
    words = keys.astype("<f4").view("<u4")
    assert np.all(words & 65535 == 0)
    return (words >> 16).astype("<u2")


def pack(codes, bits):
    assert codes.dtype == np.uint8 and np.all(codes < 2**bits)
    if bits == 8:
        return np.ascontiguousarray(codes)
    positions = np.arange(bits, dtype=np.uint8)
    planes = (codes[..., None] >> positions) & 1
    return np.packbits(planes.reshape(*codes.shape[:-1], -1), axis=-1, bitorder="little")


def unpack(payload, bits, channels):
    if bits == 8:
        return payload
    planes = np.unpackbits(payload, axis=-1, count=bits * channels, bitorder="little")
    planes = planes.reshape(*payload.shape[:-1], channels, bits)
    return np.bitwise_or.reduce(planes << np.arange(bits, dtype=np.uint8), axis=-1)


def align(size, grain):
    return (size + grain - 1) // grain * grain


def storage(parts):
    sizes = {name: array.nbytes for name, array in parts.items()}
    return dict(
        streams=sizes,
        logical_bytes=sum(sizes.values()),
        aligned_64_bytes=sum(align(size, 64) for size in sizes.values()),
        aligned_128_bytes=sum(align(size, 128) for size in sizes.values()),
    )


def enclosing_f16_upper(values):
    with np.errstate(over="ignore"):
        proposal = values.astype("<f2")
        proposal = np.where(proposal < values, np.nextafter(proposal, np.float16(np.inf)), proposal)
    assert np.all(proposal >= values)
    return proposal


def powers_of_two_cover(values):
    mantissa, exponent = np.frexp(values)
    exponent = exponent - (mantissa == 0.5)
    return np.where(values == 0, 0, exponent).astype("<i2")


def quant_grid(low, high, bits):
    # Reserve one step to snap the origin down to a multiple of the step.
    exponent = powers_of_two_cover((high - low) / (2**bits - 2))
    origin = np.ldexp(np.floor(np.ldexp(low, -exponent)), exponent).astype("<f4")
    return origin, exponent


def key_order(keys):
    end = len(keys) // CHUNK * CHUNK
    members = np.arange(len(keys)).reshape(-1, 32)
    members[:end // 32] = spatial_members(keys[:end])
    for _ in range(3):
        members = split_once(keys, members)
    flat = members.ravel()
    assert np.array_equal(np.sort(flat), np.arange(len(keys)))
    return flat


@dataclass(frozen=True)
class Box:
    width: int
    bits: int
    payload: np.ndarray
    origin: np.ndarray | None = None
    exponent: np.ndarray | None = None

    @classmethod
    def encode(cls, keys, width, bits):
        leaves = keys.reshape(-1, CHUNK // width, width, D)
        extrema = np.stack((leaves.min(axis=2), leaves.max(axis=2)), axis=2)
        if bits == 16:
            return cls(width, bits, bf16_words(extrema))
        low = extrema[:, :, 0].min(axis=1)
        high = extrema[:, :, 1].max(axis=1)
        origin, exponent = quant_grid(low, high, bits)
        grid = np.ldexp(extrema - origin[:, None, None, :], -exponent[:, None, None, :])
        codes = np.stack((np.floor(grid[:, :, 0]), np.ceil(grid[:, :, 1])), axis=2)
        assert np.all((codes >= 0) & (codes < 2**bits))
        payload = pack(codes.reshape(len(low), CHUNK // width, 2 * D).astype(np.uint8), bits)
        encoded = cls(width, bits, payload, origin, exponent)
        lower, upper = encoded.decode()
        assert np.all(lower <= extrema[:, :, 0].reshape(-1, D))
        assert np.all(upper >= extrema[:, :, 1].reshape(-1, D))
        return encoded

    def decode(self):
        if self.bits == 16:
            values = li.decode(self.payload)
        else:
            codes = unpack(self.payload, self.bits, 2 * D).reshape(-1, CHUNK // self.width, 2, D)
            values = self.origin[:, None, None, :] + np.ldexp(
                codes.astype(np.float64), self.exponent[:, None, None, :])
        return values[:, :, 0].reshape(-1, D), values[:, :, 1].reshape(-1, D)

    def score_intervals(self, q):
        lower, upper = self.decode()
        lower, upper = box_scores(q, lower, upper)
        return np.repeat(lower[0], self.width, axis=1), np.repeat(upper[1], self.width, axis=1)

    def append(self):
        parts = {"endpoints": self.payload[0]}
        if self.bits != 16:
            parts.update(origin=self.origin[0], grid_exponent=self.exponent[0])
        parts["member_map"] = np.empty(CHUNK, dtype="<u2")
        return storage(parts)


def lloyd_book(block, bits):
    levels = 2**bits
    ordered = np.sort(block, axis=0)
    cumsum = np.vstack((np.zeros(D), np.cumsum(ordered, axis=0)))
    centers = ordered[(np.arange(levels) * 2 + 1) * len(ordered) // (2 * levels)]
    channels = np.arange(D)
    for _ in range(8):
        split = (centers[1:] + centers[:-1]) * 0.5
        cuts = np.vstack((np.zeros(D, dtype=int), np.stack([
            np.searchsorted(ordered[:, j], split[:, j], side="right") for j in channels
        ], axis=1), np.full(D, len(ordered))))
        totals = np.diff(cumsum[cuts, channels], axis=0)
        counts = np.diff(cuts, axis=0)
        centers = np.divide(totals, counts, out=centers.copy(), where=counts > 0)
    centers = round_bf16(centers)
    split = (centers[1:] + centers[:-1]) * 0.5
    codes = np.stack([np.searchsorted(split[:, j], block[:, j]) for j in channels], axis=1)
    return bf16_words(centers), codes.astype(np.uint8)


@dataclass(frozen=True)
class RowCodes:
    bits: int
    payload: np.ndarray
    origin: np.ndarray | None
    exponent: np.ndarray | None
    book: np.ndarray | None
    diagonal: np.ndarray
    radius: np.ndarray

    @classmethod
    def encode(cls, keys, method, bits):
        blocks = keys.reshape(-1, CHUNK, D)
        book, origin, exponent = None, None, None
        if method == "lloyd":
            fitted = [lloyd_book(block, bits) for block in blocks]
            book = np.stack([data[0] for data in fitted])
            codes = np.stack([data[1] for data in fitted])
            decoded = np.take_along_axis(li.decode(book), codes, axis=1)
        else:
            if method == "linear":
                low, high = blocks.min(axis=1), blocks.max(axis=1)
            elif method == "trim":
                low, high = np.quantile(blocks, (0.01, 0.99), axis=1)
            else:
                raise ValueError(method)
            origin, exponent = quant_grid(low, high, bits)
            grid = np.ldexp(blocks - origin[:, None, :], -exponent[:, None, :])
            codes = np.clip(np.rint(grid), 0, 2**bits - 1).astype(np.uint8)
            decoded = origin[:, None, :] + np.ldexp(codes.astype(np.float64), exponent[:, None, :])
        # Use per-channel power-of-two scaling in a Cauchy bound. Half the
        # residual amplitude exponent balances the two factors under flat q.
        rms = np.sqrt(np.mean((blocks - decoded)**2, axis=1))
        diagonal = (powers_of_two_cover(rms) // 2).astype("<i2")
        dist = distance_upper(np.ldexp(blocks, -diagonal[:, None, :]),
                              np.ldexp(decoded, -diagonal[:, None, :]))
        radius = enclosing_f16_upper(dist)
        cap = cls(bits, pack(codes, bits), origin, exponent, book, diagonal, radius)
        assert np.array_equal(cap.decode(), decoded)
        return cap

    def decode(self):
        codes = unpack(self.payload, self.bits, D)
        if self.book is not None:
            return np.take_along_axis(li.decode(self.book), codes, axis=1)
        return self.origin[:, None, :] + np.ldexp(codes.astype(np.float64), self.exponent[:, None, :])

    def score_intervals(self, q):
        decoded = self.decode().reshape(-1, D)
        lower, upper = scores(q, decoded)
        q_norm = norm_bounds(np.ldexp(q[:, None, :], self.diagonal[None, :, :]))[1]
        slack = up(up(q_norm[..., None] * self.radius) * _inverse_sqrt_bounds(D)[1]).reshape(len(q), -1)
        return down(lower - slack), up(upper + slack)

    def append(self):
        parts = dict(codes=self.payload[0], metric_exponent=self.diagonal[0], radius=self.radius[0])
        if self.book is not None:
            parts["codebook"] = self.book[0]
        else:
            parts.update(origin=self.origin[0], grid_exponent=self.exponent[0])
        return storage(parts)


@dataclass(frozen=True)
class Oracle:
    width: int

    def score_intervals(self, raw_lo, raw_hi):
        grouped = raw_lo.reshape(6, -1, self.width)
        lower = np.repeat(grouped.min(axis=2), self.width, axis=1)
        grouped = raw_hi.reshape(6, -1, self.width)
        upper = np.repeat(grouped.max(axis=2), self.width, axis=1)
        return lower, upper

    def append(self):
        return storage({"member_map": np.empty(CHUNK, dtype="<u2")})


def caps_for(keys, perm, methods):
    end = len(keys) // CHUNK * CHUNK
    spatial = keys[perm[:end]]
    chronological = keys[:end]
    result = {}
    for name in methods:
        kind, config = name.split("-", 1)
        if kind == "oracle":
            result[name] = Oracle(int(config)), perm[:end]
        elif kind == "box":
            width, bits = map(int, config.split("-"))
            result[name] = Box.encode(spatial, width, bits), perm[:end]
        else:
            result[name] = RowCodes.encode(chronological, kind, int(config)), np.arange(end)
    return result


def light_need_exact(lower, upper, uniforms, levels, grid_indices):
    # Enclose the cutoff ratio and check the downward-threshold entry stage.
    # A possible heavy key is always read. A definitely light key contributes
    # to the replay with coefficient tau once its inclusion is decided.
    indices = np.asarray(grid_indices)
    grid = li.GRID[indices]
    entry = np.searchsorted(-grid, -up(upper / uniforms), side="left")
    ix = np.minimum(entry, len(grid) - 1)
    entry_active = (entry != len(grid)) & (indices[ix] <= levels[:, None])
    cutoff_hi = up(grid[ix] * uniforms)
    ambiguous = entry_active & (lower < cutoff_hi)
    possible_heavy = upper >= li.GRID[levels, None]
    return (ambiguous | possible_heavy).any(axis=0)


def snapshot(indices, candidate, pivot_need, sample, n, m, metadata, fallback):
    end = len(indices)
    cold_sample = sample[indices]
    tail = n - end
    tail_pool_sample = int(sample[end:].sum())
    if fallback:
        candidate = np.ones(end, dtype=bool)
    pivot_extra = pivot_need & ~candidate
    read = candidate | pivot_need
    tile_rows = TILE_ROWS * int(read.reshape(-1, TILE_ROWS).any(axis=1).sum())
    union = int(read.sum())
    extra = KEY_BYTES * (union + tail - (int(sample.sum()) + n - m))
    return dict(
        candidate_sampled_rows=int((candidate & cold_sample).sum()),
        candidate_unsampled_rows=int((candidate & ~cold_sample).sum()),
        pivot_pool_rows=int(pivot_need.sum()),
        pivot_extra_rows=int(pivot_extra.sum()),
        pivot_extra_unsampled_rows=int((pivot_extra & ~cold_sample).sum()),
        final_sampled_rows_value_only=int((~read & cold_sample).sum()),
        sampled_pool_tail_rows=tail_pool_sample,
        unsampled_pool_tail_rows=m - end - tail_pool_sample,
        exact_window_rows=n - m,
        exact_value_bytes=KEY_BYTES * (n if fallback else int(sample.sum()) + n - m),
        raw_key_rows=union + tail,
        raw_key_bytes=KEY_BYTES * (union + tail),
        key_logical_bytes=KEY_BYTES * (union + tail) + metadata["logical_bytes"],
        key_aligned_64_bytes=KEY_BYTES * (union + tail) + metadata["aligned_64_bytes"],
        key_aligned_128_bytes=KEY_BYTES * (union + tail) + metadata["aligned_128_bytes"],
        key_whole_128row_tile_bytes=KEY_BYTES * (tile_rows + tail) + metadata["aligned_128_bytes"],
        excess_over_sample_key_floor_aligned128=extra + metadata["aligned_128_bytes"],
        falls_below_modeled_scan_excess=extra + metadata["aligned_128_bytes"] < MODELED_SCAN_BYTES * m,
    )


def measured_query(q, keys, n, m, perm, caps, uniforms, stages):
    logits = (q @ keys[:n].T) / math.sqrt(D)
    pivots = logits.max(axis=1)
    weights = np.exp(logits[:, :m] - pivots[:, None])
    raw_lo, raw_hi = scores(q, keys[:n])
    pivot_lo, pivot_hi = raw_lo.max(axis=1), raw_hi.max(axis=1)
    sample_masks = {}
    end = m // CHUNK * CHUNK
    for name, stage in stages.items():
        levels, grid_indices, fallback = stage["levels"], stage["grid_indices"], stage["fallback"]
        levels = np.asarray(levels, dtype=np.int64)
        assert levels.shape == (6,) and np.all((0 <= levels) & (levels < len(li.GRID)))
        sample = (weights >= li.GRID[levels, None] * uniforms).any(axis=0)
        expected = stage.get("sampled_rows")
        if expected is not None and not fallback:
            assert int(sample.sum()) == expected, (name, stage, int(sample.sum()))
        if "historical_leaf_oracle" in stage:
            threshold = li.GRID[levels, None] * uniforms[perm]
            for width, count in stage["historical_leaf_oracle"].items():
                cap = weights[:, perm].reshape(6, -1, int(width)).max(axis=2)
                assert int((cap.repeat(int(width), axis=1) >= threshold).any(axis=0).sum()) == count
        sample_masks[name] = (levels, grid_indices, fallback, sample)
        stage["reconstructed_sampled_pool_rows"] = int(sample.sum())
        stage["cold_sampled_rows"] = int(sample[:end].sum())
        stage["methods"] = {}
    for name, (cap, order) in caps.items():
        if isinstance(cap, Oracle):
            lower, upper = cap.score_intervals(raw_lo[:, order], raw_hi[:, order])
        else:
            lower, upper = cap.score_intervals(q)
            assert np.all(lower <= logits[:, order]) and np.all(upper >= logits[:, order]), name
        # With inclusive comparison the final lower pivot has a witness
        # in the tail or in these rows. Scanning each head by decreasing
        # cap until the next cap is strictly below the current best lower
        # bound opens exactly this union, under ideal deduplicated storage.
        pivot_need = (upper >= pivot_lo[:, None]).any(axis=0)
        lo, hi = exp_bounds(down(lower - pivot_hi[:, None]), up(upper - pivot_lo[:, None]))
        hi = np.minimum(hi, 1.0)
        meta = {
            key: value * (end // CHUNK)
            for key, value in cap.append().items() if key != "streams"
        }
        for stop_name, (levels, grid_indices, fallback, sample) in sample_masks.items():
            ordered_draws = uniforms[order]
            candidate = (hi >= down(li.GRID[levels, None] * ordered_draws)).any(axis=0)
            assert np.all(candidate | ~sample[order])
            entry = snapshot(order, candidate, pivot_need, sample, n, m, meta, fallback)
            entry["synopsis"] = meta
            entry["upper_slack_p50"] = float(np.median(upper - logits[:, order]))
            if isinstance(cap, RowCodes) and stages[stop_name]["light_allowed"]:
                careful = light_need_exact(lo, hi, ordered_draws, levels, grid_indices)
                entry["light_only"] = snapshot(order, careful, pivot_need, sample, n, m, meta, fallback)
            stages[stop_name]["methods"][name] = entry


def stop_sets(archived_path, external_path):
    with gzip.open(archived_path, "rt") as source:
        archived = json.load(source)
    identity = lambda row: (row["prompt"], row["layer"], row["group"], row["position"])
    sets = {}
    for row in archived["rows"]:
        if row["epsilon"] not in CANDIDATE_STAGES:
            continue
        key = identity(row)
        sets.setdefault(key, {})[f"sealed_{row['epsilon']:0.2f}"] = dict(
            levels=row["levels"], grid_indices=tuple(range(len(li.GRID))),
            fallback=False, sampled_rows=row["sampled_rows"], light_allowed=True,
            n=row["n"], pool=row["pool"],
            historical_leaf_oracle={width: method["oracle"]["candidate_rows"]
                                    for width, method in row["widths"].items()},
        )
    if external_path is None:
        return sets
    opener = gzip.open if external_path.suffix == ".gz" else open
    with opener(external_path, "rt") as source:
        data = json.load(source)
    rows = data["rows"] if isinstance(data, dict) else data
    missing = set(sets)
    for row in rows:
        key = identity(row)
        if key not in sets:
            raise ValueError(f"External stopping row missing from sealed receipt: {key}")
        if key not in missing:
            raise ValueError(f"Duplicate external stopping row: {key}")
        missing.remove(key)
        for name, method in row["methods"].items():
            grid_indices = tuple(method.get("grid_indices", data.get("grid_indices", {}).get(name,
                                                 GRIDS.get(name, tuple(range(len(li.GRID)))))))
            assert grid_indices and all(0 <= ix < len(li.GRID) for ix in grid_indices)
            assert tuple(sorted(set(grid_indices))) == grid_indices
            raw_levels = method.get("levels") or [None] * 6
            fallback = bool(np.any(method["fallback"]))
            assert len(raw_levels) == 6 and (fallback or all(level is not None for level in raw_levels))
            levels = [level if level is not None else grid_indices[-1] for level in raw_levels]
            assert all(level in grid_indices for level in levels)
            if name == "li":
                assert levels == sets[key]["sealed_0.05"]["levels"]
                assert method["sampled_rows"] == sets[key]["sealed_0.05"]["sampled_rows"]
            sets[key][name] = dict(levels=levels, grid_indices=grid_indices, fallback=fallback,
                                   light_allowed=bool(method.get("light_allowed", name in LIGHT_ALLOWED)),
                                   sampled_rows=method.get("sampled_rows"), n=row["n"], pool=row["pool"])
    if missing:
        raise ValueError(f"Missing {len(missing)} external stopping rows; example: {min(missing)}")
    return sets


def replay(args):
    prompts = json.loads(args.manifest.read_bytes())["prompts"]
    offsets = json.loads(args.manifest.read_bytes())["primary_offsets"]
    stops = stop_sets(args.archived, args.stops)
    rows, append = [], {}
    for pidx, prompt in enumerate(prompts):
        if args.prompt and prompt["id"] not in args.prompt:
            continue
        token_ids = np.load(args.captures / prompt["id"] / "token_ids.npy", allow_pickle=False)
        assert token_ids.dtype == np.dtype("<u4") and len(token_ids) == prompt["rows"]
        assert hashlib.sha256(token_ids.tobytes()).hexdigest() == prompt["token_ids_sha256_le_u32"]
        for layer_file, layer_hash in prompt["layer_file_sha256"].items():
            layer = int(Path(layer_file).stem.rsplit("_", 1)[-1])
            if args.layer and layer not in args.layer:
                continue
            qq, kk, _ = read_operands(args.captures, prompt, layer_file, layer_hash)
            for group in range(2):
                keys = li.decode(kk[:, group])
                last_m = None
                for j, pos in enumerate(prompt["query_positions"]):
                    offset = pos - prompt["query_positions"][0]
                    if offset not in offsets or (args.offset and offset not in args.offset):
                        continue
                    n = pos + 1
                    m = (n - 64) // 128 * 128
                    if m != last_m:
                        new_perm = key_order(keys[:m])
                        if last_m is None or m // CHUNK != last_m // CHUNK:
                            caps = caps_for(keys[:m], new_perm, args.methods)
                        else:
                            assert np.array_equal(perm[:m // CHUNK * CHUNK], new_perm[:m // CHUNK * CHUNK])
                        perm, last_m = new_perm, m
                    q = li.decode(qq[j, group * 6:(group + 1) * 6])
                    seed = [7, pidx, layer, group, pos]
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
                    uniforms = 1. - rng.random(m)
                    stages = stops[prompt["id"], layer, group, pos]
                    assert all(stage["n"] == n and stage["pool"] == m for stage in stages.values())
                    measured_query(q, keys, n, m, perm, caps, uniforms, stages)
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                                     group=group, position=pos, offset=offset, n=n, pool=m,
                                     sealed_prefix=m // CHUNK * CHUNK, seed=seed, stages=stages))
                for name, (cap, _) in caps.items():
                    counts = cap.append()
                    if name in append:
                        assert counts == append[name]
                    append[name] = counts
            print(f"{prompt['id']} layer {layer} complete ({len(rows)} queries)", flush=True)
    return rows, append


def summaries(rows):
    result = {}
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        result[workload] = {}
        for stage_name in selected[0]["stages"]:
            stages = [row["stages"][stage_name] for row in selected]
            summary = dict(
                queries=len(stages), fallback=sum(stage["fallback"] for stage in stages),
                sampled_pool_fraction=stats(stage["reconstructed_sampled_pool_rows"] / row["pool"]
                                            for row, stage in zip(selected, stages)),
                methods={},
            )
            for name, first in stages[0]["methods"].items():
                values = [stage["methods"][name] for stage in stages]
                for suffix in ("", "_light_only") if "light_only" in first else ("",):
                    entries = [value["light_only"] for value in values] if suffix else values
                    metric = lambda field, denominator: stats(
                        entry[field] / denominator(row) for entry, row in zip(entries, selected))
                    dense = lambda row: KEY_BYTES * row["n"]
                    summary["methods"][name + suffix] = dict(
                        key_bytes_over_dense=metric("key_aligned_128_bytes", dense),
                        logical_key_bytes_over_dense=metric("key_logical_bytes", dense),
                        whole_tile_key_bytes_over_dense=metric("key_whole_128row_tile_bytes", dense),
                        excess_over_sample_floor_bytes_per_pool_row=metric(
                            "excess_over_sample_key_floor_aligned128", lambda row: row["pool"]),
                        below_modeled_scan_excess=sum(entry["falls_below_modeled_scan_excess"]
                                                      for entry in entries),
                        pivot_extra_raw_fraction=metric("pivot_extra_rows", lambda row: row["n"]),
                        candidate_unsampled_fraction=metric("candidate_unsampled_rows", lambda row: row["n"]),
                        value_only_sample_fraction=metric("final_sampled_rows_value_only", lambda row: row["pool"]),
                        upper_slack_p50_by_query=stats(v["upper_slack_p50"] for v in values),
                    )
            result[workload][stage_name] = summary
    return result


def write_gzip(path, receipt):
    with path.open("wb") as stream:
        with gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as out:
                json.dump(receipt, out, separators=(",", ":"), allow_nan=False)
                out.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("archived", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stops", type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--layer", type=int, nargs="+")
    parser.add_argument("--offset", type=int, nargs="+")
    parser.add_argument("--methods", nargs="+", default=(
        "oracle-4", "box-4-16", "box-4-4", "box-4-8", "box-8-4",
        "linear-4", "trim-4", "lloyd-3", "lloyd-4",
    ))
    args = parser.parse_args()
    inputs = {"manifest": sha(args.manifest), "archived": sha(args.archived),
              "replay_script": sha(Path(__file__)), "external_stops": sha(args.stops) if args.stops else None}
    rows, append = replay(args)
    assert rows, "no selected sealed queries"
    receipt = dict(
        sha256=inputs, command=sys.argv,
        numpy=np.__version__, width=D, seal_rows=CHUNK, line_bytes=[64, 128], tile_rows=TILE_ROWS,
        modeled_scan_bytes_per_pool_row=MODELED_SCAN_BYTES,
        append_bytes_per_seal=append, summary=summaries(rows), rows=rows,
    )
    write_gzip(args.output, receipt)


if __name__ == "__main__":
    main()
