"""Joint coded-value and old-query projection replay with physical code-line gathers."""
import argparse
import json
from pathlib import Path

import numpy as np

from greedy_baselines import CODE_BUDGET, LINE, align, coded_bytes, encode, read_json_gzip
import hybrid_engine as engine
import compact_projection as compact
from shared_projection import old_features, reduce_features
from replay_join import read_operands, sha, write_gzip


def bytes_for_mask(bits, mask):
    lengths = (engine.D // 8) * bits.astype(np.int64) + 4 * (bits < 16)
    tiles = lengths.reshape(-1, LINE)
    opened = mask.reshape(-1, LINE)
    bytes_read = align(32 + 8 * (len(tiles) + 1))
    for offsets, keep in zip(tiles, opened):
        if not keep.any():
            continue
        end = np.cumsum(offsets) + LINE // 4
        start = end - offsets
        lines = {0}
        for lo, hi in zip(start[keep] // LINE, (end[keep] - 1) // LINE):
            lines.update(range(lo, hi + 1))
        bytes_read += LINE * len(lines)
    assert bytes_read <= coded_bytes(bits)
    return bytes_read


def run(args):
    mf = json.loads(args.manifest.read_bytes())
    encoded = read_json_gzip(args.formats)
    fmt = {(r["prompt"], r["layer"], r["group"], r["pool"]): r["layouts"]["deflate"]
           for r in encoded["layouts"]}
    rows = []
    engine.RESIDUAL_BITS = args.residual_bits
    engine.RESIDUAL_MARGIN = args.residual_margin
    engine.TAIL_PRIORITY = args.tail_priority
    engine.COMPRESS_SPOOL = args.compress_spool
    for p in mf["prompts"]:
        if args.prompt and p["id"] not in args.prompt:
            continue
        for fn, digest in p["layer_file_sha256"].items():
            qraw, kraw, vraw = read_operands(args.captures, p, fn, digest)
            layer = int(Path(fn).stem.rsplit("_", 1)[1])
            if args.layer and layer not in args.layer:
                continue
            for g in range(2):
                dim, h, b = engine.D, engine.H, LINE
                qraw_group = engine.decode(qraw[:, g * h:(g + 1) * h])
                keys, raw_v = engine.decode(kraw[:, g]), engine.decode(vraw[:, g])
                first = (p["query_positions"][0] + 1 - 64) // b * b
                kint = compact.integer_tiles(keys[:first].reshape(-1, b, dim), (1, 2))
                kbytes = fmt[p["id"], layer, g, first]["packed"]
                full_bits, _ = encode(raw_v[:first], CODE_BUDGET)
                for tolerance in args.budget:
                    epsilon = engine.ci.down(engine.ci.down(0.05 - tolerance) / engine.ci.up(1 + tolerance))
                    engine.TARGET = epsilon
                    event_codes, stored = encode(raw_v[:first], tolerance)
                    v = np.concatenate([stored, raw_v[first:]])
                    stat, cap = engine.seal(v[:first])
                    old = None
                    for ix in [0, *args.offset]:
                        if ix >= len(p["query_positions"]):
                            continue
                        pos = p["query_positions"][ix]
                        n = pos + 1
                        q = qraw_group[ix]
                        packed_key = kbytes + 256 * (n - first)
                        modes = ["static", "shared"] if ix > 0 else ["shared"]
                        for mode in modes:
                            write = ix == 0 and mode == "shared"
                            shared = mode == "shared"
                            prior_direction = old["q"] if old is not None and shared else q
                            prior_feature = reduce_features(compact.feature(prior_direction, kint), 1)
                            bank = [old_features(old, prior_feature)] if old is not None and shared else []
                            row, new = engine.execute(q, keys[:n], v[:n], first, stat, cap, bank, write,
                                capture_hook=lambda r, feat, mask, paid, c: compact.capture(
                                    prior_feature, r, mask, paid, c, "shared"))
                            fallback = row["fallback"]
                            width = row.get("widths", np.full(first // LINE, args.residual_bits or 16))
                            mask = (np.ones(first, dtype=bool) if fallback else row.pop("mask"))
                            if new is not None:
                                old = new
                            price = engine.ledger(n, first, row["kept"], bool(bank), write, len(bank), packed_key)
                            direction, mean, old_mask = compact.concrete_sizes(first)
                            archive = direction + mean // h + old_mask
                            extra = (archive if bank else 0) + (archive + 2 * align(first) if write else 0)
                            old_bill = price["old_read"] + price["snapshot_write"] + price["pending_feature_read_write"]
                            code_bytes = bytes_for_mask(event_codes, mask) + 256 * (n - first)
                            total = price["packed_kv_total"] + code_bytes - price["value_read"] + extra - old_bill
                            if args.residual_bits == 0:
                                # Variable-width tile records have dedicated aligned data
                                # and a byte tag plus an eight-byte scratch directory entry.
                                expected_spool = align(2 * h * first)
                                actual_spool = sum(align(int(x) * h * b // 8) for x in width)
                                directory = align(9 * len(width))
                                total += 3 * (actual_spool + directory - expected_spool)
                            if args.tail_priority and not fallback:
                                ntiles = first // LINE
                                recorded = np.array([align(int(x) * h * b // 8) for x in width])
                                scratch_directory = align(9 * ntiles) if args.residual_bits == 0 else 0
                                exponents = align(2 * h * ntiles)
                                # Accumulate the 257 radii on the initial K pass.
                                # Open just the correction tiles on the final pass.
                                opens = mask.reshape(-1, b).any(1)
                                total -= int(recorded.sum()) + scratch_directory + exponents + align(4 * ntiles)
                                total -= int(recorded[~opens].sum())
                                total += 2 * align(2 * ntiles) + 2 * align(h * 257 * 8)
                                if args.compress_spool:
                                    compact_spool = row["compressed_spool"]
                                    total += int((compact_spool - recorded).sum()) + align(8 * (ntiles + 1))
                                    total += int((compact_spool[opens] - recorded[opens]).sum()) + align(8 * (ntiles + 1))
                            if fallback:
                                total += packed_key
                            full = packed_key + coded_bytes(full_bits) + 256 * (n - first)
                            pressure = engine.ci.up(engine.ci.up(engine.ci.up(1. + tolerance) *
                                                                   max(row["bound"])) + tolerance)
                            assert pressure <= 0.05
                            rows.append(dict(prompt=p["id"], workload=p["workload"], layer=layer, group=g, residual_bits=args.residual_bits,
                                             position=pos, offset=ix, n=n, pool=first, mode=mode, budget=tolerance, residual_margin=args.residual_margin, tail_priority=args.tail_priority, compress_spool=args.compress_spool,
                                             total=total, full_coded=full, packed_key=packed_key, coded_value=code_bytes,
                                             kept=row["kept"], fallback=fallback, full_pressure=float(pressure),
                                             summary_pressure=max(row["bound"]), archive=archive,
                                             residual_widths={str(b): int((width == b).sum()) for b in (4,6,8,16)}, old_traffic=extra))
            print(p["id"], layer, flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("captures", "manifest", "formats", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--residual-bits", type=int, choices=[0, 4, 6, 8, 16], default=16)
    parser.add_argument("--compress-spool", action="store_true")
    parser.add_argument("--tail-priority", action="store_true")
    parser.add_argument("--residual-margin", type=float, default=.006)
    parser.add_argument("--offset", nargs="+", type=int, default=[7, 31, 63])
    parser.add_argument("--budget", nargs="+", type=float, default=[0.01, 0.02, 0.03])
    parser.add_argument("--layer", nargs="+", type=int)
    parser.add_argument("--prompt", nargs="+")
    args = parser.parse_args()
    if args.compress_spool and (not args.tail_priority or args.residual_bits != 16):
        parser.error("lossless spool compression requires tail priority and 16-bit residuals")
    rows = run(args)
    write_gzip(args.output, dict(source_sha256=sha(Path(__file__)), engine_sha256=sha(Path(engine.__file__)),
                                manifest_sha256=sha(args.manifest), formats_sha256=sha(args.formats), rows=rows))


if __name__ == "__main__":
    main()
