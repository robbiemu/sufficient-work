#!/usr/bin/env python3
"""Price exact Li candidate reads through the existing packed BF16 reader."""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, scores, up
import replay_kv_progressive_key_mass as packed
from replay_join import (
    D, KEY_BYTES, MODELED_SCAN_BYTES, li, light_need_exact, read_operands,
    sha, stats, stop_sets, write_gzip,
)


@dataclass(frozen=True)
class Prefix:
    lo: np.ndarray
    hi: np.ndarray
    already_exact: np.ndarray
    directory_bytes: int
    prefix_bytes: int
    raw_pages_bytes: int
    full_packed_bytes: int

    @classmethod
    def encode(cls, words):
        cache = packed.Cache()
        cache.append(words)
        reader = packed.Reader(cache)
        assert len(reader.tail) == 0 and reader.n == len(words)
        lows, highs, raw = [], [], []
        for i, oracle in enumerate(words.reshape(-1, packed.PAGE, D)):
            prefix, widths = reader.peek(i)
            assert np.array_equal(reader.reveal(i, prefix, widths, packed.REGIONS), oracle)
            a = li.decode(prefix)
            b = a if widths is None else li.decode(prefix | ((1 << widths) - 1).astype(np.uint16))
            assert np.all(np.minimum(a, b) <= li.decode(oracle))
            assert np.all(np.maximum(a, b) >= li.decode(oracle))
            lows.append(np.minimum(a, b))
            highs.append(np.maximum(a, b))
            raw.append(widths is None)
        assert reader.fixed + reader.prefix + reader.raw + reader.suffix == reader.exact_bytes
        return cls(np.concatenate(lows), np.concatenate(highs), np.repeat(raw, packed.PAGE),
                   reader.fixed, reader.prefix, reader.raw, reader.exact_bytes)

    def report(self, mask, pivot_need, sample, n, m, fallback):
        exact_tail_bytes = KEY_BYTES * (n - m)
        if fallback:
            mask = np.ones(m, dtype=bool)
        needed = mask | pivot_need | self.already_exact
        asked = (mask | pivot_need) & ~self.already_exact
        pairs = asked.reshape(-1, 2).any(axis=1)
        suffix_rows = np.repeat(pairs, 2)
        suffix_bytes = packed.LINE * int(pairs.sum())
        whole_page_count = int(pairs.reshape(-1, packed.PAGE // 2).any(axis=1).sum())
        complete_scan = self.full_packed_bytes + exact_tail_bytes
        key_bytes = self.directory_bytes + self.prefix_bytes + self.raw_pages_bytes + exact_tail_bytes + suffix_bytes
        paired_floor = KEY_BYTES * (int(sample.sum()) + n - m)
        return dict(paid_key_bytes=key_bytes, complete_packed_key_scan_bytes=complete_scan,
                    directory_bytes=self.directory_bytes, prefix_bytes=self.prefix_bytes,
                    raw_page_bytes=self.raw_pages_bytes, suffix_line_bytes=suffix_bytes,
                    whole_page_suffix_key_bytes=key_bytes - suffix_bytes + whole_page_count * packed.PAGE * 64,
                    exact_tail_bytes=exact_tail_bytes, opened_suffix_lines=int(pairs.sum()),
                    opened_true_sample_rows=int((sample & suffix_rows).sum()),
                    opened_false_rows=int((~sample & asked).sum()),
                    incidental_neighbor_rows=int((suffix_rows & ~asked).sum()),
                    already_exact_pool_rows=int(self.already_exact.sum()),
                    extra_pivot_rows=int((pivot_need & ~mask & ~self.already_exact).sum()),
                    value_only_sample_rows=int((sample & ~needed & ~suffix_rows).sum()),
                    expected_paired_sample_key_floor=paired_floor,
                    excess_over_sample_floor=key_bytes - paired_floor,
                    below_84_B_per_pool_row=key_bytes - paired_floor < MODELED_SCAN_BYTES * m,
                    exact_value_bytes=KEY_BYTES * (n if fallback else int(sample.sum()) + n - m))


def query(q, keys, uniforms, synopsis, stages, n, m):
    logits = q @ keys[:n].T / math.sqrt(D)
    weights = np.exp(logits[:, :m] - logits.max(axis=1)[:, None])
    raw_lo, raw_hi = scores(q, keys[:n])
    raw_pivot_lo = raw_lo.max(axis=1)
    raw_pivot_hi = raw_hi.max(axis=1)
    corners_lo, corners_hi = box_scores(q, synopsis.lo, synopsis.hi)
    lo, hi = corners_lo[0], corners_hi[1]
    assert np.all(lo <= logits[:, :m]) and np.all(hi >= logits[:, :m])
    pivot_need = (hi >= raw_pivot_lo[:, None]).any(axis=0)
    weight_lo, weight_hi = exp_bounds(down(lo - raw_pivot_hi[:, None]), up(hi - raw_pivot_lo[:, None]))
    weight_hi = np.minimum(weight_hi, 1.)
    result = {}
    for name, stage in stages.items():
        levels = np.array(stage["levels"])
        sample = (weights >= li.GRID[levels, None] * uniforms).any(axis=0)
        if not stage["fallback"]:
            assert int(sample.sum()) == stage["sampled_rows"]
        possible = (weight_hi >= down(li.GRID[levels, None] * uniforms)).any(axis=0)
        assert np.all(possible | ~sample)
        result[name] = synopsis.report(possible, pivot_need, sample, n, m, stage["fallback"])
        if stage["light_allowed"]:
            necessary = light_need_exact(weight_lo, weight_hi, uniforms, levels, stage["grid_indices"])
            result[name + "_light_only"] = synopsis.report(necessary, pivot_need, sample, n, m, stage["fallback"])
    return result


def replay(args):
    manifest = json.loads(args.manifest.read_bytes())
    stages = stop_sets(args.archive, args.stops)
    for p_idx, p in enumerate(manifest["prompts"]):
        if args.prompt and p["id"] not in args.prompt:
            continue
        for file, expected in p["layer_file_sha256"].items():
            qwords, kwords, _ = read_operands(args.captures, p, file, expected)
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            for group in range(2):
                keys = li.decode(kwords[:, group])
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    if args.offset and offset not in args.offset:
                        continue
                    pos = p["query_positions"][offset]
                    n, m = pos + 1, (pos + 1 - 64) // 128 * 128
                    if m not in compiled:
                        compiled[m] = Prefix.encode(kwords[:m, group])
                    q = li.decode(qwords[offset, group * 6:group * 6 + 6])
                    seed = [7, p_idx, layer, group, pos]
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
                    u = 1. - rng.random(m)
                    frozen = stages[p["id"], layer, group, pos]
                    assert all(stage["n"] == n and stage["pool"] == m for stage in frozen.values())
                    yield dict(prompt=p["id"], workload=p["workload"], layer=layer, group=group,
                               position=pos, offset=offset, n=n, pool=m,
                               methods=query(q, keys, u, compiled[m], frozen, n, m))
            print(f"{p['id']} layer {layer} complete", flush=True)


def summarize(rows):
    result = {}
    for workload in sorted({r["workload"] for r in rows}):
        subset = [r for r in rows if workload == r["workload"]]
        result[workload] = {}
        for method in subset[0]["methods"]:
            arm = lambda r: r["methods"][method]
            result[workload][method] = dict(
                queries=len(subset),
                fraction_dense_bf16_key_bytes=stats(arm(r)["paid_key_bytes"] / (KEY_BYTES * r["n"]) for r in subset),
                fraction_packed_exact_key_bytes=stats(
                    arm(r)["paid_key_bytes"] / arm(r)["complete_packed_key_scan_bytes"] for r in subset),
                whole_page_suffix_fraction_bf16=stats(
                    arm(r)["whole_page_suffix_key_bytes"] / (KEY_BYTES * r["n"]) for r in subset),
                excess_per_pool_row=stats(arm(r)["excess_over_sample_floor"] / r["pool"] for r in subset),
                below_scan_excess=sum(arm(r)["below_84_B_per_pool_row"] for r in subset),
                value_only_sample_rows=stats(arm(r)["value_only_sample_rows"] for r in subset),
            )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "archive", "stops", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", nargs="+", type=int)
    args = parser.parse_args()
    rows = list(replay(args))
    receipt = dict(command=sys.argv, numpy=np.__version__, line_bytes=packed.LINE, page_rows=packed.PAGE,
                   sha256={"manifest": sha(args.manifest), "prior_archive": sha(args.archive),
                           "stops": sha(args.stops), "reader_source": sha(Path(packed.__file__)),
                           "exponent_dictionary": sha(packed.DICTFILE), "source": sha(Path(__file__))},
                   summary=summarize(rows), rows=rows)
    write_gzip(args.output, receipt)


if __name__ == "__main__":
    main()
