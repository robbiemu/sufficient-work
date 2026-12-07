#!/usr/bin/env python3
"""Recover the signed BF16 pilot's pivots and exact first entries using paid lines."""

from dataclasses import dataclass
import argparse
import gzip
import heapq
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, scores, up
from replay_split_prefix import D, END, GRID, KEY_BYTES, LINE, PAGE
import replay_split_prefix as base
from replay_signed_prefix import SignedCache, SignedPlan


@dataclass
class Band:
    stage: int
    width: int
    starts: np.ndarray
    loaded: np.ndarray
    data: np.ndarray

    @classmethod
    def empty(cls, stage, last, starts, pages):
        width = (stage - last) * D // 8
        lines = PAGE * width // LINE
        return cls(stage, width, starts, np.zeros((pages, lines), dtype=bool),
                   np.zeros((pages, lines, LINE), dtype=np.uint8))

    def read(self, stream, ids):
        page, row = np.divmod(ids, PAGE)
        first = row * self.width // LINE
        last = ((row + 1) * self.width - 1) // LINE
        count = self.loaded.shape[1]
        line_ids = np.unique(np.r_[page * count + first, page * count + last])
        lhs, rhs = np.divmod(line_ids, count)
        fresh = ~self.loaded[lhs, rhs]
        lhs, rhs = lhs[fresh], rhs[fresh]
        self.loaded[lhs, rhs] = True
        offsets = self.starts[lhs] + rhs * LINE
        self.data[lhs, rhs] = stream[offsets[:, None] + np.arange(LINE)]
        return self.data.reshape(len(self.starts), PAGE, self.width)[page, row]


class Paid:
    def __init__(self, cache, layout, query, tail):
        self.layout = layout
        self.q = query
        self.tail = tail
        self.stream = np.frombuffer(cache.stream, dtype=np.uint8)
        self.m = int(np.frombuffer(cache.metadata, dtype="<u8", count=1)[0])
        self.metadata = cache.metadata
        entries = np.frombuffer(self.metadata, dtype="<u8", offset=16, count=self.m // PAGE + 1)
        starts = (entries[:-1] >> 16).astype(np.int64)
        sizes = (entries[:-1] & 65535).astype(np.int64)
        self.fixed = len(self.metadata) + len(tail) * KEY_BYTES
        self.bands = {}
        start = starts + sizes * LINE + layout[0] * PAGE * D // 8
        for prev, lev in zip(layout, layout[1:]):
            self.bands[lev] = Band.empty(lev, prev, start, len(starts))
            start = start + PAGE * self.bands[lev].width
        prefix, self.level, paid = cache.read({lev: band.loaded for lev, band in self.bands.items()})
        self.fixed += paid - len(self.metadata)
        self.prefix = prefix
        exponent = ((prefix >> 7) & 255).astype(np.uint8)
        self.widths = base.exact_widths(exponent, layout, "row")
        self.lo = np.empty((len(query), self.m), dtype=np.float64)
        self.hi = np.empty_like(self.lo)
        tail_lo, tail_hi = scores(query, tail)
        self.p_lo, self.p_hi = tail_lo.max(1), tail_hi.max(1)
        self.exact_logits = np.empty_like(self.lo)
        self.p_nominal = (query @ tail.T / math.sqrt(D)).max(1)
        first = np.flatnonzero(self.level == layout[0])
        self.score(first, layout[0])
        self.score(np.flatnonzero(self.level == 7), 7)

    def score(self, ids, stage):
        if not len(ids):
            return
        if stage == 7:
            keys = base.li.decode(self.prefix[ids])
            lo, hi = scores(self.q, keys)
            self.p_lo = np.maximum(self.p_lo, lo.max(1))
            self.p_hi = np.maximum(self.p_hi, hi.max(1))
            exact_logits = self.q @ keys.T / math.sqrt(D)
            self.exact_logits[:, ids] = exact_logits
            self.p_nominal = np.maximum(self.p_nominal, exact_logits.max(1))
        else:
            prefix = self.prefix[ids]
            opposed = prefix | ((1 << self.widths[stage][ids]) - 1)
            a, b = base.li.decode(prefix), base.li.decode(opposed)
            low, high = box_scores(self.q, np.minimum(a, b), np.maximum(a, b))
            lo, hi = low[0], high[1]
            if stage != self.layout[0]:
                lo = np.maximum(lo, self.lo[:, ids])
                hi = np.minimum(hi, self.hi[:, ids])
        self.lo[:, ids], self.hi[:, ids] = lo, hi

    def open(self, ids, stage, next_stage):
        if not len(ids):
            return
        assert np.all(self.level[ids] == stage)
        row_data = self.bands[next_stage].read(self.stream, ids)
        bits = base.unpack_band(row_data.tobytes(), base.band_mask(self.widths[next_stage][ids], self.widths[stage][ids]))
        self.prefix[ids] |= bits.astype(np.uint16)
        self.level[ids] = next_stage
        self.score(ids, next_stage)

    def pivot(self):
        for head in range(len(self.q)):
            ids = np.flatnonzero(self.level < 7)
            queue = [(-float(self.hi[head, row]), int(row)) for row in ids]
            heapq.heapify(queue)
            while queue and -queue[0][0] >= self.p_lo[head]:
                _, row = heapq.heappop(queue)
                stage = self.level[row]
                next_stage = self.layout[self.layout.index(stage) + 1]
                self.open(np.array([row]), stage, next_stage)
                if next_stage < 7:
                    heapq.heappush(queue, (-float(self.hi[head, row]), row))
        assert np.all(self.hi[:, self.level < 7] < self.p_lo[:, None])
        return self.p_lo.copy(), self.p_hi.copy(), self.p_nominal.copy()

    def entry_and_heavy(self, u, stages, pivot):
        p_lo, p_hi, exact_pivot = pivot
        events = np.full((len(self.q), self.m), END, dtype=np.int64)
        heavy = np.zeros((len(self.q), self.m), dtype=bool)
        for stage, next_stage in zip(self.layout, self.layout[1:]):
            ids = np.flatnonzero(self.level == stage)
            if not len(ids):
                continue
            lo, hi = self.lo[:, ids], self.hi[:, ids]
            wl, wh = exp_bounds(down(lo - p_hi[:, None]), up(hi - p_lo[:, None]))
            wh = np.minimum(wh, 1.)
            possible = np.searchsorted(-GRID, -up(wh / u[ids]), side="left")
            first = np.minimum(possible, END - 1)
            active = possible <= stages[:, None]
            ambiguous = active & (wl < up(GRID[first] * u[ids]))
            possible_heavy = wh >= GRID[stages, None]
            need = (ambiguous | possible_heavy).any(0)
            events[:, ids[~need]] = np.where(active[:, ~need], possible[:, ~need], END)
            self.open(ids[need], stage, next_stage)
        ids = np.flatnonzero(self.level == 7)
        weight = np.exp(self.exact_logits[:, ids] - exact_pivot[:, None])
        event = np.searchsorted(-GRID, -weight / u[ids], side="left")
        events[:, ids] = np.where(event <= stages[:, None], event, END)
        heavy[:, ids] = weight >= GRID[stages, None]
        return events, heavy

    @property
    def bytes(self):
        return self.fixed + LINE * sum(int(band.loaded.sum()) for band in self.bands.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for f in ("captures", "manifest", "archive", "stops", "receipt", "output"):
        parser.add_argument(f, type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--layer", nargs="+", type=int)
    parser.add_argument("--group", nargs="+", type=int)
    parser.add_argument("--offset", nargs="+", type=int, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    stop = base.stop_sets(args.archive, args.stops)
    with gzip.open(args.receipt, "rt") as source:
        original = {base.identity(r): r for r in json.load(source)["rows"]}
    layout = (0, 1, 2, 3, 7)
    arm = base.name_of("row", "signed", layout)
    result = []
    for pi, prompt in enumerate(manifest["prompts"]):
        name = prompt["id"]
        if args.prompt and name not in args.prompt:
            continue
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            if args.layer and layer not in args.layer:
                continue
            qwords, kwords, _ = base.read_operands(args.captures, prompt, file, expected)
            for group in range(2):
                if args.group and group not in args.group:
                    continue
                packed = {}
                for offset in args.offset:
                    pos = prompt["query_positions"][offset]
                    ident = name, layer, group, pos
                    archived = stop[ident]["first_entry"]
                    assert not archived["fallback"]
                    n, m = archived["n"], archived["pool"]
                    if m not in packed:
                        words = kwords[:m, group]
                        exponent = ((words >> 7) & 255).astype(np.uint8)
                        plan = SignedPlan.encode(words)
                        widths = base.exact_widths(exponent, layout, "row")
                        cache = SignedCache.encode(words, widths, plan, layout, "row")
                        packed[m] = cache
                    q = base.li.decode(qwords[offset, group * 6:group * 6 + 6])
                    tail = base.li.decode(kwords[m:n, group])
                    p = Paid(packed[m], layout, q, tail)
                    pivot = p.pivot()
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pi, layer, group, pos])))
                    u = 1. - rng.random(m)
                    events, heavy = p.entry_and_heavy(u, np.array(archived["levels"]), pivot)
                    known = original[ident]
                    assert base.digest(events.astype("<u2")) == known["censored_first_entry_sha256"]
                    assert base.digest(heavy) == known["exact_heavy_sha256"]
                    assert base.digest((events < END).any(0)) == known["exact_sample_sha256"]
                    assert p.bytes == known["methods"][arm]["paid_key_bytes"], (ident, p.bytes, known["methods"][arm])
                    original_keys = base.li.decode(kwords[:n, group])
                    p_lo, p_hi = scores(q, original_keys)
                    assert np.array_equal(pivot[0], p_lo.max(1))
                    assert np.array_equal(pivot[1], p_hi.max(1))
                    assert np.array_equal(p.prefix[p.level == 7], kwords[:m, group][p.level == 7])
                    result.append(dict(prompt=name, workload=prompt["workload"], layer=layer, group=group,
                                       offset=offset, n=n, pool=m, paid_key_bytes=p.bytes,
                                       sampled_rows=int((events < END).any(0).sum()),
                                       exact_explicit_key_rows=int((p.level == 7).sum()),
                                       pivot_reads_match=True, entry_heavy_sample_hashes_match=True))
                    print(name, layer, group, offset, p.bytes, flush=True)
    assert result
    base.write_gzip(args.output, dict(
        source_sha256=base.sha(Path(__file__)),
        plan_source_sha256=base.sha(Path(base.__file__)),
        signed_codec_source_sha256=base.sha(Path(SignedCache.__module__.replace(".", "/") + ".py")),
        reference_receipt_sha256=base.sha(args.receipt), rows=result,
    ))


if __name__ == "__main__":
    main()

