#!/usr/bin/env python3
"""Verify the same PCG64 row marks and paid first-entry events without a draw stream."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from audit_paid_signed import Paid
from kv_cert_intervals import down, exp_bounds, up
from replay_signed_prefix import SignedCache, SignedPlan
import replay_split_prefix as base


PAGE = base.PAGE
LAYOUT = (0, 1, 2, 3, 7)


class PageMarks:
    """Regenerate one page of Float64 uniforms from the call's retained seed."""

    def __init__(self, seed):
        self.base = np.random.PCG64(np.random.SeedSequence(seed))
        self.pages_read = 0

    def draw(self, page):
        machine = self.base.jumped(0)
        machine.advance(page * PAGE)
        self.pages_read += 1
        return 1. - np.random.Generator(machine).random(PAGE)


def pages_at_level(levels, stage):
    for page, block in enumerate(levels.reshape(-1, PAGE)):
        rows = np.flatnonzero(block == stage)
        if len(rows):
            yield page, rows, page * PAGE + rows


def read_paid(case, marks, stages, pivot):
    pivot_lo, pivot_hi, pivot_nominal = pivot
    levels = case.layout
    events = np.full((len(case.q), case.m), base.END, dtype=np.int64)
    heavy = np.zeros(events.shape, dtype=bool)
    for stage, next_stage in zip(levels, levels[1:]):
        ask = []
        for page, rows, ids in pages_at_level(case.level, stage):
            u = marks.draw(page)[rows]
            lo, hi = case.lo[:, ids], case.hi[:, ids]
            wlo, whi = exp_bounds(down(lo - pivot_hi[:, None]), up(hi - pivot_lo[:, None]))
            whi = np.minimum(whi, 1.)
            possible = np.searchsorted(-base.GRID, -up(whi / u), side="left")
            first = np.minimum(possible, base.END - 1)
            active = possible <= stages[:, None]
            uncertain = active & (wlo < up(base.GRID[first] * u))
            request = (uncertain | (whi >= base.GRID[stages, None])).any(0)
            events[:, ids[~request]] = np.where(active[:, ~request], possible[:, ~request], base.END)
            ask.append(ids[request])
        if ask:
            case.open(np.concatenate(ask), stage, next_stage)
    for page, rows, ids in pages_at_level(case.level, 7):
        u = marks.draw(page)[rows]
        weights = np.exp(case.exact_logits[:, ids] - pivot_nominal[:, None])
        event = np.searchsorted(-base.GRID, -weights / u, side="left")
        events[:, ids] = np.where(event <= stages[:, None], event, base.END)
        heavy[:, ids] = weights >= base.GRID[stages, None]
    return events, heavy


def compare_marks(seed, pool):
    generated = 1. - np.random.default_rng(np.random.SeedSequence(seed)).random(pool)
    page_source = PageMarks(seed)
    for offset in range(0, pool, PAGE):
        np.testing.assert_array_equal(page_source.draw(offset // PAGE), generated[offset:offset + PAGE])


def audit_queries(args):
    manifest = json.loads(args.manifest.read_bytes())
    stages = base.stop_sets(args.archive, args.stops)
    with gzip.open(args.signed, "rt") as stream:
        expected = {base.identity(row): row for row in json.load(stream)["rows"]}
    for num, prompt in enumerate(manifest["prompts"]):
        name = prompt["id"]
        for filename, digest in prompt["layer_file_sha256"].items():
            layer = int(Path(filename).stem.split("_")[-1])
            if num in (0, 4):
                qw, kw, _ = base.read_operands(args.captures, prompt, filename, digest)
            for group in range(2):
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    identity = name, layer, group, pos
                    previous = stages[identity]["first_entry"]
                    assert not previous["fallback"]
                    n, m = previous["n"], previous["pool"]
                    seed = [7, num, layer, group, pos]
                    compare_marks(seed, m)
                    report = {
                        "prompt": name, "layer": layer, "group": group, "position": pos,
                        "pool": m, "identical_row_marks": True,
                    }
                    if num in (0, 4) and offset in (0, 63):
                        if m not in compiled:
                            words = kw[:m, group]
                            exponents = ((words >> 7) & 255).astype(np.uint8)
                            plan = SignedPlan.encode(words)
                            widths = base.exact_widths(exponents, LAYOUT, "row")
                            compiled[m] = SignedCache.encode(words, widths, plan, LAYOUT, "row")
                        q = base.li.decode(qw[offset, group * 6:group * 6 + 6])
                        tail = base.li.decode(kw[m:n, group])
                        case = Paid(compiled[m], LAYOUT, q, tail)
                        pivot = case.pivot()
                        source = PageMarks(seed)
                        events, heavy = read_paid(case, source, np.asarray(previous["levels"]), pivot)
                        reference = expected[identity]
                        arm = base.name_of("row", "signed", LAYOUT)
                        assert case.bytes == reference["methods"][arm]["paid_key_bytes"]
                        assert base.digest(events.astype("<u2")) == reference["censored_first_entry_sha256"]
                        assert base.digest(heavy) == reference["exact_heavy_sha256"]
                        assert base.digest((events < base.END).any(0)) == reference["exact_sample_sha256"]
                        report |= {"paid_key_bytes": case.bytes, "regenerated_pages": source.pages_read,
                                   "peak_uniform_buffer": PAGE}
                    yield report
        print(name, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("captures", "manifest", "archive", "stops", "signed", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    rows = list(audit_queries(args))
    paid = [r for r in rows if "paid_key_bytes" in r]
    assert len(rows) == 256 and len(paid) == 16
    metadata = {name: base.sha(getattr(args, name)) for name in ("manifest", "archive", "stops", "signed")}
    base.write_gzip(args.output, {"sha256": metadata | {"source": base.sha(Path(__file__))},
                                 "calls": len(rows), "physical_calls": len(paid), "rows": rows})
    print(f"{len(rows)} exact mark streams and {len(paid)} paid retrievals agree.")


if __name__ == "__main__":
    main()
