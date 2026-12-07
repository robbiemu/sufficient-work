#!/usr/bin/env python3
"""Check signed BF16 append invariants, raw fallback, and actual line sharing."""
import json
from pathlib import Path
import sys

import numpy as np

import replay_split_prefix as base
from replay_signed_prefix import SignedCache, SignedPlan


def seal(words, layout):
    exponent = ((words >> 7) & 255).astype(np.uint8)
    plan = SignedPlan.encode(words)
    widths = base.exact_widths(exponent, layout, "row")
    cache = SignedCache.encode(words, widths, plan, layout, "row")
    packed_words, level, paid = cache.read()
    assert np.array_equal(packed_words, words)
    assert np.all(level == 7)
    assert paid == len(cache.metadata) + len(cache.stream)
    return cache, plan, widths


def main():
    layout = (0, 1, 2, 3, 7)
    generator = np.random.default_rng(311)
    words = generator.integers(0, 32768, size=(384, 128), dtype=np.uint16)
    words = words % 32640 | (generator.integers(0, 2, words.shape, dtype=np.uint16) << 15)
    words[:128] = (words[:128] & 0x007f) | (127 << 7)
    words[256:384] = (words[256:384] & 0x807f) | (121 << 7)
    words[0, :6] = [0, 0x8000, 1, 0x8001, 0x7f7f, 0xff7f]
    before = b""
    stores = {}
    for rows in (128, 256, 384):
        cache, plan, widths = seal(words[:rows], layout)
        assert cache.stream.startswith(before)
        before = cache.stream
        stores[rows] = (cache, plan, widths)
    cache, plan, widths = stores[384]
    assert plan.raw_pages.tolist() == [False, True, False]
    ids = np.zeros(len(words), dtype=bool)
    ids[5] = True
    lines = {}
    paid_rows = {}
    for old, lev in zip(layout, layout[1:]):
        selected, completed = base.line_cover(ids, lev - old, plan.raw_pages)
        lines[lev] = selected
        paid_rows[lev] = np.flatnonzero(completed).tolist()
        assert int(selected.sum()) == 1
    read_words, level, paid = cache.read(lines)
    assert paid_rows == {1: list(range(8)), 2: list(range(8)), 3: list(range(8)), 7: [4, 5]}
    assert np.flatnonzero(level[:128] == 7).tolist() == [4, 5]
    assert np.all(level[128:256] == 7) and np.all(level[256:] == 0)
    assert np.array_equal(read_words[level == 7], words[level == 7])
    for lev in layout:
        keep = level == lev
        if keep.any():
            assert np.array_equal(read_words[keep], base.residual_words(words[keep], widths[lev][keep])[0])
    fixed = sum(plan.fixed(layout[0], len(words)))
    assert paid == fixed + 4 * base.LINE
    record = dict(
        append_sealed_rows=[128, 256, 384],
        stream_prefix_preserved=True,
        exact_full_reconstructions=3,
        raw_pages=plan.raw_pages.tolist(),
        unpadded_input_bytes_per_seal=base.PAGE * base.KEY_BYTES,
        directory_bytes=len(cache.metadata),
        stream_bytes=len(cache.stream),
        literal_rows_touched_by_each_128_byte_refinement=paid_rows,
        requested_row=5,
        additionally_exact_completed_row=4,
        physical_selected_bytes=paid,
        paid_refinements=4 * base.LINE,
        sources={
            "boundary": base.sha(Path(__file__)),
            "signed_codec": base.sha(Path("replay_signed_prefix.py")),
            "plan": base.sha(Path(base.__file__)),
        },
    )
    text = json.dumps(record, indent=2) + "\n"
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()

