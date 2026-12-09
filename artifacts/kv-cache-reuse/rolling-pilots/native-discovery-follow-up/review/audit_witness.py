"""Independent checks of the transmitted witnesses and native paid reader."""
import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import inspect
from itertools import combinations
import json
from math import comb, isqrt
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def frames_codes():
    gaps = list(range(8))
    for base in (1 << j for j in range(3, 17)):
        gaps.extend(range(base, 2 * base, base // 4))
    assert len(gaps) == 64 and len(set(gaps)) == 64
    ranks = {}
    for indices in combinations(range(16), 3):
        rank = sum(comb(i, k) for k, i in enumerate(indices, 1))
        ranks[rank] = tuple(indices)
    assert sorted(ranks) == list(range(560))
    return gaps, ranks


def check_word(t, w, outward, gaps, ranks):
    actual = tuple(sorted(sorted(range(16), key=lambda i: (-outward[i], i))[:3]))
    ids = ranks[int(w) & 1023]
    assert ids == actual
    assert t == max(outward)
    remaining = max(x for i, x in enumerate(outward) if i not in ids)
    decrement = gaps[int(w) >> 10]
    assert decrement == max(g for g in gaps if g <= t - remaining)
    caps = [t if i in ids else t - decrement for i in range(16)]
    assert all(c >= x for c, x in zip(caps, outward, strict=True))
    return ids, caps


def ceil_norm_units(vector, denominator):
    square = sum(int(x) ** 2 for x in vector)
    n = isqrt(square) // denominator
    return n + (square > (n * denominator) ** 2)


def ceil_div(n, d):
    return -((-n) // d)


def lattice(words, shift):
    bits = words.astype(np.uint32) << 16
    value = bits.view(np.float32).astype(np.float64)
    scaled = np.ldexp(value, shift)
    fixed = scaled.astype(np.int64)
    assert np.array_equal(fixed, scaled)
    return fixed


def native_words(hull, raw, archive, phases, gaps, ranks):
    names = tuple(k for k in hull.ph.CAL if k.startswith("ruler-"))
    books = hull.learn(raw, phases, names)
    with np.load(archive, allow_pickle=False) as source:
        k = source["k"][:, 0]
        starts = [0, 256 * 117, 256 * 252]
        sample = np.concatenate([k[i:i+256] for i in starts])
    records, rows, _ = hull.make_records(sample, 256, books, True)
    key = lattice(sample, hull.ph.K_SHIFT).reshape(-1, 256, 128)
    denominator = 1 << (hull.ph.K_SHIFT + hull.BASIS_SHIFT - hull.STAT_SHIFT)
    step = 1 << (hull.STAT_SHIFT - hull.SUPPORT_SHIFT)
    block_words = 0
    pairs_with_distinct_sets = 0
    grid_ties = 0
    examples = []
    for jj, (bank, coarse, fine) in enumerate(zip(books, records, rows, strict=True)):
        book = np.frombuffer(bank, dtype=hull.POLY, count=1)[0]
        region = np.frombuffer(coarse, dtype=hull.REGION)
        written = np.frombuffer(fine, dtype=hull.SUPPORT)
        center = np.ldexp(region["center"].astype(float), hull.ph.K_SHIFT)
        ci = center.astype(np.int64)
        assert np.array_equal(ci, center)
        delta = (key - ci[:, None]).reshape(-1, 128)
        for head in range(4):
            a = book["a"][head].astype(np.int64)
            matrix = book["M"][head].astype(np.int64)
            peak = int(np.abs(delta).max())
            assert peak * int(np.abs(matrix).sum(axis=0).max()) < 2**63
            assert peak * int(np.abs(a).sum()) < 2**63
            projections = delta @ a
            residuals = delta @ matrix
            radii = [ceil_norm_units(v, denominator) for v in residuals]
            witness_ids = {}
            for j, slope in enumerate((1, 4)):
                endpoints = [
                    ceil_div(ceil_div(int(pr), denominator) + slope * r, step)
                    for pr, r in zip(projections, radii, strict=True)
                ]
                for block, rec in enumerate(written):
                    values = endpoints[16*block:16*block+16]
                    t = int(rec["t"][head, j])
                    w = int(rec["w"][head, j])
                    ids, caps = check_word(t, w, values, gaps, ranks)
                    grid_ties += sum(values.count(values[i]) > 1 for i in ids)
                    if j == 0:
                        witness_ids[block] = ids
                    elif witness_ids[block] != ids:
                        pairs_with_distinct_sets += 1
                        if not examples:
                            examples.append(dict(position=phases[jj], head=head,
                                block_first_original_ID=starts[block//16]+16*(block%16),
                                literal_local_IDs_slope1=witness_ids[block],
                                literal_local_IDs_slope4=ids, slope4_endpoint=t,
                                slope4_gap=gaps[w >> 10], slope4_caps=caps))
                    block_words += 1
    assert pairs_with_distinct_sets and grid_ties
    return dict(native_regions=starts, banks=len(books), independently_rebuilt_block_words=block_words,
                native_row_endpoint_checks=16*block_words,
                block_head_bank_pairs_different_witnesses=pairs_with_distinct_sets,
                top3_members_tied_at_their_outward_support=grid_ties, example=examples[0])


def wire_edges(witness, gaps, ranks):
    rng = np.random.default_rng(12184965)
    x = rng.integers(-16000, 41000, (4096, 16), dtype=np.int64)
    x[:200] %= 9
    x[:20] = 0
    x[20] = [50, 50, 50, 51, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7]
    for step in (1, 2, 16):
        t, w = witness.pack(x.copy(), step)
        for i, row in enumerate(x):
            v = [-((-int(k)) // step) for k in row]
            check_word(int(t[i]), int(w[i]), v, gaps, ranks)
    # An earlier ID can win a tie created by outward rounding. Above step 1
    # the row identity follows the integer wire supports.
    return dict(deterministic_checked_words=3*len(x), all_subset_ranks=len(ranks))


def books_and_rows(h):
    book = np.zeros((), dtype=h.POLY)
    book["a"][:, 0] = 4096
    book["M"] = np.broadcast_to(np.eye(128, dtype=np.int16)*1024, (4, 128, 128))
    words = np.zeros((129,128), dtype="<u2")
    words[[7, 31, 94, 128], 0] = 0x4000
    v = np.full_like(words, 0x3f80)
    q = np.zeros((4, 128), dtype=np.float64)
    q[:, 0] = 1.
    fine = h.ph.Records(np.eye(128, dtype=np.int64)*512, np.full(128, 2, dtype=int))
    return book.tobytes(), fine, words, v, q


def nonzero_tie(h):
    book, fine, k, v, q = books_and_rows(h)
    cache = h.Writer([book]*2, fine)
    cache.write(k, 128, v)
    reader = h.Reader(cache, q, 0, "conditional", {})
    keys = h.walker.KeyReads(q, k, 128, 129)
    winner, *_ = h.canonical_pivot(h.walker.pivot, h.p.ref.dyadic_roots(128), reader, keys)
    assert winner == [7]*4
    assert {7, 31, 94, 128}.issubset(keys.dots)
    return dict(maximizing_original_IDs=[7, 31, 94, 128], canonical=winner,
                bought_all_ties=True, fine_rows=4*len(reader.fine_lines))


def guarded_phases(h, phase_mod, panel, witness_path, repo, cfg):
    body = phase_mod.phase_reader_source(panel, (witness_path / "witness_hull.py").read_bytes())
    ph = panel.edited_load(witness_path / "witness_hull.py", "guarded_native_phase_reader", body)
    ph.configure(repo, cfg)
    phases = tuple(range(65088, 65471, 48)) + (65471,)
    book, fine, k, v, q = books_and_rows(ph)
    cache = ph.Writer([book]*9, fine, phases)
    cache.write(k, 128, v)
    originals = cache.books, cache.records, cache.refinement
    routing = []

    class OnlyPaid:
        def __init__(self, data, chosen):
            self.data, self.chosen, self.touched = data, chosen, []

        def __len__(self):
            return len(self.data)

        def __getitem__(self, key):
            slot = key[-1] if isinstance(key, tuple) else key
            assert slot == self.chosen, (self.chosen, key)
            self.touched.append(slot)
            return self.data[key]

    for off in (-3, 0, 23, 24, 25, 48, 72, 96, 144, 168, 192, 208, 216, 359, 360, 383, 955):
        p = 65088+off
        chosen = min(range(9), key=lambda j: (abs(phases[j]-p), phases[j]))
        guards = [OnlyPaid(o, chosen) for o in originals]
        cache.books, cache.records, cache.refinement = guards
        own = ph.Reader(cache, q, p, "conditional", {})
        own.get((0, 1))
        assert own.phase == chosen and own.phase_position == phases[chosen]
        assert all(o.touched and set(o.touched) == {chosen} for o in guards)
        assert own.ledger()["directory"] == 128 and own.ledger()["coarse_bank"] == len(book)
        routing.append([off, chosen])
    assert len(cache.header) == 128
    fixed = ph.PHASE_HEADER.size
    assert fixed + 8*len(phases) == 118
    return dict(directory_B=len(cache.header), fixed_B=fixed, populated_B=fixed+8*len(phases),
                arithmetic_tie_offset24_to_slot0=routing[3] == [24, 0],
                checked_all_unselected_bank_reads_raise=True, tested_offset_and_slot=routing,
                validation_compares_writer_phase_mirror="phases==writer.phases" in body)


def trace_development(h, replay, repo, raw, cfg, out):
    h.configure(repo, cfg)
    captures = []
    init = h.Reader.__init__
    row_fine = h.Reader.row_fine
    read = h.walker.KeyReads.read
    validate = h.walker.validate
    four_rows = h.ph.Reader.four_rows
    frombuffer = np.frombuffer
    expecting_line = [None]

    def cache_created(self, *args):
        init(self, *args)
        base = frombuffer(self.writer.fine.codes, dtype="u1", count=1).__array_interface__["data"][0]
        captures.append(dict(reader=self, start={}, release={}, members={}, actual_lines=set(), base=base))

    def check_four(self, index):
        assert expecting_line[0] is None
        expecting_line[0] = self.records.codes.start // 128 + index
        try:
            return four_rows(self, index)
        finally:
            assert expecting_line[0] is None

    def observe_buffer(buffer, *args, **kwargs):
        array = frombuffer(buffer, *args, **kwargs)
        if expecting_line[0] is not None:
            assert isinstance(buffer, memoryview)
            byte_offset = array.__array_interface__["data"][0] - captures[-1]["base"]
            assert byte_offset == expecting_line[0] * 128 and array.nbytes == buffer.nbytes == 128
            assert expecting_line[0] not in captures[-1]["actual_lines"]
            captures[-1]["actual_lines"].add(expecting_line[0])
            expecting_line[0] = None
        return array

    def eligible(self, i):
        caller = inspect.currentframe().f_back
        if caller.f_code.co_name == "serve":
            captures[-1]["start"][int(i)] = int(caller.f_locals["j"])
        return row_fine(self, i)

    def released(self, ids):
        caller = inspect.currentframe().f_back
        if caller.f_code.co_name == "serve":
            j = int(caller.f_locals["j"])
            for i in ids:
                assert i not in captures[-1]["release"]
                captures[-1]["release"][int(i)] = j
        return read(self, ids)

    def observed(result, working, *args):
        for head, j, rows, heavy in working[1]:
            for row in rows:
                captures[-1]["members"].setdefault(int(row), (int(j), int(head)))
        return validate(result, working, *args)

    with patch.object(h.Reader, "__init__", cache_created), patch.object(h.Reader, "row_fine", eligible), \
            patch.object(h.walker.KeyReads, "read", released), patch.object(h.walker, "validate", observed), \
            patch.object(h.ph.Reader, "four_rows", check_four), patch.object(np, "frombuffer", observe_buffer):
        receipt = replay.run(repo, raw, cfg, out, [65536], "all")
    answer = []
    for c, r in zip(captures, receipt["cases"][0]["rows"], strict=True):
        start, release, members, reader = (c[x] for x in ("start", "release", "members", "reader"))
        assert all(start[i] <= j for i, j in release.items())
        delayed = [i for i, j in release.items() if start[i] < j]
        finally_sampled = [i for i in delayed if i in members]
        example = min(finally_sampled, key=lambda i: (-release[i]+start[i], i))
        page_lines = {32*page+idx for page, obj in reader.pages.items() for idx in obj.open_code_lines}
        assert page_lines == set(reader.fine_lines) == {i//4 for i in reader.probed_rows} == c["actual_lines"]
        assert 4*len(page_lines) == r["native_rows_with_fine_codes"]
        assert len(page_lines)*128 == r["ledger"]["fine_codes"]
        # Explicitly open reference 16-row blocks after the paid run, comparing
        # every local cap returned on sixteen actually requested fine lines.
        picked = sorted(page_lines)[::max(1,len(page_lines)//16)][:16]
        for line in picked:
            pg = reader.pages[line//32]
            full = pg.block((line%32)//4)[0]
            assert np.array_equal(full[:,4*(line%4):4*(line%4)+4], reader.fine_lines[line])
        answer.append(dict(offset=r["offset"], native_unique_fine_lines=len(page_lines),
            charged_fine_B=r["ledger"]["fine_codes"], checked_fine_vs_16row_lines=len(picked),
            distinct_sampling_singletons_entering_witness_test=len(start),
            exact_releases_delayed_to_a_later_grid_level=len(delayed),
            delayed_releases_eventually_sampled=len(finally_sampled),
            example=dict(row=example, fine_level=start[example], exact_release_level=release[example],
                         first_sampled_level=members[example][0], head=members[example][1])))
    return answer


def main():
    p = argparse.ArgumentParser()
    for key in ("repo","raw","cfg","later","witness","phase","cohort","out"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    assert __debug__ and np.__version__ == "2.5.5"
    sys.path.insert(0, str(args.witness))
    import witness_hull as h
    import witness_support as witness
    replay = load("native_witness_replay", args.witness/"replay.py")
    phase = load("phase_prototype", args.phase/"replay.py")
    panel = load("packed_panel", args.cohort/"replay.py")
    h.configure(args.repo, args.cfg)
    gaps, ranks = frames_codes()
    assert gaps == witness.GAPS.tolist()
    answer = dict(
        source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        wire=wire_edges(witness, gaps, ranks),
        native_publication=native_words(h, args.raw, args.later,
            tuple(range(65088,65471,48))+(65471,), gaps, ranks),
        nonzero_tied_argmax=nonzero_tie(h),
        guarded_phase_banks=guarded_phases(h, phase, panel, args.witness, args.repo, args.cfg),
        real_chronological_requeue=trace_development(h, replay, args.repo, args.raw, args.cfg,
            args.out.with_suffix(".traced.json")))
    args.out.write_text(json.dumps(answer, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
