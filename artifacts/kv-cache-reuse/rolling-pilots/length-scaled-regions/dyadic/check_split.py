"""Synthetic address/threshold audit and one authenticated native repetition."""

import argparse
from hashlib import file_digest, sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys
from types import ModuleType

import numpy as np

import split_control as sc


def words(floats):
    return (np.asarray(floats, dtype="<f4").view("<u4") >> 16).astype("<u2")


def scalar_reference(q, native, tau, marks, retained):
    d = q @ native.T / np.sqrt(sc.D)
    w = np.exp(d)
    hit = (w >= tau[:, None] * marks) & ~retained
    heavy = (w >= tau[:, None]) & ~retained
    return hit, heavy


def line_reference(q, native, tau, marks, retained):
    """Build address expectations independently from exact-real BF16 ordinals."""
    m, d = native.shape
    cuts_by_depth = {2: ([], []), 3: ([], []), 4: ([], [])}
    finite = np.arange(0x0080, 0xff80, dtype="<u2")
    finite ^= np.where(finite < 0x8000, np.uint16(0xffff), np.uint16(0x8000))
    alphabet = (finite.astype("<u4") << 16).view("<f4").astype(float)
    rank_starts, rank_ends = [], []
    page_start = 0
    for start in range(0, m, sc.PAGE):
        part = native[start:start + sc.PAGE]
        low, high = part.min(0), part.max(0)
        for depth, (lower, upper) in cuts_by_depth.items():
            bins = 1 << depth
            mix = np.arange(bins + 1)[:, None] / bins
            cut = low * (1. - mix) + high * mix
            code = (part[:, None] >= cut[1:-1]).sum(1)
            ell = np.where(code == 0, low, np.nextafter(cut[code, np.arange(d)], -np.inf))
            hi = np.where(code == bins - 1, high, np.nextafter(cut[code + 1, np.arange(d)], np.inf))
            lower.append(ell)
            upper.append(hi)
            if depth == 3:
                ranks = np.searchsorted(alphabet, hi, side="right") - np.searchsorted(alphabet, ell)
                bits = np.array([int(number - 1).bit_length() for number in ranks.ravel()]).reshape(ranks.shape)
                sizes = (bits.sum(1) + 7) // 8
                starts = page_start + np.r_[0, np.cumsum(sizes)]
                rank_starts.extend(starts[:-1])
                rank_ends.extend(starts[1:])
                page_start = sc._align(int(starts[-1]))

    possible = ~retained
    stages = []
    for lower, upper in cuts_by_depth.values():
        lo, hi = np.vstack(lower), np.vstack(upper)
        cap = (np.maximum(q, 0.) @ hi.T + np.minimum(q, 0.) @ lo.T) / np.sqrt(sc.D)
        cut = tau[:, None] * marks
        assert np.min(abs(np.exp(cap) / cut - 1.)) > 1.e-8
        possible = possible & (np.exp(cap) >= cut).any(axis=0)
        stages.append(possible)
    exact = stages[2] | retained
    rank_lines = {line for i in np.flatnonzero(exact)
                  if rank_starts[i] < rank_ends[i]
                  for line in range(rank_starts[i] // sc.LINE, sc._align(int(rank_ends[i])) // sc.LINE)}
    return exact, {
        "third_B": np.unique(np.flatnonzero(stages[0] | retained) // sc.BAND),
        "fine_B": np.unique(np.flatnonzero(stages[1]) // sc.BAND),
        "checkpoint_directory_B": np.unique(np.flatnonzero(exact) // 512),
        "rank_B": np.array(sorted(rank_lines)),
    }


def synthetic(repo):
    names = ("paid", "screen", "replay", "kv_cert_intervals")
    previous = {name: sys.modules.get(name) for name in names}
    sentinels = {name: ModuleType(name) for name in names}
    sys.modules.update(sentinels)
    previous_path = sys.path[:]
    try:
        frozen, _, iv = sc._archive(repo)
        assert sys.path == previous_path
        assert Path.cwd().resolve() == repo
        assert all(sys.modules[name] is value for name, value in sentinels.items())
        assert frozen is not sentinels["paid"]
    finally:
        for name, value in previous.items():
            if value is None:
                del sys.modules[name]
            else:
                sys.modules[name] = value

    rng = np.random.default_rng(6202)
    m, n = 6 * sc.PAGE, 6 * sc.PAGE + 3
    key_words = words(rng.normal(0., 0.65, size=(n, sc.D)))
    q = frozen.prior.decode(words(rng.normal(0., 0.7, size=(sc.HEADS, sc.D))))
    key_words[0] = key_words[m:] = 0
    key_words[63] = words(q[0] * 4.)
    # A sealed row outweighs the row-zero/exact suffix origin by much more than one.
    retained = np.zeros(m, dtype=bool)
    retained[[0, 2, 520]] = True
    marks = rng.uniform(0.01, 0.99, size=m)
    marks[63] = .9
    tau = np.array([4.5, 4.25, 6., 8.])
    reached = [head * np.array([4., 2., 1.]) for head in tau]
    native = frozen.prior.decode(key_words[:m])
    expected_hits, expected_heavy = scalar_reference(q, native, tau, marks, retained)
    assert expected_hits[0, 63] and tau[0] * marks[63] > 1.
    known_values = np.r_[np.flatnonzero(retained | expected_hits.any(0)), np.arange(m, n)]
    exact_ref, lines_ref = line_reference(q, native, tau, marks, retained)
    options = dict(retained_ids=(2, 520, m), retained_id_bytes=sc.LINE,
                   publication_pools=(512, 640), cold_visible=515,
                   expected_hits=expected_hits, expected_heavy=expected_heavy,
                   reached_tau=reached, repo=repo)
    result = sc.matched_split(q, key_words, m, marks, [0] * sc.HEADS, tau, **options)
    np.testing.assert_array_equal(result.exact_rows, exact_ref)
    np.testing.assert_array_equal(result.value_rows, known_values)
    for stream, expected in lines_ref.items():
        np.testing.assert_array_equal(result.lines[stream], expected)
    by_level = [scalar_reference(q, native, x, marks, retained) for x in np.asarray(reached).T]
    for expected, actual in zip(zip(*by_level), (result.first_entry, result.first_heavy_entry)):
        expected = np.stack(expected)
        np.testing.assert_array_equal(actual, np.where(expected.any(0), expected.argmax(0), len(expected)))
    assert result.ledger["V_B"] == len(known_values) * sc.ROW
    assert result.ledger["sparse"]["third_stage_rows"] > result.ledger["sparse"]["fourth_stage_rows"]
    assert result.ledger["sparse"]["fourth_stage_rows"] > result.ledger["sparse"]["proposal_rows"]
    assert 512 <= known_values.max() and 1 in result.lines["checkpoint_directory_B"]
    pub = result.ledger["publication"]
    assert [p["directory_old_read_B"] for p in pub] == [0, 128, 256]
    assert [p["directory_write_B"] for p in pub] == [256, 256, 256]
    assert result.ledger["append"]["subsequent_raw_K_append_B"] == (n - 515) * sc.ROW

    completed = sc.matched_split(q, key_words, m, marks, [0] * sc.HEADS, tau, fallback=True, **options)
    assert completed.exact_rows.sum() == m
    np.testing.assert_array_equal(completed.value_rows, np.arange(n))
    assert completed.ledger["fallback"]["incremental_K_B"] > 0
    assert completed.ledger["fallback"]["incremental_V_B"] > 0
    assert completed.ledger["fallback"]["K_B"] == completed.ledger["K_B"]
    np.testing.assert_array_equal(completed.lines["fine_B"], result.lines["fine_B"])

    # Exact threshold ties, a zero mark lower endpoint, and no sealed pages.
    zero = np.zeros((sc.HEADS, sc.D))
    kzero = np.zeros((129, sc.D), dtype="<u2")
    u = np.tile([.125, .25, .5, 1.], 32)
    closed = np.array([2., 4., 8., 16.])
    tie = ((closed[:, None] * u) <= 1.0)
    tie[:, 0] = False
    got = sc.matched_split(zero, kzero, 128, u, [0] * sc.HEADS, closed, expected_hits=tie, repo=repo)
    assert not np.any(got.heavy)
    empty = sc.matched_split(zero, kzero[:1], 0, [], [0] * sc.HEADS, closed, repo=repo)
    assert empty.ledger["K_B"] == empty.ledger["V_B"] == sc.ROW
    assert empty.ledger["norm_B"] == 0
    low = u.copy()
    low[7] = 0.
    result_low = sc.matched_split(zero, kzero, 128, u, [0] * sc.HEADS, np.ones(sc.HEADS),
                                  mark_lows=low, repo=repo)
    assert np.all(result_low.hits[:, 1:])
    try:
        sc.matched_split(zero, kzero, 128, u, [0] * sc.HEADS, closed,
                         threshold_lows=np.nextafter(closed, 0.),
                         threshold_highs=np.nextafter(closed, np.inf), repo=repo)
    except sc.AmbiguousEvents:
        pass
    else:
        raise AssertionError("uncertain event did not stop the comparison")

    assert np.all(np.isfinite(iv._inverse_sqrt_bounds(sc.D)))
    return dict(synthetic="passed", rows=n, prices=result.ledger["sparse"]["K_terms"],
                first_entry_sha256=result.ledger["first_entry_sha256"],
                fallback=completed.ledger["fallback"], publication=pub)


def native_archive(repo, archive, saved=None, write=None):
    """Repeat archived original-grid split at the single permitted offset."""
    offset = 127
    frozen, producer, iv = sc._archive(repo)
    with archive.open("rb") as f:
        digest = file_digest(f, "sha256").hexdigest()
    assert digest == frozen.prior.TEST_SHA, digest
    receipt_path = repo / sc.PILOTS / "split-prefix/actual_22.json"
    archived = next(row for row in json.loads(receipt_path.read_bytes()) if row["offset"] == offset)
    source_path = repo / sc.PILOTS / "native-discovery-follow-up/aggregate/receipts/matched-seals.json"
    case = next(case for case in json.loads(source_path.read_bytes())["cases"] if case["nominal"] == 65536)
    original = next(row for row in case["rows"] if row["offset"] == offset)
    m, n = original["pool"], original["visible"]
    with np.load(archive, allow_pickle=False) as z:
        assert int(z["query_positions"][offset]) + 1 == n
        q = frozen.prior.decode(z["q"][offset, :sc.HEADS])
        keys = z["k"][:n, 0].copy()

    seed = frozen.old.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n - 1), 0)
    tape = (np.load(saved, allow_pickle=False) if saved is not None else
            frozen.old.ref.ClockForest(frozen.old.ref.dyadic_roots(m), seed).complete(m))
    assert tape.shape == (m,) and tape.dtype == np.dtype("<f8")
    assert sc._hash(tape) == original["shared_mark_sha256"]
    if write is not None:
        np.save(write, tape, allow_pickle=False)
    expected_publication = [row for row in case["publication"] if row["offset"] <= offset]
    writer, publication = sc._writer(frozen, producer, keys, m, [row["pool"] for row in expected_publication])
    for actual, expected in zip(publication, expected_publication, strict=True):
        old_pub = expected["layouts"]["split"]
        for field in ("data_write_B", "directory_old_read_B", "directory_write_B", "fused_K_write_B", "resident_K_B"):
            assert actual[field] == old_pub[field], (actual, expected, field)
        for field in ("common_norm_write_B", "unfused_input_K_reread_B"):
            assert actual[field] == expected[field], (actual, expected, field)

    reader = frozen.SplitReader(writer, q)
    live = frozen.SplitKeys(reader, keys[m:].copy())
    nominal_shift, pivot_floor, winners = live.pivot()
    assert winners == archived["funded_pivot_winners"]
    assert reader.pivot_bytes == archived["pivot_bytes"]
    levels = np.array(archived["stops"])
    terminal = frozen.old.GRID[levels]

    def original_may_hit(upper, rows):
        weights = frozen.wire.upper_weights(upper, pivot_floor)
        return np.any(iv.up(weights / tape[rows]) >= terminal[:, None], axis=0)

    wanted = np.ones(m, dtype=bool)
    _, _, proposals = sc._sample_refinements(reader, wanted, original_may_hit)
    live.fetch(np.flatnonzero(proposals))
    reveal = live.paid[:m]
    np.testing.assert_array_equal(np.asarray([live.loaded[i] for i in np.flatnonzero(reveal)]), keys[:m][reveal])
    lines = sc._reader_lines(reader, n, 0)
    terms = sc._price(lines)
    assert all(terms[field] == count for field, count in original["split"]["terms"].items())
    assert sum(terms.values()) == original["split"]["query_K_B"] == archived["paid_K_B"]
    for receipt_name, stream in (
        ("third_line_ids_sha256", "third_B"), ("fine_line_ids_sha256", "fine_B"),
        ("checkpoint_line_ids_sha256", "checkpoint_directory_B"), ("rank_line_ids_sha256", "rank_B"),
    ):
        assert sc._hash(lines[stream]) == archived[receipt_name]
    assert sc._hash(np.packbits(reveal, bitorder="little")) == archived["rank_row_mask_sha256"]

    # Current comparator uses exact BF16 dots. The archived fractions use the
    # specified quarter-octave thresholds and shared clock tape. Verify the old
    # first-entry, heavy, sample-union, and V receipts independently of lines.
    dots = sc._dots(iv, q, keys)
    exact_origin = dots.max(axis=1)
    np.testing.assert_array_equal(exact_origin, dots[np.arange(sc.HEADS), winners])
    dense = q @ frozen.prior.decode(keys).T / np.sqrt(sc.D)
    np.testing.assert_array_equal(dense.max(1), nominal_shift)
    weights = iv.exp_bounds(*sc._shifted_logits(iv, dots[:, :m], exact_origin))
    marked_lo, marked_hi = np.maximum(0., iv.down(tape)), np.minimum(1., iv.up(tape))
    sentinel = frozen.old.END
    first = np.full((sc.HEADS, m), sentinel, dtype="<u2")
    heavy = np.zeros((sc.HEADS, m), dtype=bool)
    for h, stop in enumerate(levels):
        for j in range(stop + 1):
            tau = frozen.old.GRID[j]
            low, high = iv.down(tau), iv.up(tau)
            yes = weights[0][h] >= iv.up(high * marked_hi)
            maybe = weights[1][h] >= iv.down(low * marked_lo)
            np.testing.assert_array_equal(yes, maybe)
            first[h, yes & (first[h] == sentinel)] = j
        heavy[h] = weights[0][h] >= high
        np.testing.assert_array_equal(heavy[h], weights[1][h] >= low)
    transcript = frozen.prior.transcript(first, heavy)
    assert transcript == archived["transcript"] == original["transcript"]
    union = (first < sentinel).any(0)
    assert np.all(~union | proposals)
    assert (int(union.sum()) + n - m) * sc.ROW == original["common"]["V_B"]
    return dict(offset=offset, archive_sha256=digest, original_split_K_B=sum(terms.values()),
                original_split_V_B=original["common"]["V_B"], terms=terms, transcript=transcript,
                line_ids_sha256={name: sc._hash(addresses) for name, addresses in lines.items()},
                original_split_rank_rows=int(reveal.sum()), publication=publication)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="authenticated SmolLM3 PG-19 64K layer-17 NPZ")
    parser.add_argument("--tape", type=Path, help="frozen Mac tape, checked against archived SHA-256")
    parser.add_argument("--save-tape", type=Path, help="write validated tape for a second platform")
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    args = parser.parse_args()
    repo = args.repo.resolve()
    if args.archive is not None:
        result = native_archive(repo, args.archive, args.tape, args.save_tape)
    else:
        result = synthetic(repo)
    print(json.dumps(result, indent=2, sort_keys=True))
