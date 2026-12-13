"""Matched-grid 2+1+1 BF16 backing-line comparison for shared marks."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from operator import index
from pathlib import Path
import builtins
import os
import sys

import numpy as np


D, HEADS, PAGE, LINE, ROW, BAND = 128, 4, 128, 128, 256, 8
CACHE = Path("artifacts/kv-cache-reuse")
PILOTS = CACHE / "rolling-pilots"
BASE_PAGE = 2 * ROW + PAGE * (2 * D // 8)
PLANE_ROW = D // 8
THREAD_VARS = ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
               "MKL_NUM_THREADS", "BLIS_NUM_THREADS")


@dataclass(frozen=True)
class SplitMatch:
    ledger: dict
    hits: np.ndarray
    heavy: np.ndarray
    exact_rows: np.ndarray
    value_rows: np.ndarray
    lines: dict
    first_entry: np.ndarray | None
    first_heavy_entry: np.ndarray | None


class AmbiguousEvents(ArithmeticError):
    """A comparison interval overlaps the requested replay threshold."""


@lru_cache
def _archive(repo):
    """Load the frozen codec with its own imports and leave caller names intact."""
    locations = {
        Path("scripts"): (
            "kv_bf16_rank_suffix", "kv_cert_intervals", "kv_cert_reference", "kv_region_tree",
            "replay_kv_decoder_certificates", "replay_kv_decoder_headroom",
            "replay_kv_progressive_key_mass", "replay_kv_region_index",
        ),
        CACHE: ("lazy_transport", "live_clock"),
        CACHE / "rolling-generalization/index": ("replay_index",),
        PILOTS / "native-buckets": ("replay",),
        PILOTS / "projection": ("freeze_projection", "replay_projection"),
        PILOTS / "progressive-prefix": ("progressive_cadence", "progressive_rows", "row_reader", "transfer"),
        PILOTS / "split-prefix": ("paid", "screen"),
        Path("artifacts/kv-bridge"): ("replay_join", "replay_progressive_li", "replay_stop"),
        Path("artifacts/kv-key-discovery"): ("audit_paid_signed", "replay_signed_prefix", "replay_split_prefix"),
        Path("artifacts/kv-lazy-tree"): ("replay_leaf_width",),
        Path("artifacts/kv-summary-sprint"): ("replay_li_levels",),
    }
    sources = {name: repo / base / f"{name}.py"
               for base, names in locations.items() for name in names}
    private_prefix = "_split_control_" + sha256(os.fsencode(repo)).hexdigest()[:12]
    modules = {}

    def load(name):
        if name in modules:
            return modules[name]
        spec = spec_from_file_location(f"{private_prefix}.{name}", sources[name])
        if spec is None or spec.loader is None:
            raise ImportError(sources[name])
        mod = module_from_spec(spec)
        mod.__dict__["__builtins__"] = resolved_builtins
        sys.modules[spec.name] = modules[name] = mod
        spec.loader.exec_module(mod)
        return mod

    def archive_import(name, globals=None, locals=None, fromlist=(), level=0):
        if level == 0 and name in sources:
            return load(name)
        return builtins.__import__(name, globals, locals, fromlist, level)

    resolved_builtins = {**vars(builtins), "__import__": archive_import}
    previous_path = sys.path[:]
    previous_directory = Path.cwd()
    previous_env = {name: os.environ.get(name) for name in THREAD_VARS}
    try:
        # The archived replays resolve their own static data paths from cwd.
        os.chdir(repo)
        return load("paid"), load("row_reader"), load("kv_cert_intervals")
    except Exception:
        for module in modules.values():
            sys.modules.pop(module.__name__, None)
        raise
    finally:
        sys.path[:] = previous_path
        os.chdir(previous_directory)
        for name, value in previous_env.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value


def _align(b):
    return (b + LINE - 1) // LINE * LINE


def _hash(data):
    return sha256(data.tobytes()).hexdigest()


def _array_ids(ids):
    return np.asarray(sorted(ids), dtype="<u4")


def _lines_for_rows(rows):
    return np.unique(np.flatnonzero(rows) // BAND)


def _shifted_logits(iv, dots, origin):
    delta = np.ldexp((dots - origin[:, None]).astype(np.float64), -266)
    scale_lo, scale_hi = iv._inverse_sqrt_bounds(D)
    lower = iv.down(iv.down(delta) * np.where(delta < 0, scale_hi, scale_lo))
    upper = iv.up(iv.up(delta) * np.where(delta < 0, scale_lo, scale_hi))
    return np.where(delta == 0, 0., lower), np.where(delta == 0, 0., upper)


def _dots(iv, q, words):
    if len(words) == 0:
        return np.empty((HEADS, 0), dtype=object)
    decoded = (words.astype("<u4") << 16).view("<f4").astype(np.float64)
    # The same 2^-266 integer dots on the smaller common lattice, whenever
    # the largest possible intermediate is certified to fit a signed word.
    from support import lattice
    try:
        qi, qe = lattice(q)
        ki, ke = lattice(decoded)
    except (AssertionError, OverflowError):
        pass
    else:
        if qe + ke >= -266 and D * int(np.abs(qi).max()) * int(np.abs(ki).max()) < 2**63:
            return (qi @ ki.T).astype(object) << (qe + ke + 266)
    return np.concatenate([block for _, block in iv.iter_bf16_dots(q, decoded)], axis=1)


def _interval(nominal, lower, upper, shape, name, *, allow_zero_lower=False):
    nominal = np.asarray(nominal, dtype=np.float64)
    lo = nominal if lower is None else np.asarray(lower, dtype=np.float64)
    hi = nominal if upper is None else np.asarray(upper, dtype=np.float64)
    if (nominal.shape != shape or lo.shape != shape or hi.shape != shape
            or not np.all((0. < nominal) & (0. <= lo if allow_zero_lower else 0. < lo)
                          & (lo <= nominal) & (nominal <= hi) & np.isfinite(hi))):
        raise ValueError(f"{name} requires positive, finite, ordered endpoints with shape {shape}")
    return lo, hi


def _cut(iv, tau, marks, direction):
    if marks is None:
        return tau[:, None]
    with np.errstate(under="ignore", over="ignore"):
        product = tau[:, None] * marks[None, :]
        # Multiplication by one is exact, including the heavy-row boundary.
        return np.where((tau[:, None] == 1.) | (marks[None, :] == 1.), product,
                        np.maximum(0., direction(product)))


def _decision(iv, lower_w, upper_w, exact_zero, tau, marks, ids):
    mark_lo, mark_hi = (None, None) if marks is None else marks
    cut_lo = _cut(iv, tau[0], mark_lo, iv.down)
    cut_hi = _cut(iv, tau[1], mark_hi, iv.up)
    yes, maybe = lower_w >= cut_hi, upper_w >= cut_lo
    if marks is not None:
        # Exact shifted zero has weight one. Resolve dyadic product ties
        # from the supplied endpoints even when enclosing multiplication widens them.
        for h, i in zip(*np.nonzero(exact_zero & (yes != maybe))):
            yes[h, i] = Fraction(float(tau[1][h])) * Fraction(float(mark_hi[i])) <= 1
            maybe[h, i] = Fraction(float(tau[0][h])) * Fraction(float(mark_lo[i])) <= 1
    if np.any(yes != maybe):
        head, row = np.argwhere(yes != maybe)[0]
        event = "heavy" if marks is None else "hit"
        raise AmbiguousEvents(f"ambiguous {event}, head {head}, row {ids[row]}")
    return yes


def _events(iv, dots, origins, tau, marks, ids):
    weights = iv.exp_bounds(*_shifted_logits(iv, dots, origins))
    exact_zero = dots == origins[:, None]
    hits = _decision(iv, *weights, exact_zero, tau, marks, ids)
    heavy = _decision(iv, *weights, exact_zero, tau, None, ids)
    assert np.all(~heavy | hits)
    return hits, heavy


def _sample_refinements(reader, wanted, may_hit):
    """Acquire a plane line only if a surviving row asks for that depth."""
    rows = np.arange(reader.writer.pool)
    third_rows = wanted & may_hit(reader.upper, rows)
    fourth_rows = np.zeros_like(wanted)

    for line in _lines_for_rows(third_rows):
        start = int(line) * BAND
        reader.depth_bound(start, 3)
        rows = np.arange(start, start + BAND)
        fourth_rows[rows] = third_rows[rows] & may_hit(reader.third_upper[line], rows)

    proposals = np.zeros_like(wanted)
    for line in _lines_for_rows(fourth_rows):
        start = int(line) * BAND
        reader.depth_bound(start, 4)
        rows = np.arange(start, start + BAND)
        proposals[rows] = fourth_rows[rows] & may_hit(reader.fine_upper[line], rows)
    return third_rows, fourth_rows, proposals


class SplitState:
    """Optional carried publication on a single append-only native backing."""
    def __init__(self):
        self.writer = None
        self.phases = []
        self.source = None


def _writer(frozen, producer, keys, m, publication_pools, state=None):
    pools = tuple(index(x) for x in publication_pools)
    if m and (not pools or pools[-1] != m):
        pools += (m,)
    if (any(x <= 0 or x > m or x % PAGE for x in pools)
            or any(a >= b for a, b in zip(pools, pools[1:]))):
        raise ValueError("publication pools must be strictly increasing sealed prefixes")
    if state is None:
        state = SplitState()
    if state.writer is None:
        state.writer = frozen.SplitWriter(producer)
        state.source = keys
    else:
        assert np.shares_memory(keys, state.source)
        assert keys.ctypes.data == state.source.ctypes.data
    writer, phases = state.writer, state.phases
    assert tuple(row["pool"] for row in phases) == pools[:len(phases)]
    old_pool = writer.pool
    old_directory_B = (len(writer.offsets) * 8, len(writer.locators)) if phases else (0, 0)
    dummy_values = np.broadcast_to(np.uint16(0), keys.shape)
    for pool in pools[len(phases):]:
        data = writer.advance(keys, dummy_values, pool)
        # Values do not enter this codec. The separate common norm write is
        # priced by the published seal cadence, including the initial seal.
        new_directory_B = (len(writer.offsets) * 8, len(writer.locators))
        page_write, checkpoint_write = (
            _align(new) - old // LINE * LINE
            for old, new in zip(old_directory_B, new_directory_B)
        )
        data_B = data["new_data_without_directories_B"]
        phases.append(dict(
            pool=pool,
            new_rows=pool - old_pool,
            data_write_B=data_B,
            directory_write_B=page_write + checkpoint_write,
            page_directory_write_B=page_write,
            checkpoint_directory_write_B=checkpoint_write,
            directory_old_read_B=LINE * sum(old % LINE != 0 for old in old_directory_B),
            fused_K_write_B=data_B + page_write + checkpoint_write,
            resident_K_B=data["index_and_backing_B"],
            unfused_input_K_reread_B=(pool - old_pool) * ROW,
            common_norm_write_B=LINE,
        ))
        old_pool, old_directory_B = pool, new_directory_B
    return writer, phases.copy()


def _reader_lines(reader, n, retained_id_bytes):
    writer, m = reader.writer, reader.writer.pool
    return dict(
        base_B=np.arange(len(writer.base) // LINE, dtype="<u4"),
        directory_B=np.arange(_align(len(reader.header_array)) // LINE if m else 0, dtype="<u4"),
        third_B=_array_ids(reader.third_lines),
        fine_B=_array_ids(reader.fine_upper),
        checkpoint_directory_B=_array_ids(reader.locator_lines),
        rank_B=_array_ids(reader.rank_lines),
        tail_B=np.arange(m * ROW // LINE, n * ROW // LINE, dtype="<u4"),
        retained_id_B=np.arange(retained_id_bytes // LINE, dtype="<u4"),
    )


def _price(lines):
    return {name: len(ids) * LINE for name, ids in lines.items()}


def _first_entries(iv, reached_tau, terminal, dots, origins, marks, ids, outward=False):
    sentinel = max(map(len, reached_tau))
    first_hit = np.full(dots.shape, sentinel, dtype="<u2")
    first_heavy = np.full_like(first_hit, sentinel)
    weights = iv.exp_bounds(*_shifted_logits(iv, dots, origins))
    exact_zero = dots == origins[:, None]
    for level in range(sentinel):
        current = np.array([head[min(level, len(head) - 1)] for head in reached_tau])
        # At a stopped head's final request, reuse its optional enclosure.
        stopped = np.array([level >= len(head) - 1 for head in reached_tau])
        cut = (np.where(stopped, terminal[0], iv.down(current) if outward else current),
               np.where(stopped, terminal[1], iv.up(current) if outward else current))
        hits = _decision(iv, *weights, exact_zero, cut, marks, ids)
        heavy = _decision(iv, *weights, exact_zero, cut, None, ids)
        first_hit[hits & (first_hit == sentinel)] = level
        first_heavy[heavy & (first_heavy == sentinel)] = level
    return first_hit, first_heavy


def matched_split(
    q, keys, m, marks, origins, terminal_tau, *, retained_ids=(), publication_pools=(),
    threshold_lows=None, threshold_highs=None, expected_hits=None, expected_heavy=None,
    mark_lows=None, mark_highs=None, retained_id_bytes=0, reached_tau=None,
    fallback=False, cold_visible=None, repo=None, outward_grid=False, state=None,
):
    """Replay the physical split on a fixed complete tape and reached grid.

    The terminal per-head thresholds give the line union for monotone reached
    thresholds. The default core is row zero and the exact suffix. Extra sealed
    retained IDs are bought through the same rank stream. Their optional
    external aligned ID-list read can be charged explicitly. Origins are exact
    integer dots from the maximum of the paid row-zero/suffix scores per head.

    The supplied binary64 marks and thresholds denote their stored values
    unless directed endpoints are supplied. Reached thresholds are optional
    per-head lists ending at terminal_tau. Earlier reached entries in those
    lists denote binary64 thresholds by default. With outward_grid=True bound
    earlier exact rational entries by the adjacent binary64 words as well.
    Hit and heavy masks omit the core.
    Give cold_visible to itemize the common raw K/V appends across publications.

    Returns a JSON-safe ledger plus exact sealed row, value row, and backing
    line addresses. Dense-key validation is a shadow performed after the
    sparse address decision. This routine prices a matched replay.
    """
    repo = Path.cwd().resolve() if repo is None else Path(repo).resolve()
    frozen, producer, iv = _archive(repo)
    q, keys, m = np.asarray(q, dtype=np.float64), np.asarray(keys), index(m)
    if q.shape != (HEADS, D) or not np.all(np.isfinite(q)):
        raise ValueError("queries require four finite decoded BF16 heads of width 128")
    if (keys.ndim != 2 or keys.shape[1] != D or keys.dtype.kind != "u"
            or keys.dtype.itemsize != 2 or not 0 <= m <= len(keys) or m % PAGE or not len(keys)):
        raise ValueError("keys require a nonempty BF16 word matrix and an aligned sealed prefix")
    if np.any((keys & 0x7f80) == 0x7f80):
        raise ValueError("keys must be finite BF16")
    iv._bf16_indices(q)
    n = len(keys)
    origins = np.asarray([index(x) for x in origins], dtype=object)
    if origins.shape != (HEADS,):
        raise ValueError("one exact integer origin is required per head")
    tau = _interval(terminal_tau, threshold_lows, threshold_highs, (HEADS,), "thresholds")
    mark_bounds = _interval(marks, mark_lows, mark_highs, (m,), "marks", allow_zero_lower=True)
    if np.any(mark_bounds[1] > 1.):
        raise ValueError("shared marks must be at most one")
    if reached_tau is not None:
        reached_tau = [np.asarray(head, dtype=float) for head in reached_tau]
        if (len(reached_tau) != HEADS or any(
                head.ndim != 1 or not len(head) or len(head) >= 65535
                or not np.all(np.isfinite(head)) or not np.all(head > 0)
                or not np.all(head[:-1] >= head[1:]) or head[-1] != terminal
                or (len(head) > 1 and head[-2] < last_upper)
                for head, terminal, last_upper in zip(reached_tau, terminal_tau, tau[1]))):
            raise ValueError("each head's reached thresholds must decrease to its terminal threshold")

    retained_ids = [index(i) for i in retained_ids]
    if any(i < 0 or i >= n for i in retained_ids):
        raise ValueError("retained IDs must be visible rows")
    retained = np.zeros(m, dtype=bool)
    retained[[i for i in retained_ids if i < m]] = True
    if m:
        retained[0] = True
    retained_id_bytes = index(retained_id_bytes)
    if retained_id_bytes < 0 or retained_id_bytes % LINE:
        raise ValueError("retained ID read must be a nonnegative aligned byte count")

    writer, phases = _writer(frozen, producer, keys, m, publication_pools, state)
    cold = phases[0]["pool"] if phases else 0
    append = dict(cold_sealed_rows=cold, additional_sealed_rows=m - cold,
                  raw_suffix_resident_K_B=(n - m) * ROW, raw_V_resident_B=n * ROW)
    if cold_visible is not None:
        cold_visible = index(cold_visible)
        if not cold <= cold_visible <= n:
            raise ValueError("initial visible length must cover the initial seal and precede this query")
        append.update(cold_visible=cold_visible, cold_raw_K_tail_write_B=(cold_visible - cold) * ROW,
                      cold_raw_V_write_B=cold_visible * ROW, subsequent_visible_rows=n - cold_visible,
                      subsequent_raw_K_append_B=(n - cold_visible) * ROW,
                      subsequent_raw_V_append_B=(n - cold_visible) * ROW)
    reader = frozen.SplitReader(writer, q)
    known_ids = np.flatnonzero(retained)
    known_words = reader.keys(known_ids)
    suffix = keys[m:].copy()
    origin_words = np.concatenate((known_words[:1], suffix)) if m else suffix
    if not np.array_equal(origins, _dots(iv, q, origin_words).max(axis=1)):
        raise ValueError("origins disagree with the reconstructed row-zero/suffix maxima")
    origin_lo = _shifted_logits(iv, origins[:, None], np.zeros(HEADS, dtype=object))[0][:, 0]
    cut_lo = _cut(iv, tau[0], mark_bounds[0], iv.down)

    def may_hit(logit_upper, rows):
        shifted = iv.up(logit_upper - origin_lo[:, None])
        weights_upper = iv._exp_one(shifted, upper=True)
        # A paid origin need not be a global maximum. Keep positive shifts.
        return np.any(weights_upper >= cut_lo[:, rows], axis=0)

    third_rows, fourth_rows, proposals = _sample_refinements(reader, ~retained, may_hit)
    proposed_ids = np.flatnonzero(proposals)
    sparse_words = reader.keys(proposed_ids)
    dots = _dots(iv, q, sparse_words)
    proposal_marks = tuple(x[proposed_ids] for x in mark_bounds)
    sparse_hits, sparse_heavy = _events(iv, dots, origins, tau, proposal_marks, proposed_ids)

    hits = np.zeros((HEADS, m), dtype=bool)
    heavy = np.zeros_like(hits)
    hits[:, proposed_ids], heavy[:, proposed_ids] = sparse_hits, sparse_heavy
    # The addressed path has completed. Rebuild all exact BF16 events separately.
    dense_dots = _dots(iv, q, keys[:m])
    complement = np.flatnonzero(~retained)
    shadow_marks = tuple(x[complement] for x in mark_bounds)
    shadow_hits, shadow_heavy = _events(
        iv, dense_dots[:, complement], origins, tau, shadow_marks, complement,
    )
    np.testing.assert_array_equal(hits[:, complement], shadow_hits)
    np.testing.assert_array_equal(heavy[:, complement], shadow_heavy)
    np.testing.assert_array_equal(keys[known_ids], known_words)
    np.testing.assert_array_equal(keys[proposed_ids], sparse_words)
    np.testing.assert_array_equal(dense_dots[:, proposed_ids], dots)
    for name, result, expected in (("hits", hits, expected_hits), ("heavy", heavy, expected_heavy)):
        if expected is not None:
            np.testing.assert_array_equal(result, expected, err_msg=f"candidate {name}")
    first_entry = first_heavy_entry = sentinel = None
    if reached_tau is not None:
        sentinel = max(map(len, reached_tau))
        first_entry = np.full(hits.shape, sentinel, dtype="<u2")
        first_heavy_entry = np.full_like(first_entry, sentinel)
        first_entry[:, proposed_ids], first_heavy_entry[:, proposed_ids] = _first_entries(
            iv, reached_tau, tau, dots, origins, proposal_marks, proposed_ids, outward_grid,
        )
        expected_first, expected_heavy_first = _first_entries(
            iv, reached_tau, tau, dense_dots[:, complement], origins, shadow_marks, complement, outward_grid,
        )
        np.testing.assert_array_equal(first_entry[:, complement], expected_first)
        np.testing.assert_array_equal(first_heavy_entry[:, complement], expected_heavy_first)
        np.testing.assert_array_equal(first_entry < sentinel, hits)
        np.testing.assert_array_equal(first_heavy_entry < sentinel, heavy)

    exact_rows = retained | proposals
    value_rows = _array_ids(np.r_[np.flatnonzero(retained | hits.any(0)), np.arange(m, n)])
    lines = _reader_lines(reader, n, retained_id_bytes)
    terms = _price(lines)
    k_B, v_B, norm_B = sum(terms.values()), len(value_rows) * ROW, LINE if m else 0
    full_terms = dict(terms, third_B=len(writer.plane3), rank_B=len(writer.rank),
                      checkpoint_directory_B=_align(len(writer.locators)))
    exact_k_B, exact_v_B = sum(full_terms.values()), n * ROW
    sparse = dict(
        K_B=k_B, V_B=v_B, K_terms=terms, joint_B=k_B + v_B,
        exact_sealed_rows=int(exact_rows.sum()), proposal_rows=len(proposed_ids),
        third_stage_rows=int(third_rows.sum()), fourth_stage_rows=int(fourth_rows.sum()),
        line_ids_sha256={name: _hash(ids) for name, ids in lines.items()},
        exact_sealed_mask_sha256=_hash(np.packbits(exact_rows, bitorder="little")),
        value_ids_sha256=_hash(value_rows),
    )
    if fallback:
        # Complete on the same 2+1+1 backing. Fourth-plane transfers are sunk.
        remaining = np.flatnonzero(~exact_rows)
        for start in range(0, len(remaining), 2048):
            piece = remaining[start:start + 2048]
            np.testing.assert_array_equal(reader.keys(piece), keys[piece])
        exact_rows = np.ones(m, dtype=bool)
        value_rows = np.arange(n, dtype="<u4")
        lines = _reader_lines(reader, n, retained_id_bytes)
        assert _price(lines) == full_terms
        k_B, v_B = exact_k_B, exact_v_B
    ledger = dict(
        K_B=k_B, V_B=v_B, K_terms=full_terms if fallback else terms,
        norm_B=norm_B, joint_B=k_B + v_B,
        pool=m, visible=n, suffix_rows=n - m, retained_sealed_rows=len(known_ids),
        terminal_tau=np.asarray(terminal_tau).tolist(),
        reached_requests=None if reached_tau is None else [len(head) for head in reached_tau],
        hits_by_head=hits.sum(axis=1).tolist(), heavy_by_head=heavy.sum(axis=1).tolist(),
        hit_mask_sha256=_hash(hits), heavy_mask_sha256=_hash(heavy),
        first_entry_sha256=None if first_entry is None else _hash(first_entry),
        first_heavy_entry_sha256=None if first_heavy_entry is None else _hash(first_heavy_entry),
        reached_entry_sentinel=sentinel, shadow_checked=True, sparse=sparse,
        fallback=dict(taken=bool(fallback), K_B=exact_k_B, V_B=exact_v_B,
                      K_terms=full_terms, joint_B=exact_k_B + exact_v_B,
                      line_ids_sha256={name: _hash(ids) for name, ids in lines.items()} if fallback else None, incremental_K_B=exact_k_B - sparse["K_B"],
                      incremental_V_B=exact_v_B - sparse["V_B"], norm_B=norm_B,
                      raw_dense_reference_K_B=n * ROW, raw_dense_reference_V_B=n * ROW),
        publication=phases, append=append,
    )
    return SplitMatch(ledger, hits, heavy, exact_rows, value_rows, lines, first_entry, first_heavy_entry)
