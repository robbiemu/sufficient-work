#!/usr/bin/env python3
"""Independent cap and address reconstruction for the two native bucket endpoints."""
import base64
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np

capture, evidence = map(Path, sys.argv[1:3])
spec = importlib.util.spec_from_file_location("wire_under_review", evidence / "replay.py")
wire = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wire)
from kv_cert_intervals import norm_bounds, scores
from replay_signed_prefix import SignedCache, SignedPlan
from replay_split_prefix import exact_widths
from replay_index import stop_one

GRID = np.exp2(-np.arange(161) / 4)
assert np.array_equal(GRID, wire.GRID)
RECORD = struct.Struct("<64s16ehH28x")
PAGE = 128
LEAF = 16
ROW = 256
LINE = 128
WIDTH = 128
KLATTICE = -23
QLATTICE = -18
SIGNED = (0, 1, 2, 3, 7)
IDS = ("model", "workload", "nominal", "layer", "group", "position")


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def decoded(words):
    return (words.astype("<u4") << 16).view("<f4").astype("f8")


def lattice(array, exponent):
    expanded = np.ldexp(array, -exponent)
    assert np.all(np.abs(expanded) < 2**52)
    integers = expanded.astype("i8")
    assert np.array_equal(integers, expanded)
    return integers


def completed_marks(pool, identity):
    seed_source = json.dumps([*identity, 0], separators=(",", ":")).encode()
    selector = struct.unpack("<4I", hashlib.sha256(seed_source).digest()[:16])
    seed = np.random.SeedSequence([0x4B3307, *selector]).generate_state(4)
    secret = seed.astype("<u4").tobytes()
    marks = np.zeros(pool)
    draw_count = 0

    def uniform(first, count, purpose):
        nonlocal draw_count
        draw_count += 1
        address = struct.pack("<QQB", first, count, purpose)
        bits = int.from_bytes(hashlib.blake2b(address, key=secret, digest_size=8).digest(), "little")
        return (2 * (bits // 4096) + 1) / (2**53)

    def visit(first, count, clock):
        if count == 1:
            marks[first] = -math.expm1(-clock)
        else:
            width = count // 2
            side = uniform(first, count, 1)
            additional = -math.log1p(-uniform(first, count, 2)) / width
            visit(first, width, clock + (additional if side >= .5 else 0.))
            visit(first + width, width, clock + (additional if side < .5 else 0.))

    start = 0
    sizes = [1 << bit for bit in range(pool.bit_length() - 1, -1, -1) if pool & (1 << bit)]
    for count in sizes:
        visit(start, count, -math.log1p(-uniform(start, count, 0)) / count)
        start += count
    assert draw_count == 2 * pool - len(sizes)
    return marks, len(sizes)


def exact_partition(block):
    wide = block.astype(object)
    delta = wide - wide[0]
    first = int((delta**2).sum(1).argmax())
    delta = wide - wide[first]
    second = int((delta**2).sum(1).argmax())
    projection = wide @ (wide[second] - wide[first])
    return [sorted(sorted(range(LEAF), key=projection.__getitem__)[start:start + 8])
            for start in (0, 8)]


def check_record(data, offset, keys, member_rows):
    payload = RECORD.unpack_from(data, offset)
    nibble_bytes, radii, exponent, membership = payload[0], payload[1:17], payload[17], payload[18]
    codes = [nyb if nyb < 8 else nyb - 16 for byte in nibble_bytes for nyb in (byte & 15, byte >> 4)]
    assert all(-7 <= code <= 7 for code in codes)
    if member_rows is None:
        assert membership == 0
    else:
        assert [j for j in range(LEAF) if membership & (1 << j)] == member_rows

    mean = np.ldexp(keys.sum(0).astype("f8"), KLATTICE) / len(keys)
    peak = float(np.abs(mean).max())
    assert exponent == (math.frexp(peak / 7)[1] if peak else 0)
    assert np.array_equal(codes, np.rint(np.ldexp(mean, -exponent)))
    center = lattice(np.ldexp(np.asarray(codes, dtype="f8"), exponent), KLATTICE)
    radius = np.asarray(radii, dtype="f8")
    assert np.all(np.isfinite(radius)) and np.all(radius >= 0)
    radius_num = lattice(radius, KLATTICE)
    squared = ((keys - center).reshape(len(keys), 16, 8).astype(object)**2).sum(2).max(0)
    radius_num = radius_num.astype(object)
    assert np.all(radius_num**2 >= squared)
    lower = np.nextafter(radius.astype("f2"), np.float16(0.)).astype("f8")
    lower_num = lattice(lower, KLATTICE).astype(object)
    return int(np.count_nonzero(lower_num**2 >= squared))


def check_complete_wire(writer, keys):
    before_next_half = 0
    memberships = np.empty((len(keys) // LEAF, 2, 8), dtype="i8")
    for p, page in enumerate(keys.reshape(-1, PAGE, WIDTH)):
        before_next_half += check_record(writer.pages, p * LINE, page, None)
    for i, block in enumerate(keys.reshape(-1, LEAF, WIDTH)):
        memberships[i] = exact_partition(block)
        for part, member_rows in enumerate(memberships[i].tolist()):
            before_next_half += check_record(writer.buckets, (2*i + part) * LINE, block[member_rows], member_rows)
    return memberships, before_next_half


def scaled_le(num, cap):
    """Check num*2**(KLATTICE+QLATTICE)/sqrt(WIDTH) <= the exact binary64 cap."""
    cap_num, cap_den = float(cap).as_integer_ratio()
    num = int(num)
    if num <= 0 <= cap_num:
        return True
    if cap_num < 0 <= num:
        return False
    lhs = (num * cap_den)**2
    rhs = WIDTH * (cap_num << -(KLATTICE + QLATTICE))**2
    return lhs <= rhs if num > 0 else lhs >= rhs


def audit_pivot(coarse, fine, memberships, exact_lo, exact_hi, m):
    """A global sorted plan orders each parent ahead of its already clipped children."""
    starts = np.arange(len(memberships))[:, None, None] * LEAF
    ids = (memberships + starts).reshape(-1, 8)
    reveal = np.zeros(exact_lo.shape[1], dtype=bool)
    reveal[m:] = True
    lower = exact_lo[:, m:].max(1)
    headers = np.zeros(coarse.shape[1], dtype=bool)
    winners = []
    for head, (pcap, bcap) in enumerate(zip(coarse, fine)):
        ordered = sorted([(-float(cap), 0, i) for i, cap in enumerate(pcap)] +
                         [(-float(cap), 1, i) for i, cap in enumerate(bcap)])
        for negcap, kind, i in ordered:
            if -negcap < lower[head]:
                break
            if kind == 0:
                headers[i] = True
            else:
                assert headers[i // 16]
                reveal[ids[i]] = True
                lower = np.maximum(lower, exact_lo[:, ids[i]].max(1))
        possible = np.flatnonzero(reveal & (exact_hi[head] >= lower[head]))
        assert len(possible) == 1
        winners.append(int(possible[0]))
    return reveal[:m], headers.repeat(PAGE // LEAF), winners


def audit_flat_samples(coarse, fine, memberships, marks, shift_lower, levels, roots):
    """Reconstruct from attained levels by monotonicity, without a priority queue."""
    h, m = len(levels), len(marks)
    terminal = GRID[levels, None]
    page_w = np.exp(np.minimum(0., coarse - shift_lower[:, None]))
    bucket_w = np.exp(np.minimum(0., fine - shift_lower[:, None]))
    by_row = np.empty((h, m), dtype="f8")
    ids = (memberships + np.arange(len(memberships))[:, None, None]*LEAF).reshape(-1, 8)
    by_row[:, ids] = bucket_w[:, :, None]

    # The full-address clock's minimum at a chronological node equals its minimum leaf mark.
    states = 2*(m // PAGE) - roots
    arrived = np.ones(m // PAGE, dtype=bool)
    tests = 0
    margin = math.inf
    for size in (128, 64, 32, 16, 8, 4, 2, 1):
        minimum = marks.reshape(-1, size).min(1)
        tests += int(arrived.sum())
        maximum = (page_w.repeat(PAGE // size, axis=1) if size >= LEAF else
                   by_row.reshape(h, -1, size).max(2))
        cutoff = maximum / minimum
        margin = min(margin, float(np.min(np.abs(np.log(cutoff) - np.log(terminal)))))
        eligible = arrived & np.any(cutoff >= terminal, axis=0)
        if size == LEAF:
            fine_arrived = eligible.copy()
            tests += int(fine_arrived.sum())
            clipped = bucket_w.reshape(h, -1, 2).max(2) / minimum
            margin = min(margin, float(np.min(np.abs(np.log(clipped) - np.log(terminal)))))
            eligible &= np.any(clipped >= terminal, axis=0)
        if size > 1:
            states += 2 * int(eligible.sum())
            arrived = eligible.repeat(2)
    proposal = np.any(by_row / marks >= terminal, axis=0)
    assert np.array_equal(eligible, proposal)
    return proposal, fine_arrived, states, tests, margin


def band_charge(mask, metadata):
    """Build one set of unique physical line addresses per codec section."""
    directory = set()
    revealed = set()
    per_page = struct.unpack_from(f"<{len(mask)//PAGE + 1}Q", metadata, 16)
    for row in np.flatnonzero(mask):
        p, within = divmod(int(row), PAGE)
        directory.update((0, (16 + 8*p) // LINE, (24 + 8*p) // LINE))
        start, size = divmod(per_page[p], 65536)
        assert start % LINE == 0
        if size == 65535:
            base = start + within * ROW
            revealed.update(range(base // LINE, (base + ROW) // LINE))
        else:
            addr = start // LINE
            revealed.update(range(addr, addr + size))
            band = start + size * LINE
            for width in (16, 16, 16, 64):
                first = band + within * width
                revealed.update(range(first // LINE, (first + width - 1) // LINE + 1))
                band += PAGE * width
            assert band == per_page[p+1] >> 16
    return LINE * (len(revealed) + len(directory))


def from_mask(text, m):
    data = base64.b64decode(text, validate=True)
    assert len(data) * 8 == m
    return np.unpackbits(np.frombuffer(data, dtype="u1"), bitorder="little").astype(bool)


def check_scratch(arm, m, tail):
    h, n = 4, m + tail
    visited = arm["bucket_lines"] // 2
    hits = arm["exact_sample_rows"]
    expected = {
        "key_score_and_mask_arrays_B": 3*h*n*8 + n,
        "sample_arrays_B": 8*m + 8*h*m + 2*h*m + h*m + tail*WIDTH*8 + h*tail*8 + h*WIDTH*8,
        "retained_hit_value_payload_B": hits * WIDTH * 8,
        "cap_and_members_payload_B": 2*h*(m // PAGE)*8 + visited * (h*2*8 + 4),
        "clock_payload_B": 24 * arm["work"]["clock_states"],
        "frontier_payload_B": 64 * arm["work"]["peak_frontier_entries"],
    }
    assert expected == arm["work"]["scratch"]
    assert 2*sum(expected.values()) == arm["work"]["scratch_round_trip_model_B"]


receipt = json.loads((evidence / "receipt.json").read_bytes())
source = Path("artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz")
assert digest(source.read_bytes()) == receipt["native_tape_sha256"]
with gzip.open(source) as handle:
    row_sources = {row["offset"]: row for row in json.load(handle)["rows"]}
with np.load(capture, allow_pickle=False) as archive:
    pos = archive["query_positions"]
    keys = archive["k"][:,0].copy()
    values = archive["v"][:,0].copy()
    queries = archive["q"][[0,-1],:4].copy()
lkeys = lattice(decoded(keys), KLATTICE)
lqueries = lattice(decoded(queries), QLATTICE)

# Publish sequentially and extract the exact wire produced by the frozen implementation.
writer = wire.Writer()
cursor = 0
for stage in receipt["writer"]:
    m = stage["pool"]
    offset = stage["offset"]
    advanced = m - cursor
    assert (pos[offset] + 1 - 64) // PAGE == m // PAGE
    assert offset == 0 or (pos[offset-1] + 1 - 64) // PAGE == m // PAGE - 1
    assert stage["new_rows"] == advanced
    assert stage["index_writes_B"] == 17*advanced
    assert stage["index_resident_B"] == 17*m
    assert stage["common_norm_write_B"] == advanced
    for field in ("direct_key_writes_B", "standalone_extra_key_input_B", "standalone_extra_value_input_B"):
        assert stage[field] == ROW*advanced
    assert stage["direct_key_resident_B"] == ROW*m
    writer.advance(keys, values, m)
    assert digest(writer.pages) == stage["region_stream_sha256"]
    assert digest(writer.buckets) == stage["bucket_stream_sha256"]
    assert len(writer.pages) + len(writer.buckets) == 17*m
    cursor = m

memberships, wide_radii = check_complete_wire(writer, lkeys[:cursor])
print(f"Verified {len(writer.pages)//LINE + len(writer.buckets)//LINE} records and {16*(len(writer.pages)//LINE + len(writer.buckets)//LINE)} radii in the BF16 lattice. Nonminimal enclosure endpoints {wide_radii}.", flush=True)

for qidx, row in enumerate(receipt["queries"]):
    offset, m, tail = row["offset"], row["pool"], row["tail"]
    source_row = row_sources[offset]
    n = m + tail
    q, k, v = decoded(queries[qidx]), decoded(keys[:n]), decoded(values[:n])
    qint = lqueries[qidx]
    assert 128*int(np.abs(qint).max())*int(np.abs(lkeys[:n]).max()) < 2**63
    exact_num = qint @ lkeys[:n].T
    nominal = np.ldexp(exact_num.astype("f8"), KLATTICE + QLATTICE) / math.sqrt(WIDTH)
    exact_lo, exact_hi = scores(q, k)
    winners = exact_num.argmax(1)
    assert np.array_equal(nominal.argmax(1), winners)
    scale = nominal.max(1)
    shift_lower = exact_lo[np.arange(len(q)), winners]
    weights = np.exp(nominal - scale[:, None])
    marks, roots = completed_marks(m, tuple(source_row[f] for f in IDS))
    assert digest(marks.astype("<f8").tobytes()) == source_row["replicas"][0]["shared_mark_sha256"]
    v_sq = np.einsum("ij,ij->i", v, v)
    vmax = float(norm_bounds(v[:m])[1].max())
    dense_stops = [stop_one(weights[h], v, v_sq, m, marks, vmax)["entry"] for h in range(len(q))]
    dense_stops = np.asarray(dense_stops)
    levels = dense_stops
    first = np.searchsorted(-GRID, -(weights[:, :m]/marks), side="left")
    first = np.where(first <= levels[:, None], first, len(GRID)).astype("<u2")
    heavy = weights[:, :m] >= GRID[levels, None]
    union = np.any(first < len(GRID), axis=0)
    expected = {"first_entry_sha256":digest(first.tobytes()), "heavy_sha256":digest(heavy.tobytes()),
                "union_sha256":digest(union.tobytes())}
    assert expected == row["signed_selective"]["transcript"]

    examined = memberships[:m // LEAF]
    ids = (examined + np.arange(len(examined))[:, None, None]*LEAF).reshape(-1,8)
    blocks = np.frombuffer(writer.buckets, dtype=wire.RECORD, count=len(ids))
    seal_rows = np.frombuffer(writer.pages, dtype=wire.RECORD, count=m // PAGE)
    nq = norm_bounds(q.reshape(-1, 16, 8))[1]
    wire_buckets = wire.cap_scores(q, nq, blocks)
    wire_seals = wire.cap_scores(q, nq, seal_rows)
    exact_page_num = exact_num[:, :m].reshape(len(q), -1, PAGE).max(2)
    exact_fine_num = exact_num[:, ids].max(2)
    assert all(scaled_le(x, y) for x,y in zip(exact_page_num.flat, wire_seals.flat))
    assert all(scaled_le(x, y) for x,y in zip(exact_fine_num.flat, wire_buckets.flat))
    live_seals = exact_hi[:, :m].reshape(len(q), -1, PAGE).max(2)
    live_buckets = exact_hi[:, ids].max(2)
    assert all(scaled_le(x, y) for x,y in zip(exact_page_num.flat, live_seals.flat))
    assert all(scaled_le(x, y) for x,y in zip(exact_fine_num.flat, live_buckets.flat))

    plan = SignedPlan.encode(keys[:m])
    exponents = ((keys[:m] >> 7) & 255).astype("u1")
    cache = SignedCache.encode(keys[:m], exact_widths(exponents, SIGNED, "row"), plan, SIGNED, "row")
    paid_signed = row["signed_selective"]
    directory = LINE*math.ceil((16 + 8*(m // PAGE + 1))/LINE)
    fixed = directory + int(np.where(plan.raw_pages, PAGE*ROW, plan.bytes_by_page).sum()) + tail*ROW
    assert fixed == paid_signed["fixed_K_B"] and directory == paid_signed["directory_B"]
    assert paid_signed["total_K_B"] == fixed + LINE*sum(paid_signed["line_counts_by_next_stage"].values())
    assert len(cache.stream) + directory + tail*ROW == paid_signed["full_K_B"]
    print(offset, "full adaptive exact stops", levels.tolist(), "samples", int(union.sum()),
          "signed fixed", fixed, "signed total", paid_signed["total_K_B"], flush=True)

    for mode, arm in row["arms"].items():
        coarse, fine = (live_seals, live_buckets) if mode == "live_bounds_grant" else (wire_seals, wire_buckets)
        fine = np.minimum(fine, coarse.repeat(PAGE // 8, axis=1))
        if mode == "pivot_grant":
            pivot = np.zeros(m, dtype=bool)
            pivot_lines = np.zeros(m // LEAF, dtype=bool)
            pivot_winners = winners.tolist()
        else:
            pivot, pivot_lines, pivot_winners = audit_pivot(coarse, fine, examined, exact_lo, exact_hi, m)
        proposed, sample_lines, states, tests, rounded_margin = audit_flat_samples(
            coarse, fine, examined, marks, shift_lower, levels, roots)
        assert arm["funded_pivot_rows"] == int(pivot.sum())
        assert arm["funded_pivot_winners"] == pivot_winners
        assert pivot_winners == winners.tolist()
        assert arm["pivot_bucket_lines"] == 2*int(pivot_lines.sum())
        assert arm["distinct_sample_proposals"] == int(proposed.sum())
        assert arm["exact_sample_rows"] == int(union.sum())
        assert arm["region_lines"] == m//PAGE
        assert arm["bucket_lines"] == 2*int((pivot_lines|sample_lines).sum())
        assert arm["work"]["clock_states"] == states == arm["work"]["address_uniform_draws"]
        assert arm["work"]["cap_queue_tests"] == tests
        assert arm["level_head_checks"] == int((levels+1).sum())
        assert arm["stops"] == levels.tolist() and arm["transcript"] == expected
        assert np.all(proposed[union])
        bought = from_mask(arm["key_address_mask"], m)
        assert np.array_equal(bought, proposed | pivot)
        assert bought.sum() == arm["raw_pool_rows_purchased"]
        headers = (m//PAGE + 2*int((pivot_lines|sample_lines).sum())) * LINE
        tail_B, raw_B = tail*ROW, int(bought.sum())*ROW
        assert arm["index_B"] == headers
        assert arm["common_tail_K_B"] == tail_B
        assert arm["raw_pool_read_B"] == raw_B
        assert arm["tie_rows_reread"] == arm["raw_tie_reread_B"] == 0
        bill = headers + tail_B + raw_B
        assert bill == arm["raw_query_K_B"]
        assert arm["margin_to_signed_reader_B"] == paid_signed["total_K_B"] - bill
        assert arm["common_sample_plus_tail_V_B"] == (int(union.sum())+tail)*ROW
        assert arm["common_value_norm_read_B"] == LINE
        signed = headers + tail_B + band_charge(bought, cache.metadata)
        assert signed == arm["signed_random_query_ledger_K_B"]
        mass = weights[:, :m][:, ~bought].sum(1)/weights.sum(1)
        assert np.allclose(mass, arm["unopened_ordinary_mass_fraction"], atol=0., rtol=1e-12)
        check_scratch(arm, m, tail)
        strict = (paid_signed["total_K_B"] - 1 - headers - tail_B)//ROW
        print(offset, mode, "pivot rows", int(pivot.sum()), "proposals", int(proposed.sum()),
              "pool key union", int(bought.sum()), "header bytes", headers, "raw total", bill,
              "signed random", signed, "strict max rows", strict,
              "max unopened ordinary mass", float(mass.max()), "smallest proposal log gap", rounded_margin,
              "states", states, "tests", tests, flush=True)

# This one fixture marks the representability boundary for an unrestricted BF16 claim.
zeros = np.zeros((1,PAGE,WIDTH), dtype="f8")
zeros[0, ::2, 0], zeros[0, 1::2, 0] = 65536., -65536.
try:
    with np.errstate(over="ignore"):
        wire.record(zeros, 0)
except AssertionError:
    print("One legal BF16 seal with alternating +-65536 in one coordinate has a nonrepresentable half radius.", flush=True)
else:
    raise AssertionError("Expected the half-radius format’s range boundary")

