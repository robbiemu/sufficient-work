"""Address-level cadence sensitivity for the frozen 3-bit row screen."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

import row_reader as row3
from kv_cert_intervals import _score_enclosure
from replay_split_prefix import directory_bytes

wire = row3.wire
ref = row3.ref
prior = row3.prior
D, PAGE, LINE, ROW = row3.D, row3.PAGE, row3.LINE, row3.ROW
GRID, END = wire.GRID, wire.END
STAGES = (0, 1, 2, 3, 7)


def matrix_box(q, low, high, max_abs):
    qp, qn = np.maximum(q, 0.), np.minimum(q, 0.)
    q_abs = np.max(np.abs(q), axis=1)
    lo = qp @ low.T + qn @ high.T
    hi = qp @ high.T + qn @ low.T
    return _score_enclosure(lo, q_abs, max_abs, D)[0], _score_enclosure(hi, q_abs, max_abs, D)[1]


def matrix_dot(q, x, max_abs):
    raw = q @ x.T
    lo, hi = _score_enclosure(raw, np.max(np.abs(q), axis=1), max_abs, D)
    return raw / math.sqrt(D), lo, hi


def row_atlas(keys, max_m):
    los, his = [], []
    for begin in range(0, max_m, PAGE):
        payload = row3.encode(keys[begin:begin+PAGE])
        lo, hi, _ = row3.boxes(payload[:row3.HEADER_B], payload[row3.HEADER_B:])
        los.append(lo)
        his.append(hi)
    return endpoints(np.vstack(los), np.vstack(his))


def endpoints(lo, hi):
    max_abs = np.maximum(np.abs(lo).max(1), np.abs(hi).max(1))
    return lo, hi, max_abs


def signed_atlas(words):
    exponent = ((words >> 7) & 255).astype(np.uint8)
    widths = prior.exact_widths(exponent, STAGES, "row")
    atlas = {}
    for stage in STAGES[:-1]:
        mask = ((1 << widths[stage]) - 1).astype(np.uint16)
        prefix = words & ~mask
        a, b = prior.decode(prefix), prior.decode(prefix | mask)
        atlas[stage] = endpoints(np.minimum(a,b), np.maximum(a,b))
    return atlas


def stopping(dense, marks, values, vals2, m, vmax):
    exact_w = np.exp(dense - dense.max(1, keepdims=True))
    first = np.searchsorted(-GRID, -exact_w[:, :m] / marks, side="left")
    tail_w = exact_w[:, m:]
    tail = values[m:]
    tick = list(zip(tail_w.sum(1), tail_w @ tail, tail_w @ vals2[m:]))
    levels = np.full(len(dense), END)
    for head in range(len(dense)):
        anchor = None
        for j, tau in enumerate(GRID):
            hit = np.flatnonzero(first[head] <= j)
            w = exact_w[head, hit]
            heavy = w >= tau
            prev = np.column_stack((first[head, hit], marks[hit]))
            ok, _, anchor = wire.stat_test(j, tick[head], GRID, vmax, ~heavy, heavy, w,
                                           values[hit], vals2[hit], anchor, prev)
            if ok:
                levels[head] = j
                break
    return levels, first, exact_w


def assert_paid_pivot_bounds(lo, hi, dlo, dhi, opens):
    m = len(opens)
    kth_lo = dlo.max(1)
    # Every exact winner for the conservative lower score is returned and
    # every unrevealed upper is below that lower score.
    assert np.all(hi[:, ~opens] < kth_lo[:,None])
    assert np.array_equal(np.concatenate((dlo[:,:m][:,opens], dlo[:,m:]),axis=1).max(1), kth_lo)
    assert np.array_equal(np.concatenate((dhi[:,:m][:,opens], dhi[:,m:]),axis=1).max(1), dhi.max(1))
    return kth_lo, dhi.max(1)


def price_row(q, atlas, dlo, dhi, marks, final, tail):
    m = len(marks)
    lower, high = matrix_box(q, *(x[:m] for x in atlas))
    assert np.all(lower <= dlo[:, :m]) and np.all(high >= dhi[:, :m])
    pivot_mask = (high >= dlo.max(1, keepdims=True)).any(0)
    plo, _ = assert_paid_pivot_bounds(lower, high, dlo, dhi, pivot_mask)
    prob = wire.upper_weights(high, plo)
    if np.any(final == END):
        sample_mask = np.ones(m, dtype=bool)
    else:
        sample_mask = (prior.up(prob / marks) >= GRID[final,None]).any(0)
    union = pivot_mask | sample_mask
    # Pay no rereads here only if globally no head's exact top intervals overlap.
    assert np.all((dhi >= dlo.max(1, keepdims=True)).sum(1) == 1)
    price = m * row3.SEAL_B // PAGE + (int(union.sum()) + tail) * ROW
    return price, int(pivot_mask.sum()), int(sample_mask.sum()), union


def signed_prices(q, atlas, dlo, dhi, dense, marks, stages, raw_pages, fixed):
    m = len(marks)
    raw = np.repeat(raw_pages, PAGE)
    clo = dlo.max(1)
    lo = np.full((len(q), m), -np.inf)
    hi = np.full((len(q), m), np.inf)
    pivot_level = np.where(raw, 7, 0)
    caps = {}
    for s, level in zip(STAGES, STAGES[1:]):
        l, h = matrix_box(q, *(x[:m] for x in atlas[s]))
        lo = np.maximum(lo, l)
        hi = np.minimum(hi, h)
        assert np.all(lo <= dlo[:, :m]) and np.all(hi >= dhi[:, :m])
        caps[s] = (lo, hi)
        need = (pivot_level == s) & (hi >= clo[:,None]).any(0)
        pivot_level[need] = level
    exact = pivot_level == 7
    closed = pivot_level < 7
    for s in STAGES[:-1]:
        assert np.all(caps[s][1][:, closed & (pivot_level == s)] < clo[:,None])
    cp_lo = np.concatenate((dlo[:,:m][:,exact], dlo[:,m:]),axis=1).max(1)
    cp_hi = np.concatenate((dhi[:,:m][:,exact], dhi[:,m:]),axis=1).max(1)
    cp_nom = np.concatenate((dense[:,:m][:,exact], dense[:,m:]),axis=1).max(1)
    assert np.array_equal(cp_lo, clo) and np.array_equal(cp_hi, dhi.max(1))
    assert np.array_equal(cp_nom, dense.max(1))
    if np.any(stages == END):
        n_packed = int((~raw_pages).sum())
        return fixed + n_packed * PAGE*D*7//8, None, None, None
    cur = pivot_level.copy()
    entries = np.full((len(q), m), END, dtype=np.uint16)
    heavy = np.zeros((len(q), m), dtype=bool)
    for s, lev in zip(STAGES, STAGES[1:]):
        active = np.flatnonzero(cur == s)
        ll, hh = (c[:,active] for c in caps[s])
        wl, wh = prior.exp_bounds(prior.down(ll-cp_hi[:,None]), prior.up(hh-cp_lo[:,None]))
        wh = np.minimum(1., wh)
        poss = np.searchsorted(-GRID, -prior.up(wh / marks[active]), side="left")
        first = np.minimum(poss, END-1)
        viable = poss <= stages[:,None]
        ambig = viable & (wl < prior.up(GRID[first] * marks[active]))
        heavy_possible = wh >= GRID[stages,None]
        need = (ambig | heavy_possible).any(0)
        entries[:,active[~need]] = np.where(viable[:,~need],poss[:,~need], END)
        cur[active[need]] = lev
    active = np.flatnonzero(cur == 7)
    weight = np.exp(dense[:,active]-cp_nom[:,None])
    poss = np.searchsorted(-GRID, -weight / marks[active], side="left")
    entries[:,active] = np.where(poss <= stages[:,None], poss, END)
    heavy[:,active] = (weight >= GRID[stages,None])
    mask_counts = lambda state: {str(lev): int(((state>=lev) & ~raw).reshape(-1, 8 if lev<7 else 2).any(1).sum())
                                 for lev in STAGES[1:]}
    counts = mask_counts(cur)
    bought = fixed + LINE * sum(counts.values())
    pivot_bill = fixed + LINE * sum(mask_counts(pivot_level).values())
    return bought, pivot_bill, counts, prior.transcript(entries, heavy)


def variants(capture):
    assert prior.digest(capture) == prior.TEST_SHA
    with np.load(capture, allow_pickle=False) as z:
        positions = z["query_positions"].copy()
        queries = prior.decode(z["q"][:, :4])
        keys = z["k"][:,0].copy()
        values = prior.decode(z["v"][:,0].copy())
    assert len(positions) == 384 and np.all(np.diff(positions) == 1)
    nominal = positions + 1
    pools = ((nominal-64)//PAGE)*PAGE
    stages = np.unique(pools)
    assert len(stages) == 4
    last = int(pools[-1])
    atlas = row_atlas(keys, last)
    signed = signed_atlas(keys[:last])
    sign_plan = prior.SignedPlan.encode(keys[:last])
    vmaxs = prior.norm_bounds(values)[1]
    dense_keys = prior.decode(keys)
    dense_abs = np.abs(dense_keys).max(1)
    vals2 = np.einsum("ij,ij->i",values,values)
    return positions, queries, keys, values, pools, atlas, signed, sign_plan, vmaxs, dense_keys, dense_abs, vals2


def main(capture, baseline, requested, output):
    data = variants(capture)
    positions,q,keys,values,pools,atlas,signed,plan,vmaxs,k,k_abs,vals2 = data
    source = json.loads((row3.PACKET / "receipt.json").read_bytes())
    anchored = {r["offset"]: r for r in json.loads(baseline.read_bytes())["results"]}
    source_rows = prior.read_json_gz(Path(
        "artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz"))["rows"]
    first = source_rows[0]
    names = ("model", "workload", "nominal", "layer", "group")
    ident = tuple(first[name] for name in names)
    pinned = {r["offset"]: r for r in source["queries"]}
    for ox in requested:
        n,m = int(positions[ox])+1, int(pools[ox])
        marks = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for((*ident,n-1), 0)).complete(m)
        dense, dlo, dhi = matrix_dot(q[ox], k[:n], k_abs[:n])
        levels, entries, w = stopping(dense, marks, values[:n], vals2[:n], m, float(vmaxs[:m].max()))
        paid, pivot_rows, proposed, union = price_row(q[ox], atlas, dlo, dhi, marks, levels, n-m)
        matched = prior.transcript(np.where(entries<=levels[:,None],entries,END),
                            w[:,:m]>=GRID[np.minimum(levels,END-1),None])
        page_n = m//PAGE
        raw_pages = plan.raw_pages[:page_n]
        fixed = (directory_bytes(m,"signed") + int(raw_pages.sum())*PAGE*ROW +
                 int(plan.bytes_by_page[:page_n][~raw_pages].sum()) + (n-m)*ROW)
        signed_bytes, signed_pivot, lines, hashes = signed_prices(
            q[ox], signed, dlo, dhi, dense, marks, levels, raw_pages, fixed)
        fallback = bool(np.any(levels == END))
        if not fallback:
            assert hashes == matched
        row_hash = prior.sha(np.packbits(union, bitorder="little").tobytes())
        mark_hash = prior.sha(marks.astype("<f8").tobytes())
        if ox in anchored:
            a = anchored[ox]
            assert (paid, pivot_rows, proposed, row_hash, mark_hash, matched, levels.tolist()) == (
                a["paid_raw_K_B"],a["paid_pivot_witness_rows"],a["fixed_stop_pivot_grant_rows"],
                a["raw_row_address_mask_sha256"], a["shared_mark_sha256"],a["first_entry_heavy_union"],a["stops"])
            s = pinned[ox]["signed_selective"]
            assert (signed_bytes,signed_pivot,lines) == (
                s["total_K_B"],s["after_pivot_B"],s["line_counts_by_next_stage"])
        result = dict(offset=ox,pool=m,tail=n-m,fallback=fallback,stop=levels.tolist(),
                      raw_query_B=paid,signed_query_B=signed_bytes,difference_B=signed_bytes-paid,
                      pivot_rows=pivot_rows,sample_proposals=proposed,line_counts=lines,
                      comparison_endpoint_checked=ox in anchored,raw_mask_sha256=row_hash,
                      mark_sha256=mark_hash,transcript=matched)
        print(ox, paid, signed_bytes, signed_bytes-paid, flush=True)
        with output.open("a") as handle:
            handle.write(json.dumps(result,sort_keys=True)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("capture", type=Path)
    p.add_argument("baseline", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--boundaries-only", action="store_true")
    args = p.parse_args()
    assert not args.output.exists()
    front = [0, 383, 126, 127, 254, 255, 382]
    requested = front if args.boundaries_only else front + [j for j in range(384) if j not in front]
    main(args.capture, args.baseline, requested, args.output)

