#!/usr/bin/env python3
"""Region-specific directional support LPs with an exact signed dyadic dual."""
import argparse
import json
import os
from pathlib import Path
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.environ["K_BOUND_EXACT"])
if scipy_path := os.environ.get("K_SCIPY_PATH"):
    sys.path.append(scipy_path)

from exact_slack import IDENTITY, prepared, prior, ref, wire
from check_exact import terminal_payment, coded_payment

CAL = ("pg19-16384", "pg19-32768", "ruler-16384", "ruler-32768", "ruler-65536")
D = 128
B_SHIFT, A_SHIFT, W_SHIFT, RAIL_SHIFT = 9, 9, 19, 6
COEF_SHIFT = W_SHIFT
Q_SHIFT = B_SHIFT + COEF_SHIFT
K_SHIFT = 23
SCALE = np.ldexp(1., RAIL_SHIFT)
INVSQRT = prior.inv_sqrt(D)
STEPS = {0: (3.1728515625, 1.0849609375), 383: (4.314453125, 2.662109375)}


def calibrate(root, rank, learned):
    by_trace = []
    for name in CAL:
        archive = root / name / "layer_17.npz"
        with np.load(archive, allow_pickle=False) as f:
            q = prior.decode(f["q"][:, :4])
        by_trace.append(q.reshape(-1, D))
    _, _, basis = np.linalg.svd(np.concatenate(by_trace), full_matrices=False)
    index = np.abs(basis).argmax(axis=1)
    basis *= np.sign(basis[np.arange(D), index])[:, None]
    basis = np.rint(np.ldexp(basis, B_SHIFT)).astype(np.int64)
    decoded = np.ldexp(basis.astype(np.float64), -B_SHIFT)
    raw = np.linalg.solve(decoded.T, by_trace[-1].T).T[:, :rank]
    norms = np.linalg.norm(raw, axis=1)
    unit = raw / norms[:, None]
    # The long independent trace fixes the direction cover. A negative ray
    # needs no new line because every direction publishes both endpoints.
    worst = np.zeros(len(raw))
    selected = []
    for _ in range(learned):
        j = int(worst.argmin()) if selected else int(norms.argmax())
        selected.append(j)
        worst = np.maximum(worst, np.abs(unit @ unit[j]))
    normals = np.rint(np.ldexp(unit[selected], A_SHIFT)).astype(np.int64)
    normal_bank = np.concatenate([np.eye(rank, dtype=np.int64) << A_SHIFT, normals])
    return basis, normal_bank, selected


def grid(x, shift):
    integer = np.ldexp(x, shift).astype(np.int64)
    assert np.array_equal(x, np.ldexp(integer.astype(np.float64), -shift))
    return integer


def exact_matmul(a, b):
    # Each intermediate integer sum is bounded by the absolute dot budget.
    # NumPy's binary64 GEMM is therefore exact for this integer input.
    bound = int(np.abs(a).max(axis=1).max()) * int(np.abs(b).sum(axis=0).max())
    assert bound < 2**53, bound
    product = a.astype(np.float64) @ b.astype(np.float64)
    result = product.astype(np.int64)
    assert np.array_equal(result, product)
    return result


def score_upper(raw):
    return prior.up(raw * np.where(raw >= 0., INVSQRT[1], INVSQRT[0]))


def region_minmax(values, members):
    # values indexed by (row, direction)
    m, d = values.shape
    pages = values.reshape(-1, wire.PAGE, d)
    grouped = values.reshape(-1, 1, wire.LEAF, d)
    member = members[..., None]
    max_sentinel, min_sentinel = (
        (np.iinfo(values.dtype).max, np.iinfo(values.dtype).min)
        if values.dtype.kind == "i" else (np.inf, -np.inf))
    return ((pages.min(axis=1), pages.max(axis=1)),
            (np.where(member, grouped, max_sentinel).min(axis=2).reshape(-1,d),
             np.where(member, grouped, min_sentinel).max(axis=2).reshape(-1,d)))


def published(values, members, shift):
    res = []
    div = 1 << (shift - RAIL_SHIFT)
    for low, high in region_minmax(values, members):
        low, high = low // div, -((-high) // div)
        assert np.iinfo(np.int16).min <= low.min()
        assert high.max() <= np.iinfo(np.int16).max
        res.append((low.astype(np.int16), high.astype(np.int16)))
    return res


def choice_caps(low, high, target):
    return (np.maximum(target, 0) @ high.T.astype(np.int64) +
            np.minimum(target, 0) @ low.T.astype(np.int64))


class RegionDual:
    def __init__(self, normal_bank, target):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="A NumPy version.*")
            from scipy.optimize._highspy import _core as highs
        self.highs = highs
        self.bank = normal_bank
        self.target = target
        v, rank = normal_bank.shape
        self.model = highs._Highs()
        self.cols = np.arange(2*v, dtype=np.int32)
        self.model.setOptionValue("output_flag", False)
        self.model.setOptionValue("threads", 1)
        self.model.setOptionValue("presolve", "off")
        self.model.setOptionValue("solver", "simplex")
        self.model.setOptionValue("simplex_strategy", 4)
        self.model.setOptionValue("dual_feasibility_tolerance", 1e-9)
        self.model.setOptionValue("primal_feasibility_tolerance", 1e-9)
        rhs = np.ldexp(target.astype(np.float64), -COEF_SHIFT)
        empty = np.empty(0, dtype=np.int32)
        assert self.model.addRows(rank, rhs, rhs, 0, np.zeros(rank+1, dtype=np.int32),
                                  empty, np.empty(0)) == highs.HighsStatus.kOk
        matrix = np.ldexp(np.concatenate([normal_bank, -normal_bank]).astype(np.float64), -A_SHIFT)
        nz, index = np.nonzero(matrix)
        offsets = np.concatenate([[0], np.cumsum(np.bincount(nz, minlength=2*v))]).astype(np.int32)
        assert self.model.addCols(2*v, np.zeros(2*v), np.zeros(2*v), np.repeat(np.inf, 2*v),
                                  len(index), offsets, index.astype(np.int32), matrix[nz,index]) == highs.HighsStatus.kOk

    def cap(self, low, high):
        highs = self.highs
        v, rank = self.bank.shape
        b = np.concatenate([high.astype(np.int64), -low.astype(np.int64)])
        assert self.model.changeColsCost(len(self.cols), self.cols, b.astype(np.float64)) == highs.HighsStatus.kOk
        assert self.model.run() == highs.HighsStatus.kOk
        status = self.model.getModelStatus()
        assert status == highs.HighsModelStatus.kOptimal, status
        guess = np.asarray(self.model.getSolution().col_value)
        assert guess.min() > -1e-7
        w = np.rint(np.ldexp(np.maximum(0., guess), W_SHIFT)).astype(np.int64)
        # LP nonnegative coefficients may only propose a certificate. Use exact
        # signed integer equality completion against the already-paid axis box.
        w_signed = w[:v] - w[v:]
        assert np.max(w) < 2**35
        delta = (self.target << A_SHIFT) - w_signed @ self.bank
        assert np.array_equal((self.target << A_SHIFT), delta + w_signed @ self.bank)
        correction = int(np.maximum(delta, 0) @ high[:rank].astype(np.int64) +
                         np.minimum(delta, 0) @ low[:rank].astype(np.int64))
        num = (int(w @ b) << A_SHIFT) + correction
        assert abs(num) < 2**53, num
        rounded_slack = (np.ldexp(float(num), -(COEF_SHIFT + A_SHIFT)) - self.model.getObjectiveValue()) / SCALE
        return num, int(np.count_nonzero(w)), rounded_slack, int(np.count_nonzero(w_signed[rank:]))


def solve(table, normal_bank, coeff):
    low, high = table
    rank = len(coeff[0])
    axis = choice_caps(low[:, :rank], high[:, :rank], coeff) << A_SHIFT
    cap, active, correction, learned = np.empty_like(axis), np.empty_like(axis), np.zeros_like(axis, dtype=float), np.empty_like(axis)
    for h, target in enumerate(coeff):
        solver = RegionDual(normal_bank, target)
        for j, (l, u) in enumerate(zip(low, high)):
            cap[h,j], active[h,j], correction[h,j], learned[h,j] = solver.cap(l, u)
    record = dict(active_quantiles=[np.quantile(t, [0.,.5,.95,1.]).tolist() for t in active],
                  active_learned_quantiles=[np.quantile(t, [0.,.5,.95,1.]).tolist() for t in learned],
                  max_exact_repair_logit=float(correction.max() / np.sqrt(D)),
                  fraction_improved=(cap < axis).mean(axis=1).tolist())
    cap = np.minimum(cap, axis)
    return np.ldexp(cap.astype(np.float64), -(COEF_SHIFT + A_SHIFT + RAIL_SHIFT)), record


def align(n):
    return (n + wire.LINE - 1) // wire.LINE * wire.LINE


def paid_lines(ids, stride):
    if not len(ids) or stride == 0:
        return 0
    starts = ids * stride // wire.LINE
    ends = ((ids + 1) * stride - 1) // wire.LINE
    width = (stride - 1) // wire.LINE + 2
    fetched = starts[:, None] + np.arange(width)[None]
    return wire.LINE * int(np.unique(fetched[fetched <= ends[:,None]]).size)


def metrics(caps, live, tape, stages, lo, member, plan, split, strides, bank,
            row_bound=None, geometry=True):
    coarse, fine = caps
    m = len(tape)
    n = lo.shape[-1]
    lower = lo.max(axis=1)
    proposed, pivot, reached = terminal_payment(caps, member, lower, tape, stages, m)
    if row_bound is not None:
        # A favorable per-row terminal extension. The reached block still
        # buys both records. Splitting its terminal bucket into row leaves
        # changes key addresses but buys no extra exact rows here.
        inherited = np.repeat(coarse, wire.PAGE, axis=1)
        actual = np.minimum(inherited, row_bound)
        weights = wire.upper_weights(actual, lower)
        proposed = np.any(prior.up(weights / tape) >= wire.GRID[stages,None], axis=0)
        pivot = np.any(actual >= lower[:,None], axis=0)
    bought = proposed | pivot
    ids = np.flatnonzero(reached)
    nf = 2*ids[:,None] + np.arange(2)
    directory = align(bank)
    page_bytes = align((m // wire.PAGE)*strides[0])
    fine_bytes = paid_lines(nf.ravel(), strides[1])
    row_line_bytes = paid_lines(ids, strides[2])
    membership = paid_lines(ids, 2) if geometry else 0
    table = directory + page_bytes + fine_bytes + row_line_bytes + membership
    existing = wire.LINE*(m//wire.PAGE + 2*len(ids))
    raw = (int(bought.sum()) + n - m)*wire.ROW
    signed = coded_payment(plan, bought, n-m)
    board = STEPS[383 if m == 65408 else 0]
    error = [a-b for a,b in zip(caps, live)]
    result = dict(
        page_gap_by_head=[np.quantile(e,[.5,.9,.99,1]).tolist() for e in error[0]],
        bucket_gap_by_head=[np.quantile(e,[.5,.9,.99,1]).tolist() for e in error[1]],
        bucket_frac_below_uniform_raw=[float(np.mean(e <= board[0])) for e in error[1]],
        bucket_frac_below_uniform_signed=[float(np.mean(e <= board[1])) for e in error[1]],
        split_K_B=split["paid_K_B"], signed_selective_K_B=split["signed_K_B"],
        paid_rows=int(bought.sum()), pivot_rows=int(pivot.sum()), proposed_rows=int(proposed.sum()),
        reached_blocks=len(ids), earned_stops_granted=stages.tolist(), sidecar_B=dict(
            bank=directory, pages=page_bytes, regions=fine_bytes, row_codes=row_line_bytes,
            membership=membership, total=table, native_region_lookup=existing),
        key_B=dict(raw_operand=raw,signed_address_operand=signed,
                   raw_with_native_region_lookup=raw+existing,
                   signed_with_native_region_lookup=signed+existing,
                   raw_with_sidecar=raw+table,signed_with_sidecar=signed+table),
        bought_mask_sha256=prior.sha(bought.tobytes())
    )
    return result


def tiny_global_residual(e, k):
    # e actually only accounts for quantized square-basis coefficient error.
    native_min, native_max = k.min(axis=0), k.max(axis=0)
    term = (np.maximum(e,0) @ native_max) + (np.minimum(e,0) @ native_min)
    assert np.abs(term).max() < 2**53
    return np.ldexp(term.astype(np.float64), -(Q_SHIFT+K_SHIFT))


def rank_row_cells(x, coef):
    # Signed halfwidth cell around a nearest lattice value, not a radius.
    denom = 1 << (B_SHIFT + K_SHIFT - RAIL_SHIFT)
    centers = (x + denom//2)//denom
    assert np.iinfo(np.int16).min <= centers.min()
    assert centers.max() <= np.iinfo(np.int16).max
    assert 2*np.abs(centers*denom-x).max() <= denom
    upper_num = 2 * (coef @ centers.T) + np.abs(coef).sum(axis=1)[:,None]
    return np.ldexp(upper_num.astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT+1))


def union_row_bound(rows, members, fine_residual):
    m = rows.shape[1]
    result = np.where(members[None,:,0,:], fine_residual[:,::2,None], fine_residual[:,1::2,None])
    return prior.up(rows + result.reshape(len(rows), m))


def run_endpoint(writer, q, k, v, row, native, split, directed, basis, angles, selected, do_lp, capture):
    mark = time.monotonic()
    m, n = row["m"], row["n"]
    assert len(k) == n
    masks = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)["members"]
    member = ((masks[:,None] & wire.BITS) != 0).reshape(-1,2,wire.LEAF)
    assert np.all(member.sum(axis=1) == 1)
    decoded = prior.decode(k)
    ilo = grid(decoded[:m], K_SHIFT)
    decoded_basis = np.ldexp(basis.astype(np.float64), -B_SHIFT)
    coeff = np.rint(np.ldexp(np.linalg.solve(decoded_basis.T, q.T).T, COEF_SHIFT)).astype(np.int64)
    reconstructed = coeff @ basis
    err = grid(q, Q_SHIFT) - reconstructed
    assert np.abs(reconstructed).max() < 2**53
    real_err = np.ldexp(err.astype(np.float64), -Q_SHIFT)
    assert np.array_equal(q, np.ldexp(reconstructed.astype(np.float64), -Q_SHIFT) + real_err)
    rank = angles.shape[1]
    in_span = np.ldexp((coeff[:,:rank] @ basis[:rank]).astype(np.float64), -Q_SHIFT)
    outside = np.ldexp((coeff[:,rank:] @ basis[rank:] + err).astype(np.float64), -Q_SHIFT)
    assert np.array_equal(q, in_span + outside)
    x = exact_matmul(ilo, basis.T)
    xp = exact_matmul(x[:,:rank], angles[rank:].T)
    xshift = B_SHIFT+K_SHIFT
    lp_table = [tuple(np.concatenate([a,b],axis=1) for a,b in zip(i,j))
                for i,j in zip(published(x[:,:rank], member, xshift), published(xp, member, xshift + A_SHIFT))]
    outside_table = published(x[:,rank:], member, xshift)
    dir_np = len(basis)*D*2 + len(selected)*rank*2
    residual_paid = [prior.up(np.ldexp(choice_caps(low,high,coeff[:,rank:]).astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT))
                     + tiny_global_residual(err,ilo)[:,None])
                     for low,high in outside_table]
    # Current direction enters neither publication above nor the signed dual
    # table. This comparator explicitly grants the live directional residual.
    _, true_residual = prior.scores(outside, decoded[:m])
    _, true_span = prior.scores(in_span, decoded[:m])
    residual_grant = [a.T for _,a in region_minmax(true_residual.T, member)]
    span_grant = [a.T for _,a in region_minmax(true_span.T, member)]
    lo, hi = prior.scores(q, decoded)
    live = wire.live_caps(writer, hi[:, :m])
    tape = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for(tuple(row[key] for key in IDENTITY), 0)).complete(m)
    assert prior.sha(tape.astype("<f8").tobytes()) == row["replicas"][0]["shared_mark_sha256"]
    stages = np.asarray(directed["stops"],dtype=int)
    signed = prior.SignedPlan.encode(k[:m])
    band = dict(offset=row["offset"], pool=m, rank=rank, extra_rays=len(selected),
                selected_ruler64_row_head_indices=selected, capture_pin=prior.TEST_SHA,
                q_outside_l2=(np.linalg.norm(outside,axis=1)/np.linalg.norm(q,axis=1)).tolist(),
                q_outside_score_std=(outside @ decoded[:m].T / np.sqrt(D)).std(axis=1).tolist(),
                max_tiny_residual_global_logit=float(np.max(np.abs(tiny_global_residual(err,ilo))) / np.sqrt(D)),
                results={})
    model = band["results"]
    table_cost = 4*len(angles)
    all_cost = table_cost + 4*(D-rank)
    def take(name,caps,strides,bank, row_bound=None):
        assert all(np.all(a >= b - 6e-9) for a,b in zip(caps,live)), [float((a-b).min()) for a,b in zip(caps,live)]
        r = metrics(caps,live,tape,stages,lo,member,signed,split,strides,bank,row_bound)
        model[name] = r
        print(row["offset"], rank, name, r["key_B"], "rows", r["paid_rows"], "blocks",r["reached_blocks"],
              "elapsed", round(time.monotonic()-mark,2), flush=True)
    def add_grant(a,b):
        return [prior.up(score_upper(x)+y) for x,y in zip(a,b)]
    def add_raw(a,b):
        return [score_upper(prior.up(x+y)) for x,y in zip(a,b)]
    take("live_grant",live,(0,0,0),0)
    assert model["live_grant"]["key_B"]["raw_with_native_region_lookup"] == native["arms"]["live_bounds_grant"]["raw_query_K_B"]
    assert model["live_grant"]["key_B"]["signed_with_native_region_lookup"] == native["arms"]["live_bounds_grant"]["signed_random_query_ledger_K_B"]
    take("exact_projected_and_residual_support_grants", [prior.up(x+y) for x,y in zip(span_grant,residual_grant)],
         (0,0,0),0)
    axes = [np.ldexp(choice_caps(a[:,:rank],b[:,:rank],coeff[:,:rank]).astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT))
            for a,b in lp_table]
    take("axis_box_exact_residual_grant", add_grant(axes,residual_grant),
         (4*rank,4*rank,0),dir_np+4*D)
    take("fully_paid_axis_box", add_raw(axes,residual_paid), (4*D,4*D,0), dir_np+4*D)
    row_pca = score_upper(rank_row_cells(x[:,:rank], coeff[:,:rank]))
    individual = union_row_bound(row_pca, member, residual_grant[-1])
    assert np.all(individual >= hi[:,:m] - 6e-9)
    result_row = score_upper(prior.up(rank_row_cells(x,coeff)+tiny_global_residual(err,ilo)[:,None]))
    assert np.all(result_row >= hi[:,:m] - 6e-9)
    def collapse(row_cap):
        return [up.T for _,up in region_minmax(row_cap.T, member)]
    true_row_paid = collapse(result_row)
    axis_paid = add_raw(axes,residual_paid)
    take("full_rank_row_cells_granted_live_coarse", [live[0],true_row_paid[1]],
         (0,0,wire.LEAF*D*2), dir_np+4*D, result_row)
    if do_lp:
        opt = [solve(table, angles, coeff[:,:rank]) for table in lp_table]
        band["lp_exact_dual"]=[s for _,s in opt]
        supports = [t for t,_ in opt]
        ceiling = add_grant(supports,residual_grant)
        source = add_raw(supports,residual_paid)
        take("polytope_exact_residual_grant", ceiling, (table_cost,table_cost,0),dir_np+4*D)
        take("fully_paid_polytope", source, (all_cost,all_cost,0),dir_np+4*D)
        subrankfine = collapse(individual)[1]
        take("polytope_coarse_subrank_row_cells_residual_grant", [ceiling[0],subrankfine],
             (table_cost,0,wire.LEAF*2*rank),dir_np+4*D,individual)
        take("polytope_coarse_full_rank_row_cells", [source[0],true_row_paid[1]],
             (all_cost,0,wire.LEAF*2*D),dir_np+4*D,result_row)
    return band


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("root", type=Path)
    args.add_argument("output", type=Path)
    args.add_argument("--rank", type=int, default=16)
    args.add_argument("--rays", type=int, default=32)
    args.add_argument("--no-lp", action="store_true")
    test = args.parse_args()
    capture = test.root / "pg19-65536" / "layer_17.npz"
    learned, angles, selected = calibrate(test.root, test.rank, test.rays)
    results = {"calibration_capture_names": CAL, "source_sha256": prior.digest(Path(__file__)),
               "basis_sha256": prior.sha(learned.tobytes()), "angles_sha256": prior.sha(angles.tobytes()),
               "endpoints": []}
    for writer,q,k,v,row,native,split,directed,_ in prepared(capture):
        results["endpoints"].append(
            run_endpoint(writer,q,k,v,row,native,split,directed,learned,angles,selected,not test.no_lp,capture))
        prior.save_json(test.output, results)


if __name__ == "__main__":
    main()
