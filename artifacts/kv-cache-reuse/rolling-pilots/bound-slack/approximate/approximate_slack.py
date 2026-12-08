#!/usr/bin/env python3
"""Mark-blind total-weight grant and a word-level approximate reader screen."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


LEAF = 16
SLACK = (1., 1.25, 1.5, 2., 3., 4., 8., 16., 32.)
EPS = F(1, 20)
PROB = F(1, 100)
K_BILLS = {0: (3609984, 4611840), 383: (3418240, 4534272)}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@lru_cache(maxsize=2)
def budgets(bonus):
    eta = F(1, 25) * (F(1, 1610) + (F(9, 320) if bonus else 0))
    return tuple(gate.float_up(gate.ln_bounds(f / eta)[1]) for f in (6, 12, 4))


def root_lower(squared):
    root = math.sqrt(float(squared))
    while F(root) ** 2 > squared:
        root = math.nextafter(root, 0.)
    return F(root)


def float_lower(value):
    result = float(value)
    return math.nextafter(result, -math.inf) if F(result) > value else result


def logs_exp(q, keys):
    return iv.exp_bounds(*iv.scores(q, keys))


def cap_table(q, keys, pool):
    # This function is the live-sum grant. The reader receives only its table.
    _, upper = logs_exp(q, p.prior.decode(keys[:pool]))
    return iv.positive_sum_bounds(upper.reshape(len(q), -1, LEAF))[1]


def choose_cuts(table, tail_mass, m, n, off):
    fractions = table / table.sum(axis=1, keepdims=True)
    order = np.argsort(-fractions.max(axis=0), kind="stable")
    nreg = len(order)
    table_bytes = p.ceil_line(table.nbytes)
    cuts = {}
    for label, k in zip(("split_budget", "signed_budget"), K_BILLS[off], strict=True):
        cuts[label] = min(nreg, max(0, (k - table_bytes - (n-m)*p.ROW) // (LEAF*p.ROW)))
    remain = np.pad(np.cumsum(table[:, order[::-1]], axis=1)[:, ::-1], ((0, 0), (0, 1)))
    mass_ratio = (remain / (remain[:, :1] + tail_mass[:, None])).max(axis=0)
    for label, target in (("one_percent", .01), ("one_tenth_percent", .001)):
        cuts[label] = int(np.flatnonzero(mass_ratio <= target)[0])
    return order, cuts, table_bytes


def acquired_tape(m, ids, seed):
    roots = p.ref.dyadic_roots(m)
    forest = p.ref.ClockForest(roots, seed)
    marks = np.empty(len(ids))
    pending = [(node, 0, len(ids)) for node in roots]
    visits = 0
    while pending:
        node, a, b = pending.pop()
        start, size = node
        lo, hi = np.searchsorted(ids[a:b], (start, start + size)) + a
        if hi == lo:
            continue
        visits += 1
        if size == 1:
            assert hi == lo + 1
            marks[lo] = -math.expm1(-forest.clock[node])
        else:
            pending.extend((child, lo, hi) for child in forest.children(node))
    assert np.all((0 < marks) & (marks <= 1))
    return marks, len(forest.clock), visits


def omission_bounds(B, j, glo, ghi, retrieved_lower):
    if B == 0.:
        return dict(HT_upper=0., count_upper=0, missed_pool_fraction_upper=0.)
    log_budget = gate.ln_bounds(F(len(glo), 1) / PROB)[1]
    intensity = F(B) / F(float(glo[j]))
    lambdas = (F(1, 16), F(1, 8), F(1, 4), F(1, 2), F(1), F(2), F(4), F(8), F(16))
    dimensionless = min((intensity * (exponential_upper(lam) - 1) + log_budget) / lam
                        for lam in lambdas)
    cap = dimensionless * F(float(ghi[j]))
    return dict(HT_upper=gate.float_up(cap), count_upper=math.floor(dimensionless),
                missed_pool_fraction_upper=gate.float_up(cap / (cap + F(retrieved_lower))))


@lru_cache(maxsize=9)
def exponential_upper(lam):
    return F(float(iv.exp_bounds(np.asarray(float(lam)), np.asarray(float(lam)))[1]))


def allowed_mass(record, words, vmax, retained_mass, retained_norm_cap):
    # Each number is a lower bound on the omitted mass that this level tolerates.
    # Clip the statistical lower bound at a deterministic energy upper bound.
    # This preserves its confidence guarantee and makes the early abstention
    # test a necessary condition on every tape.
    qlo = min(F(record["Q_lower"]), F(retained_mass[1])*F(retained_norm_cap)**2)
    xnorm = float(iv.norm_bounds(words.astype(np.float64))[1])
    alo, ahi = map(F, record["A"])
    residual = F(record["arithmetic_residual_upper"]) + F(record["bennett_radius_upper"])
    distance = F(record["output_center_distance_upper"])
    direct_terms, ratios = [], []
    for d in map(F, retained_mass):
        lhs = residual + max(abs(d-alo), abs(d-ahi))*distance
        root = root_lower(d*qlo)
        direct_terms.append(EPS*root-lhs)
        ratios.append(lhs/root)
    direct = min(direct_terms) / (F(vmax) + F(xnorm))
    retained = max(ratios)
    cauchy = F(retained_mass[0]) * (EPS**2 - retained**2) / (1 + retained)**2
    return max(direct, cauchy)


def ordinary_upper(region_mask, table, factor, pivot_lo):
    omitted = iv.positive_sum_bounds(table[:, ~region_mask])[1] if (~region_mask).any() else np.zeros(len(table))
    return iv.up(iv.up(omitted * factor) / pivot_lo) if (~region_mask).any() else omitted


def obtain_retained(q, k, ids, m, n):
    selected = np.r_[ids, np.arange(m, n)]
    selected_keys = p.prior.decode(k[selected])
    dots = np.concatenate([tile for _, tile in iv.iter_bf16_dots(q, selected_keys)], axis=1)
    local_pivot = dots.argmax(axis=1)
    exact_pivot = dots[np.arange(len(q)), local_pivot]
    pivot_scaled_lo, _ = logs_exp(q, selected_keys[local_pivot])
    pivot_scaled_lo = pivot_scaled_lo.diagonal().copy()
    assert np.all(pivot_scaled_lo > 0.)
    w = iv.exp_bounds(*iv.shifted_dot_bounds(dots, exact_pivot, p.D))
    w = (w[0], np.minimum(w[1], 1.))
    scores = q @ selected_keys.T / math.sqrt(p.D)
    nominal = np.exp(scores - scores[np.arange(len(q)), local_pivot, None])
    return dict(w=w, nominal=nominal, pivot_scaled_lo=pivot_scaled_lo, pivot=selected[local_pivot],
                exact_dense_subset_B=len(selected)*p.ROW)


def evaluate(q, k, v, table, order, leaves, m, n, seed, vmax, grid, issuer, table_bytes):
    region_mask = np.zeros(table.shape[1], dtype=bool)
    region_mask[order[:leaves]] = True
    ids = np.flatnonzero(np.repeat(region_mask, LEAF))
    state = obtain_retained(q, k, ids, m, n)
    pool_ids = len(ids)
    h = len(q)
    glo, ghi = grid
    wlo, whi = state["w"]
    nh = state["nominal"]
    value = issuer.ValueStore(v[:n], m)
    tail_values = value.tail
    retained_norm_cap = max(vmax, float(iv.norm_bounds(tail_values)[1].max()))
    exact_tail = nh[:, pool_ids:]
    ticks = exact_tail.sum(1), exact_tail @ tail_values
    ret_lo, ret_hi = iv.positive_sum_bounds(wlo)[0], iv.positive_sum_bounds(whi)[1]
    caps = [ordinary_upper(region_mask, table, factor, state["pivot_scaled_lo"]) for factor in SLACK]
    excluded = table[:, ~region_mask].max(axis=1) if (~region_mask).any() else np.zeros(h)
    arms = []
    for factor, B in zip(SLACK, caps, strict=True):
        assert np.all(B >= 0)
        pivot = bool(np.all(iv.up(excluded * factor) < state["pivot_scaled_lo"]))
        # The direct test already pays B*vmax, and the retained norm may be
        # larger on the exact tail. This upper allowance also covers Cauchy.
        possible = [EPS*F(float(d))*F(retained_norm_cap)/F(vmax) for d in ret_hi]
        reason = "pivot" if not pivot else ("ordinary_budget" if any(F(float(b)) > a
                                                                       for b, a in zip(B, possible)) else None)
        fractions = [gate.float_up(F(float(b))/(F(float(b))+F(float(d))))
                     for b,d in zip(B,ret_lo,strict=True)] if pivot else None
        arms.append(dict(multiplier=factor, mass_cap=B.tolist(), unavailable=reason, stops=[None]*h,
                         ordinary_unopened_fraction_upper=fractions))
    # Only the retained parts of the predetermined mask supply decisions.
    marks, states, visits = acquired_tape(m, ids, seed) if any(a["unavailable"] is None for a in arms) else (None, 0, 0)
    saved = {}
    if marks is not None:
        first_lo, first_hi = issuer.entry_bounds(wlo[:, :pool_ids], whi[:, :pool_ids], marks)
        hot_lo, hot_hi = np.searchsorted(-glo, -whi[:, :pool_ids]), np.searchsorted(-ghi, -wlo[:, :pool_ids])
        anchors = [None]*h
        for j in range(len(glo)):
            if all(a["unavailable"] or all(r is not None for r in a["stops"]) for a in arms):
                break
            for head in range(h):
                active = [a for a in arms if a["unavailable"] is None and a["stops"][head] is None]
                if not active:
                    continue
                hit = first_hi[head] <= j
                assert np.array_equal(hit, first_lo[head] <= j)
                seen = np.flatnonzero(hit)
                hot = hot_hi[head, seen] <= j
                assert np.array_equal(hot, hot_lo[head, seen] <= j)
                assert np.array_equal(first_lo[head, seen], first_hi[head, seen])
                values = value.rows(ids[seen])
                x = issuer.emitted(head, j, ticks, nh[head, seen], values, hot)
                heavies = seen[hot]
                known_w = tuple(np.r_[w[head, pool_ids:], w[head, heavies]] for w in (wlo, whi))
                rec, anchors[head] = gate.check(j, grid, vmax, known_w, np.concatenate((tail_values, values[hot])),
                                               values[~hot], first_hi[head, seen[~hot]], marks[seen[~hot]], x, anchors[head])
                allowance = allowed_mass(rec, x, vmax, (float(ret_lo[head]), float(ret_hi[head])), retained_norm_cap)
                for arm in active:
                    B = arm["mass_cap"][head]
                    if allowance >= F(B):
                        htlo = float(gate.positive_lo(gate.pslo(wlo[head, heavies]) +
                                                    gate.positive_lo(glo[j]*len(seen[~hot]))))
                        loss = omission_bounds(B, j, glo, ghi, htlo)
                        arm["stops"][head] = j
                        saved[arm["multiplier"], head] = (x, ids[seen], loss, float_lower(allowance))
    return dict(arms=arms, saved=saved, ids=ids, marks=marks, clock_states=states, retained_tree_visits=visits,
                paid_K_B=state["exact_dense_subset_B"]+table_bytes, pivot=state["pivot"].tolist())


def full_completion(q, k, v):
    """Form and certify the actual dense FP32 replacement on native words."""
    key, value = p.prior.decode(k), p.prior.decode(v)
    wlo, whi = iv.exp_bounds(*iv.scores_shifted_exact(q, key))
    score = q @ key.T / math.sqrt(p.D)
    weight = np.exp(score-score.max(axis=1,keepdims=True))
    x = ((weight@value)/weight.sum(axis=1,keepdims=True)).astype("<f4")
    energy = gate.positive_lo(iv.norm_bounds(value)[0]**2)
    bounds = []
    for h in range(len(q)):
        rxlo,rxhi=gate.vector_sum(wlo[h],whi[h],iv.down(value-x[h]),iv.up(value-x[h]))
        rx=float(gate.box_norm(rxlo,rxhi))
        dlo=gate.pslo(wlo[h])
        qlo=gate.pslo(gate.positive_lo(wlo[h]*energy))
        assert F(rx)**2 <= EPS**2*F(dlo)*F(qlo)
        bounds.append(gate.upper_ratio(rx,dlo,qlo))
    return dict(output_FP32_sha256=p.prior.sha(x.tobytes()), directed_RMS_bounds=bounds)


def audit(result, q, k, v, m, n, seed, table_bytes, fallback):
    ids = result.pop("ids")
    outputs = result.pop("saved")
    marks = result.pop("marks")
    mask = np.zeros(m, dtype=bool)
    mask[ids] = True
    scores = q @ p.prior.decode(k[:n]).T / math.sqrt(p.D)
    weights = np.exp(scores - scores.max(axis=1, keepdims=True))
    true_ordinary = weights[:, :m][:, ~mask].sum(axis=1) / weights.sum(axis=1)
    vals = p.prior.decode(v[:n])
    dense = (weights@vals)/weights.sum(axis=1, keepdims=True)
    rms = np.sqrt((weights@np.einsum("ij,ij->i", vals, vals))/weights.sum(axis=1))
    complete = p.ref.ClockForest(p.ref.dyadic_roots(m), seed).complete(m)
    if marks is not None:
        assert np.array_equal(complete[ids], marks)
    result["actual_ordinary_omitted_fraction"] = true_ordinary.tolist()
    result["retained_pool_rows"] = len(ids)
    for arm in result["arms"]:
        if arm["unavailable"] or any(z is None for z in arm["stops"]):
            arm["unavailable"] = arm["unavailable"] or "grid"
            arm["dense_completion"] = dict(**fallback(), total_K_B=n*p.ROW+table_bytes,
                                          total_V_B=n*p.ROW,norm_B=p.LINE)
            continue
        assert np.array_equal(scores.argmax(axis=1), result["pivot"])
        words, used, checks = [], set(), []
        for head, j in enumerate(arm["stops"]):
            x, bought, loss, allowance = outputs[arm["multiplier"], head]
            tau = p.GRID[j]
            w = weights[head,:m]
            hit = w / complete >= tau
            assert np.array_equal(bought, np.flatnonzero(hit & mask))
            hidden = hit & ~mask
            omitted_HT = np.maximum(tau, w[hidden]).sum()
            error = float(np.linalg.norm(x.astype(np.float64)-dense[head]) / rms[head])
            used.update(bought.tolist())
            words.append(x)
            checks.append(dict(**loss, actual_omitted_HT=float(omitted_HT), actual_missed_count=int(hidden.sum()),
                               actual_missed_heavy=int(np.count_nonzero(hidden & (w >= tau))),
                               actual_FP32_original_RMS=error, allowed_ordinary_mass_lower=allowance,
                               actual_HT_and_count_within_caps=bool(omitted_HT <= loss["HT_upper"] and
                                                                  hidden.sum() <= loss["count_upper"])))
        arm["checks"] = checks
        arm["output_FP32_sha256"] = p.prior.sha(np.asarray(words, dtype="<f4").tobytes())
        arm["V_B"] = (len(used)+n-m)*p.ROW
        arm["norm_B"] = p.LINE


def main():
    global p, iv, gate
    if not __debug__:
        raise RuntimeError("require assertions enabled for the pilot")
    ap = argparse.ArgumentParser(description=__doc__)
    for field in ("repo", "archive", "output"):
        ap.add_argument(field, type=Path)
    ap.add_argument("--offset", type=int, choices=(0, 383), required=True)
    args = ap.parse_args()
    assert not args.output.exists()
    work = args.repo / "artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0, str(work/"progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    gate = load("approximate_guard", work/"directed-sampled-output/gate.py")
    issuer = load("issuer", work/"directed-sampled-output/replay.py")
    gate.logs = budgets
    issuer.p, issuer.iv = p, iv
    issuer.glo, issuer.ghi = grid = gate.exact_grid(p.GRID)
    assert p.prior.digest(args.archive) == p.prior.TEST_SHA
    with np.load(args.archive, allow_pickle=False) as source:
        off = args.offset
        k, v = source["k"][:,0], source["v"][:,0]
        q = p.prior.decode(source["q"][off,:4])
        n = int(source["query_positions"][off])+1
    m = (n-64)//p.PAGE*p.PAGE
    seed = p.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n-1), 0)
    # One original-value norm record derived at publication, not a query scan.
    vmax = float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
    table = cap_table(q, k, m)
    tail_lo, _ = logs_exp(q, p.prior.decode(k[m:n]))
    order, cuts, table_bytes = choose_cuts(table, iv.positive_sum_bounds(tail_lo)[0], m, n, off)
    @lru_cache(maxsize=1)
    def completion():
        # Each deficient diagnostic arm can complete this same frozen query.
        return full_completion(q,k[:n],v[:n])

    results = {}
    for name, leaves in cuts.items():
        result = evaluate(q,k,v,table,order,leaves,m,n,seed,vmax,grid,issuer,table_bytes)
        audit(result,q,k,v,m,n,seed,table_bytes,completion)
        results[name] = result
        print(off, name, leaves, result["paid_K_B"], result["actual_ordinary_omitted_fraction"],
              [(r["multiplier"], r["unavailable"] or r["stops"]) for r in result["arms"]], flush=True)
    args.output.write_text(json.dumps(dict(archive_sha256=p.prior.TEST_SHA, profile=results,
        offset=off, regions=len(order), region_size=LEAF, grant_table_B=table_bytes,
        value_norm_bound=vmax, pool=m, n=n, comparator_K_B=K_BILLS[off]),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
