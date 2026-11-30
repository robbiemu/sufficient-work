#!/usr/bin/env python3
"""Replay disjoint, query-independent key regions on frozen BF16 decoder traces.

Every completed chronological chunk is partitioned into equal spatial leaves.
Each leaf stores a BF16 center and an outward FP32 radius. An optional sidecar
stores upper log mean masses about the center at fixed calibration directions.
The incomplete chunk is read exactly. The six heads share all raw leaf reads.
Numerical certificates use only the headers and exact keys observed so far.
radial97 returns a retained mean at a literal 1/40 omitted-mass cap.
radial97_center returns the center for a 1/20 normalized output tolerance.

In this offline replay raw scores and the chosen profile columns can be batched.
The same profile column is a function of the frozen calibration vector and the
sealed keys, independent of the evaluated query. --eager-profiles materializes
all columns. The ledger always charges the entire persistent index and charges
all query-time reads, including the search of the frozen direction library.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from itertools import combinations
import hashlib
import json
from math import ceil
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_cert_intervals import (
    _inverse_sqrt_bounds, distance_upper, down, exp_bounds, norm_bounds,
    positive_sum_bounds, scores, scores_shifted_exact, sum_bounds, up,
)
from kv_cert_reference import (
    _fraction_float, _integer_dots, _mass_integers, dense_reference_bounds, reference_error_bounds,
)
from kv_region_tree import (
    AppendOnlyForest, RegionTree, packed_header, round_bf16, safe_product, stored_log_average, traverse,
)
from replay_kv_decoder_certificates import (
    bound_retained, f32_endpoint, reduction_slack, shifted_weights, suffix_mass,
    widen_positive,
)
from replay_kv_decoder_headroom import expand_bf16, load_layer


CHUNK = 1024
LEAF = 32
LLOYD_STEPS = 3
MIX_STEPS = 3
DENOMINATOR = 1024
RADIAL_KNOTS = np.asarray([0.,.25,.5,1.,2.])


def spatial_members(keys):
    """Stable balanced centroid splits inside each immutable chronological chunk."""
    if len(keys) % CHUNK:
        raise ValueError("only complete chunks may enter the index")
    members = np.arange(len(keys)).reshape(-1, CHUNK)
    while members.shape[1] > LEAF:
        points = keys[members]
        mean = points.mean(axis=1)
        diff = points - mean[:, None, :]
        farthest = np.einsum("nkd,nkd->nk", diff, diff).argmax(axis=1)
        direction = diff[np.arange(len(members)), farthest]
        half = members.shape[1] // 2
        for step in range(LLOYD_STEPS + 1):
            projection = np.einsum("nkd,nd->nk", points, direction)
            order = np.argsort(projection, axis=1, kind="stable")
            if step < LLOYD_STEPS:
                lower = np.take_along_axis(points, order[:, :half, None], axis=1)
                direction = mean - lower.mean(axis=1)
        members = np.take_along_axis(members, order, axis=1).reshape(-1, half)
    return members


@dataclass
class Regions:
    members: np.ndarray
    center: np.ndarray
    radius: np.ndarray
    library: np.ndarray
    profiles: dict = field(default_factory=dict)
    absolute_profiles: dict = field(default_factory=dict)
    radial_profiles: dict = field(default_factory=dict)
    build_logits: dict = field(default_factory=dict)
    member_radii: np.ndarray | None = None

    @classmethod
    def build(cls, keys, library, chronological=False):
        members = (np.arange(len(keys)).reshape(-1, LEAF)
                   if chronological else spatial_members(keys))
        ordered = keys[members]
        center = round_bf16(ordered.mean(axis=1))
        distances = distance_upper(ordered, center[:, None, :])
        radius = f32_endpoint(distances.max(axis=1),upper=True)
        # Individual radii are used during radial sidecar construction only.
        return cls(members, center, radius, library, member_radii=distances)

    def materialize(self, indices, keys):
        """Build a leaf log-mean upper bound for each requested frozen direction."""
        pending = sorted(set(map(int, indices)) - self.profiles.keys())
        for start in range(0, len(pending), 8):
            ids = pending[start:start+8]
            probes = self.library[ids]
            center_lo = scores(probes, self.center)[0]
            key_hi = scores(probes, keys)[1][:, self.members]
            centered = up(key_hi - center_lo[:, :, None])
            self.profiles.update(zip(ids, stored_log_average(centered)))

    def materialize_absolute(self, indices, keys):
        pending = sorted(set(map(int,indices))-self.absolute_profiles.keys())
        for start in range(0,len(pending),8):
            ids = pending[start:start+8]
            logit_hi = scores(self.library[ids], keys)[1][:,self.members]
            self.absolute_profiles.update(zip(ids,stored_log_average(logit_hi)))

    def knots(self, index):
        scale = np.linalg.norm(self.library[index])/np.sqrt(self.library.shape[1])
        unit = np.ldexp(1.,int(np.frexp(scale)[1])-1) if scale else 1.
        return RADIAL_KNOTS*unit

    def radial_column(self, anchor, knot, keys):
        if knot == 0:
            self.materialize_absolute([anchor],keys)
            return self.absolute_profiles[anchor]
        pair = (anchor,knot)
        if pair not in self.radial_profiles:
            if anchor not in self.build_logits:
                self.build_logits[anchor] = scores(self.library[[anchor]],keys)[1][0,self.members]
            term = safe_product(self.knots(anchor)[knot],self.member_radii)
            self.radial_profiles[pair] = stored_log_average(up(self.build_logits[anchor]+term))
        return self.radial_profiles[pair]

    def radial_bound(self, anchor, t, keys, cold):
        """Bound log mean exp(a·k/sqrt(d)+t||k-c||) by adjacent stored knots."""
        grid = self.knots(anchor)
        high = int(np.searchsorted(grid,t))
        if high == len(grid):
            j = len(grid)-1
            entry = self.radial_column(anchor,j,keys)[cold]
            return up(entry+safe_product(up(t-grid[j]),self.radius[cold])), {(anchor,j)}
        right = self.radial_column(anchor,high,keys)[cold]
        if grid[high] == t or high == 0:
            return right, {(anchor,high)}
        low = high-1
        left = self.radial_column(anchor,low,keys)[cold]
        # Move to a dyadic convex weight whose interpolated argument is
        # >=t. The log-mean profile is nondecreasing and convex in t.
        xhi = up(up(t-grid[low])/down(grid[high]-grid[low]))
        coeff = min(1.,np.ceil(up(xhi*DENOMINATOR))/DENOMINATOR)
        if not np.all(np.isfinite(right)) or not np.all(np.isfinite(left)):
            return np.maximum(left,right), {(anchor,low),(anchor,high)}
        combo = sum_bounds(np.stack((up((1.-coeff)*left),up(coeff*right)),axis=1))[1]
        return combo, {(anchor,low),(anchor,high)}


def calibration_libraries(root, layers):
    """Read only Q from the original calibration prompts, preserving head identity."""
    prompts = [p for p in sorted(root.iterdir()) if (p / "prompt.json").is_file()
               and json.loads((p / "prompt.json").read_text())["split"] == "calibration"]
    if not prompts:
        raise ValueError("the original trace root must supply calibration queries")
    libraries = {}
    for layer in layers:
        all_q = []
        for prompt in prompts:
            with np.load(prompt / f"layer_{layer:02}.npz") as data:
                all_q.append(expand_bf16(data["q"]))
        libraries[layer] = np.concatenate(all_q, axis=0).transpose(1, 0, 2).copy()
    positions = np.concatenate([json.loads((p / "prompt.json").read_text())["query_positions"]
                                for p in prompts])
    return libraries, positions, [p.name for p in prompts]


def phase_templates(library, positions, initial):
    """Move stored calibration directions to the prompt's public prefill boundary.

    These new BF16 vectors are arbitrary frozen anchors for the proof. A RoPE
    rephasing error can weaken the certificate without affecting its validity.
    Each calibration anchor keeps its original slot in the fixed four-step
    template. The same bank remains valid at all subsequent append positions.
    """
    columns, d = library.shape[1:]
    if d != 128 or columns != len(positions) or columns % 4:
        raise ValueError("the pinned Qwen RoPE template requires four slots of width 128")
    frequency = 1. / np.float64(1_000_000.)**(np.arange(0, d, 2) / d)
    delta = initial + np.arange(columns) % 4 - positions
    phase = delta[:, None]*frequency
    c, s = np.cos(phase), np.sin(phase)
    left, right = np.split(library, 2, axis=-1)
    return round_bf16(np.concatenate((left*c-right*s, right*c+left*s), axis=-1))


def mixture(query, library):
    """Choose at most four fixed directions and dyadic nonnegative coefficients."""
    dist = np.einsum("ad,ad->a", library-query, library-query)
    first = int(dist.argmin())
    coeff = np.zeros(len(library))
    coeff[first] = 1.
    point = library[first].copy()
    for _ in range(MIX_STEPS):
        residual = query - point
        idx = int((library @ residual).argmax())
        delta = library[idx] - point
        length = delta @ delta
        if length == 0:
            break
        weight = float(np.clip((residual @ delta) / length, 0., 1.))
        if weight == 0:
            break
        coeff *= 1.-weight
        coeff[idx] += weight
        point += weight * delta
    exact = np.floor(coeff * DENOMINATOR).astype(int)
    missing = DENOMINATOR - int(exact.sum())
    order = np.argsort(-(coeff * DENOMINATOR - exact), kind="stable")
    exact[order[:missing]] += 1
    indices = np.flatnonzero(exact)
    weights = exact[indices].astype(np.float64) / DENOMINATOR
    # BF16 times an integer of at most 11 bits, scaled by 2**-10, is
    # exactly representable in binary64 throughout the finite BF16 range.
    low, high = sum_bounds((library[indices] * weights[:, None]).T)
    residual = np.maximum(np.abs(down(query - high)), np.abs(up(query - low)))
    radius = float(norm_bounds(residual)[1])
    return indices, weights, radius


def envelope(index, query, keys, local_hi, *, profile):
    """Return scaled leaf mass upper bounds, a query-observable shift, and reads."""
    heads, width = query.shape
    quant = _inverse_sqrt_bounds(width)[1]
    center_hi = scores(query, index.center)[1]
    ball_error = safe_product(safe_product(norm_bounds(query)[1][:, None], index.radius), quant)
    ball = up(center_hi + ball_error)
    # Leave headroom on both sides of zero for very loose regional bounds.
    # Both maxima depend only on already-read headers and the exact local tail.
    shift = np.maximum(ball.max(axis=1)-500., local_hi.max(axis=1))
    if not np.all(np.isfinite(shift)):
        return None
    ball_arg = up(ball - shift[:, None])
    bound = safe_product(LEAF, exp_bounds(ball_arg, ball_arg)[1])
    read_columns = 0
    worst_residual = []
    if profile:
        per_head = len(index.library) // heads
        for head, q in enumerate(query):
            start = head * per_head
            lib = index.library[start:start+per_head]
            ids, coeff, mixed_radius = mixture(q, lib)
            index.materialize(start + ids, keys)
            read_columns += len(ids)
            profiles = np.asarray([index.profiles[start+int(i)] for i in ids])
            shifts = up(up(center_hi[head] - shift[head]) + profiles)

            def weighted_residual(radii):
                deviation = safe_product(safe_product(radii[:, None], index.radius), quant)
                arg = up(shifts + deviation)
                return exp_bounds(arg, arg)[1]

            alone = weighted_residual(distance_upper(lib[ids], q)).min(axis=0)
            terms = weighted_residual(np.full(len(ids), mixed_radius))
            combo = positive_sum_bounds(safe_product(terms, coeff[:, None]), axis=0)[1]
            bound[head] = np.minimum(bound[head], safe_product(LEAF, np.minimum(alone, combo)))
            qnorm = np.linalg.norm(q)
            worst_residual.append(float(mixed_radius / qnorm) if qnorm else 0.)
    return bound, shift, read_columns, worst_residual


def chosen_order(upper, true_lower, initial):
    """Choose the largest remaining bound for the head with the worst mass ratio.

    The FP64 running totals here affect scheduling only. The stop recomputes a
    directed sum over the full disjoint unseen frontier. Raw masses from an
    individual leaf enter the schedule only after that leaf has been selected.
    """
    heads, leaves = upper.shape
    ranked = np.argsort(-upper, axis=1, kind="stable")
    cursor = np.zeros(heads, dtype=int)
    unseen = np.ones(leaves, dtype=bool)
    remain = upper.sum(axis=1)
    retained = initial.copy()
    order = np.empty(leaves, dtype=int)
    with np.errstate(divide="ignore", invalid="ignore"):
        for step in range(leaves):
            if step and step % 16 == 0:
                remain = upper[:, unseen].sum(axis=1)
            ratio = np.where(remain == 0., -np.inf, np.log(remain)-np.log(retained))
            h = int(ratio.argmax())
            while not unseen[ranked[h, cursor[h]]]:
                cursor[h] += 1
            leaf = ranked[h, cursor[h]]
            order[step] = leaf
            unseen[leaf] = False
            remain = np.maximum(0., remain-upper[:, leaf])
            retained += true_lower[:, leaf]
    return order


def necessary_reads(upper_lo, true_lo, total_hi, history, unseen_multiplier=39):
    """Any-order whole-leaf raw read floor for the specified envelope.

    For an omitted cap 1/(s+1), a valid O needs sum_(j in O) (s b_hj + m_hj)/T_h <= 1.
    Add the inequalities for any nonempty head subset, sort lower bounds for
    their leaf costs, and upper-bound the possible number of omitted leaves.
    """
    with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
        cost = np.maximum(0., down(down(down(unseen_multiplier * upper_lo) + true_lo) / total_hi[:, None]))
    cost = np.where(np.isnan(cost),0.,cost)
    return floor_from_cost(cost, history)


def floor_from_cost(cost, history):
    heads, leaves = cost.shape
    max_omitted = leaves
    slack, floor = reduction_slack(leaves, heads, 1)
    for size in range(1, heads+1):
        sets = np.asarray(list(combinations(range(heads), size)))
        terms = positive_sum_bounds(cost[sets], axis=1)[0]
        prefix = np.sort(terms, axis=1).cumsum(axis=1)
        prefix_lo = widen_positive(prefix, slack, floor)[0]
        max_omitted = min(max_omitted, int((prefix_lo <= size).sum(axis=1).min()))
    return history - LEAF * max_omitted


def evaluate_frontier(upper, weight, index, history):
    lo, hi = weight
    indexed = index.members.size
    raw_lo = lo[:, index.members]
    raw_hi = hi[:, index.members]
    true_lo = positive_sum_bounds(raw_lo)[0]
    true_hi = positive_sum_bounds(raw_hi)[1]
    initial = positive_sum_bounds(lo[:, indexed:])[0]
    order = chosen_order(upper, true_lo, initial)
    slack, floor = reduction_slack(history+1, len(order), 1)
    mass = np.c_[initial, true_lo[:, order]].cumsum(axis=1)
    retained = widen_positive(mass, slack, floor)[0].T
    unseen = suffix_mass(upper[:, order], 1, upper=True)
    # For a cap of 1/40 the criterion is exactly 39 U <= Z. The last suffix
    # is zero by construction, including when all nonempty suffixes underflow.
    passes = np.all(safe_product(39., unseen) <= retained, axis=1)
    total_hi = positive_sum_bounds(hi)[1]
    lower_floor = necessary_reads(upper, true_lo, total_hi, history)
    return order, unseen, np.flatnonzero(passes), lower_floor, true_lo, true_hi, raw_lo, raw_hi


def kappa(upper, lo, hi, indexed):
    # Report log10 of a directed upper endpoint. The incomplete historical
    # chunk and the current pair are included in both the envelope and Z.
    numerator = up(positive_sum_bounds(upper)[1] + positive_sum_bounds(hi[:, indexed:])[1])
    total = positive_sum_bounds(lo)[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        values = up(numerator / total)
    return [float(np.log10(x)) if x > 0 and np.isfinite(x) else None for x in values]


def center_output(open_output, missing, retained_error, value_lo):
    """Enclose the distance from the represented vector to (1-u) times the exact opened mean."""
    scale = 1. - missing
    scale_lo = np.maximum(0., down(scale))[:, None]
    scale_hi = np.minimum(1., up(scale))[:, None]
    with np.errstate(under="ignore", over="ignore"):
        output = scale[:, None] * open_output
        lo = down(np.where(open_output >= 0., scale_lo, scale_hi) * open_output)
        hi = up(np.where(open_output >= 0., scale_hi, scale_lo) * open_output)
        # Bound both the subtraction in 1-u and the component multiplication.
        delta = np.maximum(up(output - lo), up(hi - output))
        delta = np.where((missing[:, None] == 0.) | (open_output == 0.), 0., delta)
        absolute = norm_bounds(delta)[1]
        scaling_error = np.where(absolute == 0., 0., up(absolute / value_lo))
        error = up(up(missing + safe_product(scale_hi[:, 0], retained_error)) + scaling_error)
    return output, error


def output_bounds_by_head(tokens, weight, values, value_lo, value_hi, unseen, *, center=False):
    lo, hi = (w[:, tokens] for w in weight)
    den = lo.sum(axis=1)
    zlo = positive_sum_bounds(lo)[0]
    zhi = positive_sum_bounds(hi)[1]
    if (not np.all((zlo > 0.) & (zlo <= zhi) & np.isfinite(zhi))
            or not np.all(np.isfinite(unseen) & (unseen >= 0.))):
        return None
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        missing = np.where(unseen == 0., 0., up(unseen / down(zlo + unseen)))
    cap_denominator = 20 if center else 40
    if not np.all(np.isfinite(missing) & (missing >= 0.) & (safe_product(cap_denominator, missing) <= 1.)):
        return None
    if value_lo == value_hi == 0.:
        return np.zeros((len(lo), values.shape[-1])), missing, np.zeros_like(missing)
    if not 0. < value_lo <= value_hi or not np.isfinite(value_hi):
        return None
    # A product of positive lower endpoints can round to zero. Rounding
    # that zero down gives a negative subnormal, unsuitable for division.
    with np.errstate(under="ignore", over="ignore"):
        normalizer = down(zlo * value_lo)
    if not np.all(np.isfinite(normalizer) & (normalizer > 0.)):
        return None
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        numerator = lo @ values[tokens]
        if not np.all(np.isfinite(numerator)) or not np.all(np.isfinite(numerator / den[:, None])):
            return None
        result = bound_retained(numerator, den, zlo, zhi, value_hi, slack, floor)
        if not np.all(np.isfinite(result.residual_upper) & (result.residual_upper >= 0.)):
            return None
        rounding = up(result.residual_upper / normalizer)
    if not np.all(np.isfinite(rounding) & (rounding >= 0.)):
        return None
    if center:
        output, error = center_output(result.output, missing, rounding, value_lo)
    else:
        output, error = result.output, up(rounding + safe_product(2., missing))
    if (not np.all(np.isfinite(output)) or
            not np.all(np.isfinite(error) & (error >= 0.) & (safe_product(20., error) <= 1.))):
        return None
    return output, missing, error


def output_check(tokens, weight, values, value_lo, value_hi, unseen, *, center=False):
    """Check a frontier and return the group maxima used in replay records."""
    result = output_bounds_by_head(tokens, weight, values, value_lo, value_hi, unseen, center=center)
    if result is None:
        return None
    output, missing, error = result
    return output, float(missing.max()), float(error.max())


def oracle(maximum, raw_lo, raw_hi, mass_lo, mass_hi, lo, hi, index, history):
    if maximum:
        lower = np.maximum(0., down(LEAF * raw_lo.max(axis=2)))
        upper = safe_product(LEAF, raw_hi.max(axis=2))
    else:
        lower, upper = mass_lo, mass_hi
    lower_floor = necessary_reads(lower, mass_lo, positive_sum_bounds(hi)[1], history)
    initial = positive_sum_bounds(lo[:, index.members.size:])[0]
    order = chosen_order(upper, mass_lo, initial)
    unseen = suffix_mass(upper[:, order], 1, upper=True)
    slack, floor = reduction_slack(history+1, len(order), 1)
    retained = widen_positive(np.c_[initial, mass_lo[:, order]].cumsum(axis=1), slack, floor)[0].T
    first = int(np.flatnonzero(np.all(safe_product(39., unseen) <= retained, axis=1))[0])
    return {"necessary_keys": lower_floor, "sufficient_keys": history-(len(order)-first)*LEAF,
            "head_log10_kappa": kappa(upper, lo, hi, index.members.size)}


def stable_kappa(ell, sizes, interval, indexed, den_shift, lower):
    """Offline log10 envelope inflation with separate shifts for numerator and Z."""
    tail_hi = interval[1][:, indexed:]
    pivot = np.maximum(ell.max(axis=1), tail_hi.max(axis=1))
    finite = np.isfinite(pivot)
    valid_pivot = np.where(finite, pivot, 0.)
    a = np.minimum(0., up(ell-valid_pivot[:, None]))
    b = np.minimum(0., up(tail_hi-valid_pivot[:, None]))
    region_mass = positive_sum_bounds(safe_product(sizes, exp_bounds(a,a)[1]))[1]
    upper = up(region_mass + positive_sum_bounds(exp_bounds(b,b)[1])[1])
    with np.errstate(invalid="ignore", divide="ignore"):
        logs = ((valid_pivot-den_shift) + np.log(upper) - np.log(lower)) / np.log(10.)
    return [float(x) if ok and np.isfinite(x) else None for x,ok in zip(logs,finite)]


def serve_tree(tree, query, keys, values, interval, caps, use_profile):
    """Run one adaptive query; inspect other tree cuts afterwards for diagnostics."""
    indexed = tree.base.members.size
    tail = np.arange(indexed, len(keys))
    log_upper, columns, residuals = tree.logmean_upper(query, keys[:indexed], use_profile, mixture)
    root_max = log_upper[:, tree.roots].max(axis=1)
    tail_max = interval[1][:, tail].max(axis=1)
    # Keep the local pair numerically visible even when a coarse root ball is
    # enormous. An overflowing upper mass stays infinite until that node splits.
    shift = np.maximum(tail_max, np.minimum(root_max-500., up(tail_max+300.)))
    cuts = {"roots": tree.roots}
    cuts.update({str(size): tree.cut(size) for size in (32, 128, 512, 2048)})
    den_shift = interval[1].max(axis=1)
    total_lower = positive_sum_bounds(shifted_weights(interval, den_shift)[0])[0]
    kappas = {name: stable_kappa(log_upper[:, nodes], tree.sizes[nodes], interval, indexed,
                                den_shift, total_lower)
              for name, nodes in cuts.items()}
    empty = (None, np.empty(0,dtype=int), tail, len(tree.roots), None, None, columns,
             residuals, kappas, False)
    if not np.all(np.isfinite(shift)):
        return empty
    arg = up(log_upper - shift[:, None])
    upper = safe_product(tree.sizes, exp_bounds(arg,arg)[1])
    weight = shifted_weights(interval, shift)
    raw_lo = positive_sum_bounds(weight[0][:, tree.base.members])[0]
    raw_hi = positive_sum_bounds(weight[1][:, tree.base.members])[1]
    if np.any(upper[:, :len(tree.base.center)] < raw_lo):
        raise ArithmeticError("tree leaf bounds fall below directed exact leaf mass")
    ambiguous = int(np.count_nonzero(upper[:, :len(tree.base.center)] < raw_hi))
    total_hi = positive_sum_bounds(weight[1])[1]
    cost = tree.any_order_cost(upper, raw_lo, total_hi)
    floor = floor_from_cost(cost, len(keys)-1)
    held = positive_sum_bounds(weight[0][:, tail])[0]

    def accept(opened, unseen):
        ids = tree.base.members[np.asarray(opened, dtype=int)].ravel()
        return output_bounds_by_head(np.r_[ids, tail], weight, values, *caps[:2], unseen)

    selected, visits, result = traverse(tree, upper, raw_lo, held, accept)
    used = tree.base.members[np.asarray(selected, dtype=int)].ravel()
    return result, used, np.r_[used,tail], visits, floor, ambiguous, columns, residuals, kappas, True


def staged_retrieval(index, query, keys, values, interval, caps, slot, warm_mass, radial=False,
                     center_return=False):
    """Open a predicted high-mass set before reading geometry of the remaining leaves.

    Each head looks up eight anchors in its public four-slot calibration bank.
    One absolute log-mean column per head proposes regions. Only cold regions
    then need centers, radii, and extra calibration profile columns. The final
    log-mass upper uses convexity of log-mean-exp and an outward residual ball.
    """
    heads, d = query.shape
    indexed = index.members.size
    tail = np.arange(indexed,len(keys))
    bank = index.library.reshape(heads,-1,d)
    slots = np.arange(bank.shape[1])[slot%4::4]
    selected = []
    first_ids = []
    for h,q in enumerate(query):
        lib = bank[h,slots]
        first = int(np.einsum("ad,ad->a",lib-q,lib-q).argmin())
        idx, coeff, rad = mixture(q,lib)
        first_ids.append(int(h*bank.shape[1]+slots[first]))
        selected.append((h*bank.shape[1]+slots[idx],coeff,rad))
    index.materialize_absolute(first_ids,keys[:indexed])
    coarse = np.asarray([index.absolute_profiles[i] for i in first_ids])
    warm_shift = np.maximum(coarse.max(axis=1),interval[1][:,tail].max(axis=1))
    # A proposal can use ordinary arithmetic. Its errors only change the raw
    # set opened before any certified stopping decision.
    with np.errstate(invalid="ignore"):
        prediction = LEAF*np.exp(np.minimum(0.,coarse-warm_shift[:,None]))
        local = np.exp(np.minimum(0.,interval[0][:,tail]-warm_shift[:,None])).sum(axis=1)
    prediction = np.nan_to_num(prediction)
    local = np.nan_to_num(local)
    total = prediction.sum(axis=1)+local
    priority = (prediction/np.maximum(total[:,None],np.finfo(np.float64).tiny)).max(axis=0)
    order = np.argsort(-priority,kind="stable")
    heads_met = np.c_[local,prediction[:,order]].cumsum(axis=1) >= warm_mass*total[:,None]
    passing = np.flatnonzero(np.all(heads_met,axis=0))
    nwarm = int(passing[0]) if len(passing) else len(order)
    warm,cold = order[:nwarm],order[nwarm:]
    initial_ids = np.r_[index.members[warm].ravel(),tail]
    center, radius = index.center[cold],index.radius[cold]
    qc = scores(query,center)[1] if len(cold) else np.empty((heads,0))
    scale = _inverse_sqrt_bounds(d)[1]
    bounds = up(qc+safe_product(safe_product(norm_bounds(query)[1][:,None],radius),scale))
    extra = 0
    radial_fields = set()
    residuals = []
    for h,(idx,coeff,rad) in enumerate(selected):
        extra += len(set(map(int,idx))-{first_ids[h]})
        qnorm = np.linalg.norm(query[h])
        residuals.append(float(rad/qnorm) if qnorm else 0.)
        if not len(cold):
            continue
        index.materialize_absolute(idx,keys[:indexed])
        anchors = index.library[idx]
        means = np.asarray([index.absolute_profiles[int(i)][cold] for i in idx])
        center_lo = scores(anchors,center)[0]
        centered = up(means-center_lo)
        alone_dev = safe_product(safe_product(distance_upper(anchors,query[h])[:,None],radius),scale)
        alone = up(up(qc[h]+centered)+alone_dev).min(axis=0)
        # For exact dyadic coefficients, Holder gives F(sum lambda*a) <=
        # sum lambda*F(a). All floating products and sums widen outwards.
        if np.all(np.isfinite(centered)):
            logmix = sum_bounds(up(coeff[:,None]*centered).T)[1]
            mix = up(up(qc[h]+logmix)+safe_product(safe_product(rad,radius),scale))
            alone = np.minimum(alone,mix)
        if radial:
            at_t = []
            for a in idx:
                entry,fields = index.radial_bound(int(a),float(safe_product(rad,scale)),
                                                  keys[:indexed],cold)
                at_t.append(entry)
                radial_fields.update(f for f in fields if f[1] != 0)
            corrected = up(np.asarray(at_t)-center_lo)
            if np.all(np.isfinite(corrected)):
                mix = up(qc[h]+sum_bounds(up(coeff[:,None]*corrected).T)[1])
                alone = np.minimum(alone,mix)
        bounds[h] = np.minimum(bounds[h],alone)
    exact_max = interval[1][:,initial_ids].max(axis=1)
    shift = (np.maximum(exact_max,np.minimum(bounds.max(axis=1)-500.,up(exact_max+300.)))
             if len(cold) else exact_max)
    weight = shifted_weights(interval,shift)
    arg = up(bounds-shift[:,None])
    upper = safe_product(LEAF,exp_bounds(arg,arg)[1])
    mass_lo = positive_sum_bounds(weight[0][:,index.members[cold]])[0]
    mass_hi = positive_sum_bounds(weight[1][:,index.members[cold]])[1]
    if np.any(upper<mass_lo):
        raise ArithmeticError("a staged profile is below an observed raw leaf mass")
    ambiguous = int(np.count_nonzero(upper<mass_hi))
    initial = positive_sum_bounds(weight[0][:,initial_ids])[0]
    zhi = positive_sum_bounds(weight[1])[1]
    unseen_multiplier = 19 if center_return else 39
    required = (necessary_reads(upper, mass_lo, zhi, len(keys)-1, unseen_multiplier)
                if len(cold) else len(keys)-1)
    probe = chosen_order(upper,mass_lo,initial)
    unseen = suffix_mass(upper[:,probe],1,upper=True)
    slack,floor = reduction_slack(len(keys),len(index.center),1)
    z = widen_positive(np.c_[initial,mass_lo[:,probe]].cumsum(axis=1),slack,floor)[0].T
    cuts = np.flatnonzero(np.all(safe_product(unseen_multiplier, unseen) <= z, axis=1))
    result = None
    used = index.members[warm].ravel()
    kept = np.r_[used,tail]
    for c in cuts:
        used = index.members[np.r_[warm,cold[probe[:c]]]].ravel()
        kept = np.r_[used,tail]
        result = output_bounds_by_head(kept, weight, values, *caps[:2], unseen[c], center=center_return)
        if result is not None:
            break
    # Inflation after the proposed raw leaves and the incomplete tail are read.
    den = positive_sum_bounds(weight[0])[0]
    numerator = up(positive_sum_bounds(upper)[1]+positive_sum_bounds(weight[1][:,initial_ids])[1])
    with np.errstate(divide="ignore",invalid="ignore"):
        logs = np.log10(up(numerator/den))
    stats = {"coarse_profile_bytes":4*heads*len(index.center),
             "extra_profile_bytes":4*(extra+len(radial_fields))*len(cold),
             "coarse_columns":heads,"extra_columns":extra,
             "radial_knot_columns":len(radial_fields),
             "warm_leaves":len(warm),"rich_leaves":len(cold),"library_bytes":heads*len(slots)*d*2,
             "head_log10_kappa_after_warm": [float(x) if np.isfinite(x) else None for x in logs]}
    return result,used,kept,required,ambiguous,residuals,stats


def directed_missing_bounds(query, keys, observed, limits, multiplier, weights):
    if not np.all(np.isfinite(limits) & (0. <= limits)):
        raise ArithmeticError("missed-mass bounds must be finite and nonnegative")
    if observed.all():
        return np.zeros(len(query))
    # Positive softmax weights put positive mass on a nonempty omitted set.
    if np.any(limits == 0.):
        raise ArithmeticError("invalid missed-mass bound for a nonempty omitted set")
    # The archived reference uses 100 fractional bits. If its upper endpoint
    # straddles a head's limit, refine once. Allow for one quantum per token
    # and 64 significant bits at the smallest positive binary64 limit.
    refined_bits = max(160, len(keys).bit_length() + 64 - int(np.frexp(limits.min())[1]))
    dots = None
    for bits in (100, refined_bits):
        if weights is None:
            if dots is None:
                dots = _integer_dots(query, keys)
            weights = _mass_integers(dots, keys.shape[1], bits)
        low, high = weights
        missing = high[:, ~observed].sum(axis=1)
        retained = low[:, observed].sum(axis=1)
        if np.all((0 <= missing) & (0 < retained) & (multiplier * missing <= retained)):
            upper = np.array([_fraction_float(int(u), int(u + z), True) for u, z in zip(missing, retained)])
            if np.all(np.isfinite(upper) & (0. <= upper) & (upper <= limits)):
                return upper
        weights = None
    raise ArithmeticError(
        f"directed missed-mass audit could not verify each head's bound and policy cap at {refined_bits} bits")


def served(query, keys, values, index, score_interval, caps, dense, audit_mass, *,
           profile, chronological, reference, tree=None, warm_mass=None, slot=0, reference_weights=None,
           radial=False, center_return=False):
    if center_return and (not radial or warm_mass is None or tree is not None):
        raise ValueError("the center-return comparison uses the staged radial index")
    history, width = len(keys)-1, keys.shape[1]
    indexed, leaves = index.members.size, len(index.center)
    stored_regions = leaves if tree is None else len(tree.center)
    visited = leaves
    library_bytes = len(index.library)*width*2 if profile else 0
    profile_capacity = len(index.library)*stored_regions*4 if profile else 0
    if radial:
        profile_capacity *= len(RADIAL_KNOTS)
    read_columns = 0
    residuals = []
    geometry = (envelope(index, query, keys[:indexed], score_interval[1][:, indexed:],
                         profile=profile) if leaves and tree is None and warm_mass is None else None)
    result = None
    log_k = [None]*len(query)
    floor = None
    ambiguous_enclosures = None
    frontier_kappas = {}
    staged_stats = {}
    ref_order = np.arange(leaves)
    used = np.empty(0, dtype=int)
    usable = geometry is not None
    recovered = False
    if geometry is not None:
        upper, shift, read_columns, residuals = geometry
        weight = shifted_weights(score_interval, shift)
        ref_order, tails, cuts, floor, mass_lo, mass_hi, *_ = evaluate_frontier(
            upper, weight, index, history)
        if np.any(upper < mass_lo):
            raise ArithmeticError("a leaf envelope is below a directed raw-mass lower bound")
        ambiguous_enclosures = int(np.count_nonzero(upper < mass_hi))
        log_k = kappa(upper, *weight, indexed)
        for cut in cuts:
            used = index.members[ref_order[:cut]].ravel()
            kept = np.r_[used, np.arange(indexed, history+1)]
            result = output_bounds_by_head(kept, weight, values, *caps[:2], tails[cut])
            if result is not None:
                break
    elif tree is not None and leaves:
        (result, used, kept, visited, floor, ambiguous_enclosures, read_columns,
         residuals, frontier_kappas, usable) = serve_tree(
            tree, query, keys, values, score_interval, caps, profile)
        log_k = frontier_kappas["roots"]
    elif warm_mass is not None and leaves:
        result,used,kept,floor,ambiguous_enclosures,residuals,staged_stats = staged_retrieval(
            index,query,keys,values,score_interval,caps,slot,warm_mass,radial,center_return)
        usable = True
        log_k = staged_stats["head_log10_kappa_after_warm"]
    if result is None:
        # Read each remaining raw record once. All scored records are resident
        # for this query. The full traversal can enter through chronological K/V.
        used = index.members.ravel()
        kept = np.arange(history+1)
        weight = exp_bounds(*scores_shifted_exact(query, keys))
        result = output_bounds_by_head(kept, weight, values, *caps[:2], np.zeros(len(query)), center=center_return)
        if result is None:
            if reference is None:
                reference = dense_reference_bounds(query, keys, values)
            point = (reference.lower + reference.upper) * 0.5
            residual = reference_error_bounds(point, reference)[1]
            if not np.all(np.isfinite(residual) & (residual >= 0.) & (safe_product(20., residual) <= 1.)):
                raise ArithmeticError("dense reference failed to resolve the output tolerance")
            result = point, np.zeros(len(query)), residual
        recovered = True
    out, certified_missing, certified_error = result
    observed = np.zeros(history+1, dtype=bool)
    observed[kept] = True
    count = len(kept)-1
    omitted = audit_mass[:, ~observed].sum(axis=1)
    error = np.linalg.norm(out-dense, axis=1)
    if caps[2]:
        error = error / caps[2]
    # Ordinary dense logits can lose differences that exact shifting retains.
    # Audit each head before reducing either diagnostic to a group maximum.
    use_directed = recovered or not np.all(
        np.isfinite(error) & (0. <= error) & (error <= certified_error + 1e-12)
        & np.isfinite(omitted) & (0. <= omitted) & (omitted <= certified_missing + 1e-12))
    checks = {}
    if use_directed or reference is not None:
        if reference is None:
            reference = dense_reference_bounds(query, keys, values)
        upper = reference_error_bounds(out, reference)[1]
        if not np.all(np.isfinite(upper) & (0. <= upper) & (upper <= certified_error)):
            raise ArithmeticError("directed dense output audit exceeds its bound")
        checks["independent_directed_output_error_upper"] = float(upper.max())
        if use_directed:
            error = upper
    if use_directed or reference_weights is not None:
        upper = directed_missing_bounds(query, keys, observed, certified_missing,
                                       19 if center_return else 39, reference_weights)
        checks["independent_directed_missing_upper"] = float(upper.max())
        if use_directed:
            omitted = upper
    if floor is not None and count < floor:
        raise ArithmeticError("any-order floor exceeds a witnessed policy")
    direct = recovered and not usable
    # A numerical fallback after an attempted traversal conservatively charges
    # every member offset. With no usable initial envelope the raw scan is direct.
    offsets = 0 if chronological or direct else 2*len(used)
    prof_reads = 4*read_columns*visited
    header = visited * (2*width+4)
    if staged_stats:
        header = staged_stats["rich_leaves"]*(2*width+4)
        library_bytes = staged_stats["library_bytes"]
        prof_reads = staged_stats["coarse_profile_bytes"]+staged_stats["extra_profile_bytes"]
    meta = header + library_bytes + prof_reads + offsets
    item = {
        "historical_keys": count, "indexed_keys_read": len(used),
        "index_regions_read": visited, "exact_regions": len(used)//LEAF,
        "visited_128_token_extents": len(np.unique(kept[kept < history]//128)),
        "header_bytes": header, "library_bytes": library_bytes,
        "profile_column_reads": read_columns, "profile_bytes": prof_reads,
        "offset_bytes": offsets, "raw_key_bytes": count*2*width,
        "key_bytes": meta + count*2*width, "value_bytes": count*2*values.shape[1],
        "value_norm_bytes": 8, "dense_completion": count == history,
        "numerical_fallback": recovered, "actual_missing": float(omitted.max()),
        "certified_missing": float(certified_missing.max()), "actual_output_error": float(error.max()),
        "certified_output_error": float(certified_error.max()), "necessary_keys": floor,
        "ambiguous_leaf_head_enclosures": ambiguous_enclosures,
        "head_log10_kappa": log_k,
        "frontier_head_log10_kappa": frontier_kappas,
        "query_residual_over_norm": residuals,
        "persistent_header_bytes": stored_regions*(2*width+4) + profile_capacity,
        "persistent_map_bytes": 0 if chronological else 2*indexed,
        "staged": staged_stats, **checks,
    }
    return item


def layer_rows(task):
    filename, metadata, library, calibration_positions, options = task
    started = perf_counter()
    queries, all_keys, all_values, positions = load_layer(filename)
    if options.rephase:
        library = phase_templates(library, calibration_positions, int(positions[0]))
    rows = []
    layer = int(filename.stem.split("_")[-1])
    for group in range(all_keys.shape[1]):
        cache = {}
        key_rows = np.ascontiguousarray(all_keys[:, group])
        value_rows = np.ascontiguousarray(all_values[:, group])
        norm_lo, norm_hi = norm_bounds(value_rows)
        norm_observed = np.linalg.norm(value_rows, axis=1)
        dirs = library[group*6:(group+1)*6].reshape(-1, queries.shape[-1])
        for slot, p in enumerate(map(int, positions)):
            indexed = p//CHUNK*CHUNK
            query = queries[slot, group*6:(group+1)*6]
            if indexed not in cache:
                index = Regions.build(key_rows[:indexed], dirs, options.chronological)
                raw_order = index.members.ravel()
                packed_key,packed_value = key_rows[:indexed],value_rows[:indexed]
                if options.repacked:
                    # Seal a new physical BF16 K/V layout; token IDs are implicit
                    # thereafter. Never read keys beyond the completed chunks.
                    def packed(array):
                        ordered = np.asarray(array[raw_order],dtype=np.float32)
                        bits = np.ascontiguousarray((ordered.view(np.uint32)>>16).astype(np.uint16))
                        return expand_bf16(bits)
                    packed_key,packed_value = packed(packed_key),packed(packed_value)
                    index.members = np.arange(indexed).reshape(-1,LEAF)
                tree = RegionTree.build(index) if any(n.startswith("tree_") for n in options.method) else None
                if options.eager_profiles and indexed:
                    if any(n.endswith("profile") for n in options.method):
                        (tree if tree is not None else index).materialize(range(len(dirs)),packed_key)
                    if any(n.startswith(("staged","radial")) for n in options.method):
                        index.materialize_absolute(range(len(dirs)),packed_key)
                    if any(n.startswith("radial") for n in options.method):
                        for a in range(len(dirs)):
                            for j in range(1,len(RADIAL_KNOTS)):
                                index.radial_column(a,j,packed_key)
                cache[indexed] = index,tree,raw_order,packed_key,packed_value
            index,tree,raw_order,packed_key,packed_value = cache[indexed]
            keys,values = key_rows[:p+1],value_rows[:p+1]
            if options.repacked:
                keys = np.concatenate((packed_key,key_rows[indexed:p+1]))
                values = np.concatenate((packed_value,value_rows[indexed:p+1]))
            interval = scores(query, keys)
            logit = (query @ key_rows[:p+1].T) / np.sqrt(keys.shape[1])
            mass = np.exp(logit - logit.max(axis=1, keepdims=True))
            mass /= mass.sum(axis=1, keepdims=True)
            dense = mass @ value_rows[:p+1]
            if options.repacked:
                mass = np.c_[mass[:,raw_order],mass[:,indexed:]]
            # At query time only the historical FP32 norm pair and current V
            # are consulted. The exact empirical peak is used by audits only.
            caps = (max(f32_endpoint(norm_lo[:p].max(), upper=False), norm_lo[p]),
                    max(f32_endpoint(norm_hi[:p].max(), upper=True), norm_hi[p]),
                    float(norm_observed[:p+1].max()))
            reference = (dense_reference_bounds(query, keys, values)
                         if options.directed_layer == layer and slot == group == 0
                         and metadata["id"] == options.directed_prompt else None)
            ref_weights = (_mass_integers(_integer_dots(query,keys),keys.shape[1],100)
                           if reference is not None else None)
            methods = {}
            for name in options.method:
                warm_method = name.removesuffix("_center")
                methods[name] = served(query, keys, values, index, interval, caps, dense, mass,
                                       profile=name.endswith("profile") or name.startswith(("staged","radial")),
                                       chronological=options.chronological or options.repacked, reference=reference,
                                       tree=tree if name.startswith("tree_") else None, slot=p-int(positions[0]),
                                       warm_mass=float(warm_method[6:])/100. if name.startswith(("staged","radial")) else None,
                                       reference_weights=ref_weights,radial=name.startswith("radial"),
                                       center_return=name.endswith("_center"))
            diagnostics = {}
            if len(index.members):
                weight = shifted_weights(interval, interval[1].max(axis=1))
                raw_lo, raw_hi = (w[:, index.members] for w in weight)
                mass_lo = positive_sum_bounds(raw_lo)[0]
                mass_hi = positive_sum_bounds(raw_hi)[1]
                for name, maximum in (("leaf_mass", False), ("leaf_max", True)):
                    diagnostics[name] = oracle(maximum, raw_lo, raw_hi, mass_lo, mass_hi,
                                               *weight, index, p)
            rows.append({"cohort": options.cohort, "workload": metadata["workload"],
                         "prompt": metadata["id"], "layer": layer, "position": p, "group": group,
                         "layout": "chronological" if options.chronological else "spatial",
                         "raw_layout": "sealed-spatial" if options.repacked else "chronological",
                         "anchor_bank": "prefill_rephased" if options.rephase else "as_captured",
                         "history": p, "width": keys.shape[1], "leaves": len(index.members),
                         "tail_keys": p-indexed, "methods": methods, "oracles": diagnostics})
    return rows, perf_counter()-started


def run(args):
    if not args.method:
        args.method = ["ball", "profile"]
    prompts = []
    for p in sorted(args.trace_root.iterdir()):
        if (p / "prompt.json").is_file():
            metadata = json.loads((p / "prompt.json").read_text())
            if (metadata["split"] == args.split and (not args.prompt or p.name in args.prompt)
                    and (not args.workload or metadata["workload"] == args.workload)):
                prompts.append((p, metadata))
    if not prompts:
        raise ValueError("no trace prompts matched the filters")
    layers = sorted({int(f.stem.split("_")[-1]) for p, _ in prompts for f in p.glob("layer_*.npz")
                     if not args.layer or int(f.stem.split("_")[-1]) in args.layer})
    libraries, calibration_positions, cal_prompts = calibration_libraries(args.calibration_root, layers)
    if set(cal_prompts) & {m["id"] for _, m in prompts}:
        raise ValueError("calibration anchors must be disjoint from evaluated prompts")
    tasks = [(p / f"layer_{l:02}.npz", m, libraries[l], calibration_positions, args)
             for p, m in prompts for l in layers]
    with args.output.open("w") as out, ThreadPoolExecutor(max_workers=args.workers) as pool:
        for (rows, seconds), (path, meta, _, _, _) in zip(pool.map(layer_rows, tasks), tasks):
            for row in rows:
                print(json.dumps(row, allow_nan=False), file=out)
            out.flush()
            print(f"{meta['id']} {path.stem} {seconds:.2f}s", flush=True)


def distribution(x):
    finite = np.sort([v for v in x if v is not None and np.isfinite(v)])
    if len(finite) == 0:
        return {"finite": 0}
    return {"finite": len(finite), "min": float(finite[0]), "p50": float(np.median(finite)),
            "p95": float(finite[ceil(.95*len(finite))-1]), "max": float(finite[-1])}


def summarize(args):
    strata = {}
    seen = set()
    for path in args.rows:
        with path.open() as f:
            for line in f:
                r = json.loads(line)
                identity = tuple(r[k] for k in ("cohort","prompt","layer","position","group"))
                if identity in seen:
                    raise ValueError(f"duplicate group {identity}")
                seen.add(identity)
                strata.setdefault((r["cohort"],r["workload"]), []).append(r)
    report = {"chunk": CHUNK, "leaf": LEAF, "mass_cap": "1/40", "output_tolerance": "1/20",
              "layout": sorted({r.get("layout","spatial") for rows in strata.values() for r in rows}),
              "raw_layout": sorted({r.get("raw_layout","chronological") for rows in strata.values() for r in rows}),
              "anchor_bank": sorted({r.get("anchor_bank","as_captured") for rows in strata.values() for r in rows}),
              "sampling": "ball and leaf_max bound every individual score; profile and leaf_mass bound regional totals",
              "percentiles": "sample median and nearest-rank p95", "strata": []}
    methods = {name for rows in strata.values() for row in rows for name in row["methods"]}
    if any(name.endswith("_center") for name in methods):
        del report["mass_cap"]
        report["mass_cap_by_method"] = {name: "1/20" if name.endswith("_center") else "1/40"
                                        for name in sorted(methods)}
        report["oracle_mass_cap"] = "1/40"
    for (cohort, workload), rows in sorted(strata.items()):
        n = np.asarray([r["history"] for r in rows])
        raw = np.asarray([2*r["width"]*r["history"] for r in rows])
        summary = {"cohort": cohort, "workload": workload, "groups": len(rows),
                   "prompts": sorted({r["prompt"] for r in rows}), "methods": {}, "oracles": {}}
        groups_by_prompt = {p:np.flatnonzero([r["prompt"]==p for r in rows]) for p in summary["prompts"]}
        bootstrap = np.random.default_rng(20261130).integers(0,len(groups_by_prompt),
                                                 size=(2000,len(groups_by_prompt)))
        index_sets = list(groups_by_prompt.values())
        for name in rows[0]["methods"]:
            items = [r["methods"][name] for r in rows]
            def field(name):
                return np.asarray([i[name] for i in items])
            def proportions(name, denom):
                return distribution([a/b if a is not None else None for a,b in zip(field(name),denom)])
            summary["methods"][name] = {
                "key_bytes_over_dense": proportions("key_bytes",raw),
                "spatially_repacked_keys_over_dense": distribution((field("key_bytes")-field("offset_bytes"))/raw),
                "raw_keys_over_history": proportions("historical_keys",n),
                "necessary_keys_over_history": proportions("necessary_keys",n),
                "paired_extra_raw_fraction_over_any_order_floor": distribution([
                    (i["historical_keys"]-i["necessary_keys"])/r["history"]
                    if i["necessary_keys"] is not None else None for i,r in zip(items,rows)]),
                "value_bytes_over_dense_keys": proportions("value_bytes",raw),
                "per_group_header_bytes": distribution(field("header_bytes")),
                "per_group_region_headers_read": distribution(field("index_regions_read")),
                "per_group_profile_bytes": distribution(field("profile_bytes")),
                "per_group_library_bytes": distribution(field("library_bytes")),
                "per_group_offset_bytes": distribution(field("offset_bytes")),
                "per_group_extents": distribution(field("visited_128_token_extents")),
                "actual_missing": distribution(field("actual_missing")),
                "certified_missing": distribution(field("certified_missing")),
                "actual_output_error": distribution(field("actual_output_error")),
                "certified_output_error": distribution(field("certified_output_error")),
                "head_log10_kappa": distribution([x for i in items for x in i["head_log10_kappa"]]),
                "head_kappa_at_most": {str(k): int(sum(x is not None and x <= np.log10(k)
                    for i in items for x in i["head_log10_kappa"])) for k in (2,5,10,100)},
                "worst_head_log10_kappa": distribution([max(i["head_log10_kappa"]) if
                    None not in i["head_log10_kappa"] else None for i in items]),
                "head_residual_over_norm": distribution([x for i in items for x in i["query_residual_over_norm"]]),
                "key_wins": int(np.count_nonzero(field("key_bytes") < raw)),
                "dense_completions": int(field("dense_completion").sum()),
                "numerical_fallbacks": int(field("numerical_fallback").sum()),
                "ambiguous_leaf_head_enclosures": int(sum(x for x in field("ambiguous_leaf_head_enclosures") if x is not None)),
                "fully_unopened_regions": int(sum(r["leaves"]-i["exact_regions"] for r,i in zip(rows,items))),
                "total_regions": int(sum(r["leaves"] for r in rows)),
                "pooled_raw_keys": int(field("historical_keys").sum()),
                "pooled_necessary_keys": int(sum(x for x in field("necessary_keys") if x is not None)),
                "pooled_history": int(n.sum()),
                "directed_output_error_upper": distribution([i.get("independent_directed_output_error_upper") for i in items]),
                "directed_missing_upper": distribution([i.get("independent_directed_missing_upper") for i in items]),
            }
            if len(index_sets)>=2:
                ratios = field("key_bytes")/raw
                draws = []
                for sample in bootstrap:
                    vals = np.concatenate([ratios[index_sets[j]] for j in sample])
                    rank = ceil(.95*len(vals))-1
                    draws.append(np.partition(vals,rank)[rank])
                summary["methods"][name]["prompt_cluster_p95_95pct"] = np.quantile(draws,[.025,.975]).tolist()
            if not name.startswith("tree_"):
                floors = []
                for i,r,full in zip(items,rows,raw):
                    f = i["necessary_keys"]
                    if f is None:
                        continue
                    fixed = i["header_bytes"]+i["profile_bytes"]+i["library_bytes"]
                    offset = (0 if r.get("layout")=="chronological" or r.get("raw_layout")=="sealed-spatial"
                              else 2*(f-r["tail_keys"]))
                    floors.append((fixed+2*r["width"]*f+offset)/full)
                summary["methods"][name]["fixed_headers_plus_any_order_key_floor"] = distribution(floors)
            fronts = items[0].get("frontier_head_log10_kappa", {})
            if items[0].get("staged"):
                summary["methods"][name]["staged"] = {
                    key: distribution([i["staged"][key] for i in items])
                    for key in ("warm_leaves","rich_leaves","coarse_profile_bytes","extra_profile_bytes")}
            if fronts:
                summary["methods"][name]["frontier_head_log10_kappa"] = {
                    cut: distribution([h for i in items for h in i["frontier_head_log10_kappa"][cut]])
                    for cut in fronts}
        for name in rows[0]["oracles"]:
            items = [r["oracles"][name] for r in rows]
            summary["oracles"][name] = {
                key: distribution([i[key]/r["history"] for i,r in zip(items,rows)])
                for key in ("necessary_keys", "sufficient_keys")
            }
            summary["oracles"][name]["head_log10_kappa"] = distribution(
                [x for i in items for x in i["head_log10_kappa"]])
            summary["oracles"][name]["paired_feasible_minus_necessary"] = distribution([
                (i["sufficient_keys"]-i["necessary_keys"])/r["history"] for i,r in zip(items,rows)])
        report["strata"].append(summary)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


def audit_build(args):
    q,k,_,p = load_layer(args.trace_root/args.prompt/f"layer_{args.layer:02}.npz")
    banks, positions, calibration_ids = calibration_libraries(args.calibration_root,[args.layer])
    if args.prompt in calibration_ids:
        raise ValueError("an evaluation build must use disjoint calibration prompts")
    bank = banks[args.layer]
    if args.rephase:
        bank = phase_templates(bank,positions,int(p[0]))
    bank = bank[6*args.group:6*(args.group+1)].reshape(-1,q.shape[-1])
    history = int(p[-1])
    keys = k[:history,args.group]
    indexed = history//CHUNK*CHUNK
    start = perf_counter()
    base = Regions.build(keys[:indexed],bank)
    flat_geometry_seconds = perf_counter()-start
    tree = RegionTree.build(base)
    geometry_seconds = perf_counter()-start
    if args.absolute:
        tree.materialize_absolute(range(len(bank)),keys[:indexed])
        columns_by_id = tree.absolute_profiles
    else:
        tree.materialize(range(len(bank)),keys[:indexed])
        columns_by_id = tree.profiles
    eager_seconds = perf_counter()-start
    start = perf_counter()
    stream = AppendOnlyForest(CHUNK,LEAF,bank,Regions.build,absolute=args.absolute)
    for key in keys:
        stream.append(key)
    append_seconds = perf_counter()-start
    if len(stream.headers) != len(tree.center) or len(stream.tail) != history-indexed:
        raise AssertionError("the append-only forest has the wrong cover")
    digest = hashlib.sha256()
    for level,(offset,count) in enumerate(tree.levels):
        size = LEAF*2**level
        for j in range(count):
            node = offset+j
            columns = [columns_by_id[i][node] for i in range(len(bank))]
            stored = packed_header(tree.center[node],tree.radius[node],columns)
            if stream.headers[j*size,size] != stored:
                raise AssertionError(f"first mismatched streamed header at {(j*size,size)}")
            digest.update(stored)
    offsets = (base.members % CHUNK).astype("<u2").tobytes()
    if b"".join(stream.offsets) != offsets:
        raise AssertionError("streamed member offsets differ from the batch index")
    digest.update(offsets)
    if [tree.sizes[r] for r in tree.roots] != sorted(stream.roots):
        raise AssertionError("root coverage differs")
    result = {"prompt":args.prompt,"layer":args.layer,"group":args.group,"history":history,
              "calibration_prompts":calibration_ids,"rephased":args.rephase,
              "profile_frame":"absolute" if args.absolute else "centered",
              "indexed":indexed,"exact_tail":len(stream.tail),"roots":sorted(stream.roots),
              "eager_columns":len(bank),"flat_records":len(base.center),"tree_records":len(tree.center),
              "checked_headers":len(stream.headers),"checked_member_offsets":indexed,
              "frozen_bank_bytes":bank.size*2,"bytes_per_header":2*keys.shape[1]+4+4*len(bank),
              "flat_packed_index_bytes":len(base.center)*(2*keys.shape[1]+4+4*len(bank))+len(offsets),
              "tree_packed_index_bytes":sum(map(len,stream.headers.values()))+len(offsets),
              "chunk_root_carries":stream.carries,"max_carries_on_one_append":stream.max_carries,
              "packed_tree_and_offsets_sha256":digest.hexdigest(),
              "seconds":{"batch_flat_geometry":flat_geometry_seconds,"batch_tree_geometry":geometry_seconds,
                         "batch_tree_all_profiles":eager_seconds,"stream_all_profiles":append_seconds}}
    if args.radial:
        def radial_fields(regions, raw_keys):
            return np.asarray([regions.radial_column(a, j, raw_keys)
                               for a in range(len(bank)) for j in range(len(RADIAL_KNOTS))]).T

        all_fields = radial_fields(base, keys[:indexed])
        radial_digest = hashlib.sha256()
        started = perf_counter()
        for offset in range(0, indexed, CHUNK):
            chunk_keys = keys[offset:offset+CHUNK]
            chunk = Regions.build(chunk_keys, bank)
            chunk_columns = radial_fields(chunk, chunk_keys)
            for row in range(len(chunk.center)):
                leaf = offset//LEAF + row
                header = packed_header(chunk.center[row], chunk.radius[row], chunk_columns[row])
                if header != packed_header(base.center[leaf], base.radius[leaf], all_fields[leaf]):
                    raise AssertionError(f"radial batch and sealed headers differ at leaf {leaf}")
                radial_digest.update(header)
        radial_digest.update(offsets)
        header_bytes = 2*keys.shape[1] + 4 + 4*len(bank)*len(RADIAL_KNOTS)
        result["radial_leaves"] = {
            "profiles_per_header": len(bank)*len(RADIAL_KNOTS),
            "bytes_per_header": header_bytes,
            "checked_headers": len(base.center),
            "packed_flat_index_bytes": header_bytes*len(base.center)+len(offsets),
            "packed_flat_headers_and_offsets_sha256": radial_digest.hexdigest(),
            "sealed_chunks_with_byte_comparison_seconds": perf_counter()-started,
        }
    args.output.write_text(json.dumps(result,indent=2)+"\n")


def self_test(_args):
    # The value is exactly BF16. The scaled numerator underflows, and a
    # zero result would have normalized error one. Exact shifting recovers it.
    tiny_value = np.array([[2.**-100]])
    tiny_weight = np.array([[2.**-1000]])
    kept, unseen = np.array([0]), np.zeros(1)
    cap = float(tiny_value[0, 0])
    if output_check(kept, (tiny_weight, tiny_weight), tiny_value, cap, cap, unseen) is not None:
        raise AssertionError("an underflowed normalization must reject the regional output")
    unit_weight = np.ones_like(tiny_weight)
    recovered = output_check(kept, (unit_weight, unit_weight), tiny_value, cap, cap, unseen)
    if recovered is None or not np.array_equal(recovered[0], tiny_value) or not 0. <= recovered[2] <= .05:
        raise AssertionError("exact score shifting must recover the one-value output")

    rng = np.random.default_rng(330731)
    width, heads = 8, 6
    bank = round_bf16(rng.normal(size=(heads*8,width)))
    bank[0] = 0.
    cases = []
    for n,kind in ((CHUNK-1,"raw_tail"),(CHUNK,"uniform"),(2*CHUNK,"separated"),
                   (2*CHUNK+17,"shared")):
        keys = np.zeros((n+1,width))
        keys[:,0] = -16.
        query = np.zeros((heads,width))
        query[:,0] = 16.
        if kind == "uniform":
            query[:] = 0.
        if kind == "separated":
            keys[-1,0] = 16.
        if kind == "shared":
            keys[::2,0] = 16.
            query[3:,0] *= -1
        values = round_bf16(rng.normal(size=(n+1,width)))
        if kind == "uniform":
            values[:] = 0.
        interval = scores(query,keys)
        raw = query@keys.T/np.sqrt(width)
        mass = np.exp(raw-raw.max(axis=1,keepdims=True))
        mass /= mass.sum(axis=1,keepdims=True)
        dense = mass@values
        lo,hi = norm_bounds(values)
        caps = lo.max(), hi.max(), np.linalg.norm(values,axis=1).max()
        base = Regions.build(keys[:n//CHUNK*CHUNK],bank)
        tree = RegionTree.build(base)
        for method,model,warm in (("flat",None,None),("tree",tree,None),
                                  ("staged",None,.97),("radial",None,.97)):
            item = served(query,keys,values,base,interval,caps,dense,mass,profile=True,
                          chronological=False,reference=None,tree=model,warm_mass=warm,
                          radial=method=="radial")
            if kind == "raw_tail" and item["historical_keys"] != n:
                raise AssertionError("an unsealed suffix must be read")
            if kind == "uniform" and 40*(item["historical_keys"]+1)<39*(n+1):
                raise AssertionError("uniform mass lower bound")
            if kind == "separated" and (item["historical_keys"] or (
                    method == "tree" and item["index_regions_read"] != 1)):
                raise AssertionError("a separated local anchor should certify from a root")
            if kind == "shared" and item["historical_keys"] < .94*n:
                raise AssertionError("opposing heads require a joint leaf union")
            cases.append((kind,method,item["historical_keys"]))
    for _ in range(40):
        masses = rng.integers(1,12,size=(3,7))
        envelope = masses+rng.integers(0,5,size=(3,7))
        total = masses.sum(axis=1) + rng.integers(200,1000,size=3)
        history = 7*LEAF+3
        for multiplier in (19, 39):
            smallest = history
            for mask in range(1<<7):
                omit = [j for j in range(7) if mask & (1<<j)]
                if np.all(multiplier*envelope[:,omit].sum(axis=1)+masses[:,omit].sum(axis=1)<=total):
                    smallest = min(smallest,history-len(omit)*LEAF)
            lower = necessary_reads(envelope, masses, total, history, multiplier)
            if lower > smallest:
                raise AssertionError("mixture lower bound exceeds an exact exhaustive optimum")
    print(json.dumps({"denominator_underflow_fixture": True,
                      "synthetic_cases":cases,"exhaustive_floor_fixtures":40, "floor_multipliers":[19, 39]}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run_parser = commands.add_parser("run")
    run_parser.add_argument("trace_root", type=Path)
    run_parser.add_argument("calibration_root", type=Path)
    run_parser.add_argument("output", type=Path)
    run_parser.add_argument("--cohort", required=True)
    run_parser.add_argument("--method", choices=("ball","profile","tree_ball","tree_profile",
                                                 "staged90","staged97","radial97","radial97_center",
                                                 "radial90_center"), action="append")
    run_parser.add_argument("--split", default="evaluation")
    run_parser.add_argument("--prompt", action="append")
    run_parser.add_argument("--layer", type=int, action="append")
    run_parser.add_argument("--workload")
    run_parser.add_argument("--workers", type=int, default=1)
    run_parser.add_argument("--chronological", action="store_true")
    run_parser.add_argument("--repacked", action="store_true",
                            help="move sealed BF16 K and V records into spatial leaf order")
    run_parser.add_argument("--rephase", action="store_true",
                            help="freeze calibration directions relative to the known prefill length")
    run_parser.add_argument("--eager-profiles", action="store_true")
    run_parser.add_argument("--directed-prompt")
    run_parser.add_argument("--directed-layer", type=int)
    run_parser.set_defaults(function=run)
    sum_parser = commands.add_parser("summarize")
    sum_parser.add_argument("output", type=Path)
    sum_parser.add_argument("rows", type=Path, nargs="+")
    sum_parser.set_defaults(function=summarize)
    builds = commands.add_parser("audit-build")
    builds.add_argument("trace_root",type=Path)
    builds.add_argument("calibration_root",type=Path)
    builds.add_argument("prompt")
    builds.add_argument("layer",type=int)
    builds.add_argument("group",type=int)
    builds.add_argument("output",type=Path)
    builds.add_argument("--rephase",action="store_true")
    builds.add_argument("--absolute",action="store_true",help="audit the staged policy's absolute log means")
    builds.add_argument("--radial",action="store_true",help="also check every five-knot leaf profile")
    builds.set_defaults(function=audit_build)
    checks = commands.add_parser("self-test")
    checks.set_defaults(function=self_test)
    args = parser.parse_args()
    args.function(args)


if __name__ == "__main__":
    main()
