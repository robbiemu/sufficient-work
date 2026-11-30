#!/usr/bin/env python3
"""Check a finite-BF16 individual-key access obstruction for regional profiles.

Every weak leaf contains 32 labels. Each label has five signs duplicated in
two coordinate blocks. Every calibration direction sees at most one block.
Swapping either block between any two unread rows preserves every calibrated
one-direction distribution and every individual radius, and can make either
of the two known orthogonal values dominate the query.
"""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, scores, up
from kv_cert_reference import dense_reference_bounds
from kv_region_tree import safe_product, stored_log_average
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_region_index import CHUNK, LEAF, RADIAL_KNOTS, Regions
from replay_kv_region_witness import CHUNKS, WIDTH, digest, metadata


FIRST = np.arange(1, 6)
SECOND = np.arange(6, 11)


def bank_and_labels():
    row = np.arange(192)
    col = np.arange(WIDTH)
    sign = np.where((17*row[:, None]+31*col)%7 < 3, 1., -1.)
    bank = sign/512.
    # These nonzero block coefficients give the finite FP32 encodings a
    # measurable margin above the reduction-order variation near log mean 0.
    bank[:, np.r_[FIRST, SECOND]] = sign[:, np.r_[FIRST, SECOND]]/16.
    bank[WIDTH:] = sign[WIDTH:]/16.
    bank[col, col] = 1.
    see_first = row%2 == 0
    see_first[FIRST] = True
    see_first[SECOND] = False
    bank[np.ix_(see_first, SECOND)] = 0.
    bank[np.ix_(~see_first, FIRST)] = 0.
    if np.any(np.diag(bank[:WIDTH]) != 1.) or np.any(np.abs(bank[:WIDTH]).sum(axis=1) >= 2.):
        raise AssertionError("the leading 128 probes must be strictly diagonally dominant")
    label = np.arange(LEAF)
    bits = (label[:, None] >> np.arange(len(FIRST))) & 1
    return bank, 8.*(1.-2*bits)


def base_chunk(labels):
    tokens = np.arange(CHUNK)
    keys = np.zeros((CHUNK, WIDTH))
    keys[:, 0] = 64.*(tokens//LEAF)
    keys[:, FIRST] = labels[tokens%LEAF]
    keys[:, SECOND] = labels[tokens%LEAF]
    return keys


def changed_rows(keys, tag, i, j, block):
    result = keys.copy()
    rows = tag*LEAF+np.asarray([i, j])
    result[np.ix_(rows, block)] = keys[np.ix_(rows[::-1], block)]
    return result


def projection_fields(regions, bank, keys, leaf):
    """Inputs to the production reductions for every persisted leaf profile."""
    ids = regions.members[leaf]
    span = scores(bank, keys[ids])[1]
    center = scores(bank, regions.center[leaf:leaf+1])[0]
    fields = [span, up(span-center)]
    for knot in range(1, len(RADIAL_KNOTS)):
        scales = np.asarray([regions.knots(a)[knot] for a in range(len(bank))])
        term = safe_product(scales[:, None], regions.member_radii[leaf])
        fields.append(up(span+term))
    return np.stack(fields)


def transposition_check(keys, bank, exhaustive):
    base = Regions.build(keys, bank)
    full_digest = metadata(keys, bank)
    references = {}
    for label in range(CHUNK//LEAF):
        start = label*LEAF
        m = np.flatnonzero(base.members[:, 0] == start)
        if len(m) != 1 or not np.array_equal(base.members[m[0]], start+np.arange(LEAF)):
            raise AssertionError("the production spatial layout must keep each label in stable order")
        references[label] = int(m[0])
    if np.ptp(base.member_radii) != 0.:
        raise AssertionError("every directed member radius must be bit-identical across the chunk")

    swaps = np.asarray(list(combinations(range(LEAF), 2)))
    perms = np.tile(np.arange(LEAF), (len(swaps), 1))
    rows = np.arange(len(swaps))
    perms[rows, swaps[:, 0]] = swaps[:, 1]
    perms[rows, swaps[:, 1]] = swaps[:, 0]
    checked = 0
    if exhaustive:
        base.materialize(range(len(bank)), keys)
        base.materialize_absolute(range(len(bank)), keys)
        for label, leaf in references.items():
            fields = projection_fields(base, bank, keys, leaf)
            expected = stored_log_average(fields)
            packed = np.asarray([[base.absolute_profiles[a][leaf] for a in range(len(bank))],
                                 [base.profiles[a][leaf] for a in range(len(bank))]]
                                + [[base.radial_column(a,knot,keys)[leaf] for a in range(len(bank))]
                                   for knot in range(1,len(RADIAL_KNOTS))])
            if not np.array_equal(packed, expected):
                raise AssertionError(f"the field reduction differs from the canonical headers at tag {label}")
            # Every changed input to any one probe is either unchanged or
            # exactly the same two-row transposition of this scalar sequence.
            for first in range(0, len(perms), 16):
                alternatives = fields[..., perms[first:first+16]]
                # The production score batches use both contiguous and
                # strided final-axis sums. Exercise both FP64 reductions.
                for operand in (alternatives, np.ascontiguousarray(alternatives)):
                    encoded = stored_log_average(operand)
                    if not np.array_equal(encoded, np.broadcast_to(expected[..., None], encoded.shape)):
                        loc = np.argwhere(encoded != expected[..., None])[0]
                        raise AssertionError((label, first, loc.tolist(),
                                              encoded[tuple(loc)], expected[tuple(loc[:2])]))
            checked += 2*len(swaps)*fields.shape[0]*fields.shape[1]

    # Also run the unmodified spatial splitter, all reductions, and the tree
    # builder on both changes at one reproducible row pair in each tag.
    for label in references:
        i, j = swaps[(43*label+17)%len(swaps)]
        for block in (FIRST, SECOND):
            if metadata(changed_rows(keys, label, i, j, block), bank) != full_digest:
                raise AssertionError(f"the complete changed chunk has distinct headers at label {label}")
    return full_digest, checked


def output_checks(keys, directed):
    n = CHUNKS*CHUNK
    query = np.zeros((1, WIDTH))
    query[0, FIRST] = 16.*(2.**np.arange(len(FIRST)))
    query[0, SECOND] = -query[0, FIRST]
    query[0, 11] = 16.
    current = np.zeros(WIDTH)
    current[11] = 12.
    weak_logits = scores(query, keys)
    if np.any(weak_logits[0]>0.) or np.any(weak_logits[1]<0.):
        raise AssertionError("every weak key must have exact zero score")
    # Labels 0 and 1 differ in their least significant sign. Their absolute
    # score gap is the minimum for any distinct pair.
    positive = changed_rows(keys, 0, 0, 1, SECOND)[0]
    negative = changed_rows(keys, 0, 0, 1, FIRST)[0]
    examples = np.stack((keys[0], positive, negative, current))
    interval = scores(query, examples)
    lo, hi = shifted_weights(interval, interval[1].max(axis=1))
    lo, hi = lo[0], hi[0]
    outside = up(up((n-2)*hi[0])+hi[3])
    pair_lo, pair_hi = down(lo[1]+lo[2]), up(hi[1]+hi[2])
    fractional = down(pair_lo/up(outside+pair_lo))
    # Difference has two entries +c and -c, so the infinity separation c is
    # a valid Euclidean lower bound without computing a square root.
    coordinate_gap = down(down(lo[1]-hi[2])/up(outside+pair_hi))
    sqrt_two_lo = down(np.sqrt(2.))
    if up(sqrt_two_lo*sqrt_two_lo) > 2.:
        raise AssertionError("the Euclidean multiplier must be a lower bound")
    separation = down(sqrt_two_lo*coordinate_gap)
    weak_hi = up(n*hi[0])
    weak_fraction = up(weak_hi/down(weak_hi+lo[3]))
    if weak_fraction >= .001 or fractional <= .996 or separation <= 1.4:
        raise AssertionError("the weak and strong cases lost their finite-width margins")
    result = {"weak_local_only_omitted_upper": float(weak_fraction),
              "changed_two_row_mass_lower": float(fractional),
              "two_possible_outputs_l2_separation_lower": float(separation),
              "minimum_changed_score_lower": float(interval[0][0, 1]),
              "maximum_current_score_upper": float(interval[1][0, 3])}
    if directed:
        all_keys = np.vstack((np.tile(keys, (CHUNKS, 1)), current))
        values = np.zeros_like(all_keys)
        values[np.arange(n), np.arange(n)%LEAF] = 1.
        outputs = []
        for block in (FIRST, SECOND):
            all_keys[7*CHUNK:8*CHUNK] = changed_rows(keys, 11, 0, 1, block)
            ref = dense_reference_bounds(query, all_keys, values)
            outputs.append({"lower":ref.lower[0, :2].tolist(), "upper":ref.upper[0, :2].tolist()})
        min_gap = min(outputs[1]["lower"][0]-outputs[0]["upper"][0],
                      outputs[0]["lower"][1]-outputs[1]["upper"][1])
        if min_gap < .996:
            raise AssertionError("the full independent reference did not separate the output vectors")
        result["integer_decimal_output_coordinate_intervals"] = outputs
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--all-transpositions", action="store_true",
                        help="verify all serialized scalar profiles under every within-leaf transposition")
    parser.add_argument("--directed", action="store_true",
                        help="enclose two full-cache outputs independently with integer/Decimal arithmetic")
    args = parser.parse_args()
    bank, labels = bank_and_labels()
    keys = base_chunk(labels)
    fields, checked = transposition_check(keys, bank, args.all_transpositions)
    n = CHUNKS*CHUNK
    leaves = n//LEAF
    report = {"width": WIDTH, "query_heads_with_identical_queries": 6, "historical_keys": n,
              "leaf_size": LEAF, "leaves": leaves, "one_unread_row_allowed_per_leaf": True,
              "necessary_individual_raw_key_reads": leaves*(LEAF-1),
              "necessary_raw_read_fraction": (LEAF-1)/LEAF, "whole_leaf_read_model_keys": n,
              "probe_count": len(bank), "nonzero_coordinates_per_probe": int(np.count_nonzero(bank[0])),
              "bank_sha256_f32": digest(bank, "<f4"), "field_hashes": fields,
              "full_chunk_header_comparisons": 2*CHUNK//LEAF,
              "scalar_profile_transposition_comparisons": checked,
              "covered_full_cache_completions": leaves*LEAF*(LEAF-1),
              "bounds": output_checks(keys, args.directed)}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
