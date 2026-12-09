#!/usr/bin/env python3
"""Audit the offline terminal address sets from the exact funded chronology."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from exact_slack import prepared, wire, prior, ref, IDENTITY


def outward_weight(caps, pivot_lower):
    exponent = np.minimum(0., prior.up(caps - pivot_lower[:, None]))
    return np.where(exponent < 0., np.minimum(1., prior.exp_bounds(exponent, exponent)[1]), 1.)


def terminal_payment(caps, members, pivot_lower, marks, stops, m):
    coarse, fine = caps
    # A chronological node's cap never increases down a path (the child
    # intersects its page and later drops incompatible membership buckets).
    # Its minimum mark never decreases. If its own test passes for a head
    # through its stopping level, all ancestors must also have passed.
    page_weights = outward_weight(coarse, pivot_lower)
    fine_weights = outward_weight(fine, pivot_lower)
    by_block_min = marks.reshape(-1, wire.LEAF).min(1)
    nblocks = len(by_block_min)
    wt = wire.GRID[stops, None]
    page_weight_by_block = np.repeat(page_weights, wire.PAGE // wire.LEAF, axis=1)
    sample_blocks = np.any(prior.up(page_weight_by_block / by_block_min) >= wt, axis=0)
    cap_by_bucket = np.minimum(np.repeat(page_weight_by_block, 2, axis=1), fine_weights)
    cap_by_row = np.where(members[None, :, 0, :], cap_by_bucket[:, ::2, None], cap_by_bucket[:, 1::2, None])
    proposals = np.any(prior.up(cap_by_row.reshape(len(stops), m) / marks) >= wt, axis=0)

    # Best-first pivot cannot visit a strict sub-winning node before the
    # winning raw row is found. Its ancestor or that row's bucket remains
    # above the final best lower score in the heap up to discovery. After
    # discovery it stops only when every remaining cap is below that score.
    pivot_pages = np.any(coarse >= pivot_lower[:, None], axis=0)
    fine_caps = np.minimum(fine, np.repeat(coarse, 2 * wire.PAGE // wire.LEAF, axis=1))
    pivot_buckets = np.any(fine_caps >= pivot_lower[:, None], axis=0)
    pivot_rows = np.any(pivot_buckets.reshape(nblocks, 2, 1) & members, axis=1).ravel()
    reached_blocks = np.repeat(pivot_pages, wire.PAGE // wire.LEAF) | sample_blocks
    return proposals, pivot_rows, reached_blocks


def coded_payment(plan, purchased, suffix):
    rows = purchased.reshape(-1, wire.PAGE)
    directory = set()
    raw = meta = mantissa = 0
    for page in np.flatnonzero(rows.any(1)):
        directory.update((0, (16 + 8*page)//wire.LINE, (24 + 8*page)//wire.LINE))
        if plan.raw_pages[page]:
            raw += int(rows[page].sum()) * wire.ROW
        else:
            meta += int(plan.bytes_by_page[page])
            ids = np.flatnonzero(rows[page])
            mantissa += wire.LINE * (3 * len(set(ids//8)) + len(set(ids//2)))
    return len(directory) * wire.LINE + mantissa + meta + raw + suffix * wire.ROW


def audit(capture, evidence):
    for j, (writer, q, k, v, source, native, split, directed, seals) in enumerate(prepared(capture)):
        m, n = source["m"], source["n"]
        row = evidence["exact_slack"][j]
        assert row["offset"] == source["offset"]
        seed = ref.seed_for(tuple(source[f] for f in IDENTITY), 0)
        tape = ref.ClockForest(ref.dyadic_roots(m), seed).complete(m)
        assert prior.sha(tape.astype("<f8").tobytes()) == source["replicas"][0]["shared_mark_sha256"]
        lower, upper = prior.scores(q, prior.decode(k))
        pivot_lower = lower.max(axis=1)
        masks = np.frombuffer(writer.buckets, dtype=wire.RECORD)["members"].copy()
        bits = 1 << np.arange(wire.LEAF, dtype=np.uint16)
        membership = ((masks[:, None] & bits) != 0).reshape(-1, 2, wire.LEAF)
        assert np.all(membership.sum(1) == 1)
        top = upper[:, :m].reshape(len(q), -1, wire.PAGE).max(-1)
        leaf = upper[:, :m].reshape(len(q), -1, 1, wire.LEAF)
        local = np.where(membership[None, :], leaf, -np.inf).max(-1).reshape(len(q), -1)
        last_purchased = np.zeros(m, dtype=bool)
        plan = prior.SignedPlan.encode(k[:m])
        previous_index_order = np.zeros(m // wire.LEAF, dtype=bool)
        for r in row["runs"]:
            slack = r["delta_logits"]
            supplied = (prior.up(top + slack), prior.up(local + slack)) if slack else (top, local)
            proposed, pivot, reached = terminal_payment(
                supplied, membership, pivot_lower, tape, np.asarray(r["stops"]), m)
            bought = proposed | pivot
            assert np.all(~last_purchased | bought)
            assert np.all(~previous_index_order | reached)
            last_purchased, previous_index_order = bought, reached
            assert r["tie_reread_B"] == 0
            assert int(proposed.sum()) == r["distinct_proposals"], (source["offset"], slack)
            assert int(pivot.sum()) == r["pivot_rows"], (source["offset"], slack)
            assert prior.sha(bought.tobytes()) == r["paid_key_mask_sha256"], (source["offset"], slack)
            summary_B = wire.LINE * (m//wire.PAGE + 2*int(reached.sum()))
            assert summary_B == r["summary_B"], (source["offset"], slack)
            assert r["raw_K_B"] == summary_B + wire.ROW*(int(bought.sum()) + n - m)
            assert r["signed_reveal_K_B"] == summary_B + coded_payment(plan, bought, n - m)
        print(source["offset"], "matched", len(row["runs"]), "chronological receipts", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    audit(args.capture, json.loads(args.receipt.read_bytes()))


if __name__ == "__main__":
    main()

