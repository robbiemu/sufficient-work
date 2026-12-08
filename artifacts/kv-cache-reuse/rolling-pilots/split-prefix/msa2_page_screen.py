#!/usr/bin/env python3
"""Price aligned page fetches for the frozen exact GQA sample sets."""

import argparse
import json
import math
from pathlib import Path
from statistics import median

import numpy as np

import progressive_rows as reader


PAGE_ROWS = 16


def row_set(q, k, marks, levels, receipt):
    logits = q @ k.T / math.sqrt(reader.D)
    weights = np.exp(logits[:, :len(marks)] - logits.max(axis=1, keepdims=True))
    first = np.searchsorted(-reader.GRID, -weights / marks)
    heavy = weights >= reader.GRID[levels, None]
    selected = first <= levels[:, None]
    assert np.all(selected[heavy])
    transcript = reader.prior.transcript(np.where(selected, first, len(reader.GRID)), heavy)
    assert transcript == receipt["transcript"]
    return np.flatnonzero(selected.any(axis=0))


def bill(receipt, rows):
    pool = receipt["pool"]
    assert pool % PAGE_ROWS == 0
    assert len(rows) == receipt["sampled_rows"]
    pages = np.unique(rows // PAGE_ROWS)
    counts = np.bincount(rows // PAGE_ROWS, minlength=pool // PAGE_ROWS)[pages]
    row_bytes = len(rows) * reader.ROW
    page_bytes = len(pages) * PAGE_ROWS * reader.ROW
    assert np.count_nonzero(counts) == len(pages) and counts.sum() == len(rows)
    assert row_bytes + receipt["tail"] * reader.ROW == receipt["common_V_B"]
    saving = receipt["signed_K_B"] - receipt["paid_K_B"]
    return {
        "offset": receipt["offset"],
        "pool": pool,
        "sampled_rows": len(rows),
        "pages": len(pages),
        "singleton_pages": int(np.count_nonzero(counts == 1)),
        "row_bytes": row_bytes,
        "page_bytes": page_bytes,
        "overfetch_bytes": page_bytes - row_bytes,
        "split_vs_signed_K_saving_bytes": saving,
        "split_with_pages_vs_signed_with_rows_saving_bytes": saving - (page_bytes - row_bytes),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("paid_receipts", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assert reader.prior.digest(args.archive) == reader.prior.TEST_SHA
    receipts = json.loads(args.paid_receipts.read_bytes())
    with np.load(args.archive, allow_pickle=False) as archive:
        queries = reader.prior.decode(archive["q"][:, :4])
        keys = reader.prior.decode(archive["k"][:, 0])
        positions = archive["query_positions"]
    results = []
    for receipt in receipts:
        offset, pool = receipt["offset"], receipt["pool"]
        n = int(positions[offset]) + 1
        assert n == pool + receipt["tail"]
        seed = reader.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n-1), 0)
        marks = reader.ref.ClockForest(reader.ref.dyadic_roots(pool), seed).complete(pool)
        ids = row_set(queries[offset], keys[:n], marks, np.array(receipt["stops"]), receipt)
        results.append(bill(receipt, ids))
    row_bytes = sum(row["row_bytes"] for row in results)
    page_bytes = sum(row["page_bytes"] for row in results)
    net = [row["split_with_pages_vs_signed_with_rows_saving_bytes"] for row in results]
    report = {
        "archive_sha256": reader.prior.TEST_SHA,
        "paid_receipts_sha256": reader.prior.digest(args.paid_receipts),
        "page_rows": PAGE_ROWS,
        "row_bytes": reader.ROW,
        "calls": len(results),
        "sealed_V_row_bytes": row_bytes,
        "sealed_V_page_bytes": page_bytes,
        "ratio_sealed_page_to_row_bytes": page_bytes / row_bytes,
        "split_pages_wins_against_signed_rows": sum(x > 0 for x in net),
        "aggregate_split_pages_saving_against_signed_rows": sum(net),
        "median_overfetch_bytes": median(row["overfetch_bytes"] for row in results),
        "queries": results,
    }
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
