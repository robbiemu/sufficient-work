"""Verifier-only exact score gaps for funded row zero and the exact suffix."""
import argparse
import math
from pathlib import Path

import numpy as np

from replay import ORIGINAL, SCHEDULE, digest, imported, json_dump
from compare import load


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "archive", "paid", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    audit_rel = "regional-hull/review/packed/audit_conditional.py"
    audit_path = args.repo / "artifacts/kv-cache-reuse/rolling-pilots" / audit_rel
    assert digest(audit_path) == ORIGINAL[audit_rel]
    audit = imported(audit_path, "audit")
    paid = load(args.paid)
    assert digest(args.archive) == paid["archive_sha256"]
    assert tuple(row["offset"] for row in paid["rows"]) == SCHEDULE
    with np.load(args.archive, allow_pickle=False) as archive:
        keys = archive["k"][:, 0]
        queries = archive["q"][:, :4]
    rows = []
    for row in paid["rows"]:
        offset, visible, pool = row["offset"], row["visible"], row["pool"]
        query_words, key_words = queries[offset], keys[:visible]
        query_scale, key_scale = audit.integer_scale(query_words), audit.integer_scale(key_words)
        query = (audit.decode(query_words)*query_scale).astype(np.int64)
        key = (audit.decode(key_words)*key_scale).astype(np.int64)
        assert 2*128*int(np.max(np.abs(query)))*int(np.max(np.abs(key))) < 2**63
        dots = query@key.T
        eligible = np.r_[0, np.arange(pool, visible)]
        eligible_dots = dots[:, eligible]
        gap = dots.max(axis=1)-eligible_dots.max(axis=1)
        assert np.array_equal(dots.argmax(axis=1), row["pivot"])
        scale = query_scale*key_scale
        rows.append(dict(
            offset=offset, published_pivot=row["pivot"], witness=eligible[eligible_dots.argmax(axis=1)].tolist(),
            exact_gap_numerator=gap.tolist(), denominator_without_sqrt128=scale,
            logit_gap=(gap/(scale*math.sqrt(128))).tolist(),
        ))
    maximum = max(max(row["logit_gap"]) for row in rows)
    json_dump(args.output, dict(
        witness_policy="exact row zero plus visible exact suffix",
        max_logit_gap=maximum, max_normalized_weight_ratio=math.exp(maximum),
        positive_head_count=sum(x>0 for row in rows for x in row["exact_gap_numerator"]),
        total_head_count=4*len(rows), per_query=rows,
    ))


if __name__ == "__main__":
    main()
