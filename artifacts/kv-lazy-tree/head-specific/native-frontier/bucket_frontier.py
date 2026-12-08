"""Price independent head bucket proposals at granted first-entry stop levels."""

from collections import defaultdict
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

LINE = 128
KEY_BYTES = 256
BUCKET_HEAD_BYTES = 16
BOX_BYTES = 4 * 128   # Two BF16 endpoints per coordinate.
ROWS_PER_LINE = 32    # Four-byte chronological row IDs.
SIGNED_METHOD = "row/signed/0-1-2-3-7"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as file:
            return json.load(file)
    return json.loads(path.read_bytes())


def decode(words):
    return (words.astype("<u4") << 16).view("<f4").astype(float)


def aligned(size):
    return ((size + LINE - 1) // LINE) * LINE


def probability(log_cutoff):
    return np.exp(np.minimum(0, log_cutoff))


def index_groups(rows):
    keyed = {(row["prompt"], row["layer"], row["group"], row["position"]): row for row in rows}
    assert len(keyed) == len(rows)
    return keyed


def labels_for(scores, width):
    nominal = np.floor(scores / width).astype(np.int64)
    return np.unique(nominal, return_inverse=True)


def grouped_extreme(values, inverse, size, op, initial):
    shape = (size, *values.shape[1:])
    result = np.full(shape, initial)
    op.at(result, inverse, values)
    return result


def box_dot(direction, lo, hi):
    point = np.where(direction >= 0, hi, lo)
    return point @ direction / math.sqrt(point.shape[1])


def expected_line_reads(total_rows, cutoff):
    """Independent uniform row choices over a constant-height Poisson slab."""
    nonzero = total_rows > 0
    total_rows = total_rows[nonzero]
    cutoff = cutoff[nonzero]
    block_count, last = np.divmod(total_rows, ROWS_PER_LINE)
    log_survival = np.log1p(-np.where(cutoff >= .5, 0., cutoff))
    full = np.where(cutoff >= .5, 1., -np.expm1(ROWS_PER_LINE * log_survival))
    trailing = np.where(cutoff >= .5, 1., -np.expm1(last * log_survival))
    return float((block_count * full + (last > 0) * trailing).sum())


def evaluate(rows, tail, reference):
    propensity = []
    work = 0.
    indices = 0.
    summary = 0
    for cutoffs, inverse, counts, meta in rows:
        heavy = cutoffs >= .5
        # Each heavy bucket resolves all marks. A light bucket submits the
        # increasing Poisson slabs only. Independent head streams are overlaid.
        state = np.where(heavy, 1., cutoffs)
        propensity.append(state[inverse])
        work += float((counts * (np.where(heavy, 1. + math.log(2), -np.log1p(-np.where(heavy, 0., cutoffs))))).sum())
        indices += expected_line_reads(counts, cutoffs) * LINE
        summary += aligned(meta * len(cutoffs))
    union = np.max(propensity, axis=0)
    exact = KEY_BYTES * (float(union.sum()) + tail)
    cost = exact + indices + summary
    return dict(raw_expected_pool=float(union.sum()), heavy_union_rows=int((union == 1).sum()),
                proposal_work_bound=work, exact_K_B=exact, index_B=indices,
                headers_B=summary, total_B=cost, margin_B=reference-cost)


def cold_boxes(keys, anchor, width):
    bank = []
    for anchor_scores in anchor:
        codes, labels = labels_for(anchor_scores, width)
        counts = np.bincount(labels)
        starts = np.concatenate(([0], counts.cumsum()[:-1]))
        ordered = keys[np.argsort(labels, kind="stable")]
        lo = np.minimum.reduceat(ordered, starts, axis=0)
        hi = np.maximum.reduceat(ordered, starts, axis=0)
        bank.append((codes, labels, counts, lo, hi))
    return bank


def layouts(q, ref, truth, fields, log_cuts, width):
    granted_live = []
    frozen_oracle = []
    frozen_box = []
    for h, scores in enumerate(truth):
        _, live = labels_for(scores, width)
        # The current-query partition is an oracle. It is unrelated to any
        # index that could have been written at append.
        live_counts = np.bincount(live)
        live_upper = grouped_extreme(scores, live, len(live_counts), np.maximum, -np.inf)
        granted_live.append((probability(live_upper - log_cuts[h]), live, live_counts, BUCKET_HEAD_BYTES))
        codes, labels, counts, lo, hi = fields[h]
        max_score = grouped_extreme(scores, labels, len(counts), np.maximum, -np.inf)
        frozen_oracle.append((probability(max_score - log_cuts[h]), labels, counts, BUCKET_HEAD_BYTES))
        # Keys are already BF16. Here dot endpoints are compared against
        # exact same-call scores numerically. We make no directed-finite claim.
        from_anchor = (codes + 1) * width + box_dot(q[h] - ref[h], lo, hi)
        from_box = box_dot(q[h], lo, hi)
        cap = np.minimum(from_anchor, from_box)
        assert np.all(cap + 1.e-10 >= max_score)
        frozen_box.append((probability(np.maximum(cap, max_score) - log_cuts[h]),
                           labels, counts, BUCKET_HEAD_BYTES + BOX_BYTES))
    return {"granted_current_bands": granted_live, "granted_cold_band_max": frozen_oracle,
            "cold_band_box": frozen_box}


def run(repo, captures, widths, limit):
    artifacts = repo / "artifacts"
    manifest = artifacts / "rekv-engineering/panel/pins/manifest.json"
    signed_path = artifacts / "kv-key-discovery/signed-panel.json.gz"
    stops_path = artifacts / "kv-bridge/stops_first_entry.json.gz"
    signed = read_json(signed_path)
    stops = read_json(stops_path)
    assert signed["sha256"]["manifest"] == stops["manifest_sha256"] == digest(manifest)
    comparator, targets = index_groups(signed["rows"]), index_groups(stops["rows"])
    assert comparator.keys() == targets.keys()
    tape = read_json(manifest)
    calls = []
    for case in tape["prompts"][:limit]:
        for file, expected in case["layer_file_sha256"].items():
            capture = captures / case["id"] / file
            assert digest(capture) == expected
            layer = int(Path(file).stem[6:])
            with np.load(capture) as data:
                positions = data["query_positions"].tolist()
                assert positions == case["query_positions"]
                keys, queries = decode(data["k"]), decode(data["q"])
            scale = math.sqrt(keys.shape[-1])
            for group in range(2):
                all_k = keys[:, group]
                all_q = queries[:, group*6:(group+1)*6]
                anchor_scores = all_q[0] @ all_k.T / scale
                field_cache = {}
                for offset in tape["primary_offsets"]:
                    position = positions[offset]
                    identity = case["id"], layer, group, position
                    compared = comparator[identity]
                    target = targets[identity]["methods"]["first_entry"]
                    n, pool = compared["n"], compared["pool"]
                    assert n == position + 1 and pool == (n - 64) // 128 * 128
                    assert not target["fallback"] and compared["levels"] == target["levels"]
                    scores = all_q[offset] @ all_k[:n].T / scale
                    log_cuts = scores.max(axis=1) - math.log(2) * np.array(target["levels"]) / 4
                    signed_B = compared["methods"][SIGNED_METHOD]["paid_key_bytes"]
                    exact_union = probability(scores[:, :pool] - log_cuts[:, None]).max(axis=0)
                    row = dict(prompt=case["id"], workload=case["workload"], layer=layer, group=group,
                               offset=offset, rows=n, pool=pool, signed_B=signed_B,
                               true_expected_pool=float(exact_union.sum()), actual_sampled=target["sampled_rows"],
                               arms={})
                    for width in widths:
                        if (pool,width) not in field_cache:
                            field_cache[(pool,width)] = cold_boxes(all_k[:pool], anchor_scores[:,:pool], width)
                        alternatives = layouts(all_q[offset], all_q[0], scores[:, :pool],
                                               field_cache[(pool,width)], log_cuts, width)
                        for name, stats in alternatives.items():
                            row["arms"][f"{name}/{width:g}"] = evaluate(stats, n-pool, signed_B)
                    calls.append(row)
    return dict(inputs={p.name: digest(p) for p in (manifest, signed_path, stops_path)},
                source_sha256=digest(Path(__file__)), calls=calls)


def rank(items, numerator, denominator=100):
    return sorted(items)[(numerator * len(items) + denominator - 1) // denominator - 1]


def summary(rows):
    bins = defaultdict(list)
    for row in rows:
        bins["all"].append(row)
        bins[f'{row["workload"]}/{row["layer"]}'].append(row)
    out = {}
    for cell, calls in bins.items():
        table = {}
        for arm in calls[0]["arms"]:
            fractions = [r["arms"][arm]["total_B"]/(KEY_BYTES*r["rows"]) for r in calls]
            primitive = [r["arms"][arm]["raw_expected_pool"]/r["pool"] for r in calls]
            margins = [r["arms"][arm]["margin_B"]/r["pool"] for r in calls]
            table[arm] = dict(calls=len(calls), expected_K_with_index_p95_BF16=rank(fractions, 95),
                              raw_pool_p95=rank(primitive, 95), expected_wins=sum(m>0 for m in margins),
                              signed_margin_p05_B_per_pool_row=rank(margins, 5))
        out[cell] = table
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "captures", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--widths", type=float, nargs="+", default=(.5, 1., 2.))
    parser.add_argument("--limit", type=int, default=8)
    args = parser.parse_args()
    evidence = run(args.repo, args.captures, args.widths, args.limit)
    evidence["summary"] = summary(evidence["calls"])
    args.output.write_text(json.dumps(evidence, indent=2, sort_keys=True)+"\n")
    for cell, table in evidence["summary"].items():
        print(cell, {k: (v["expected_wins"], round(v["expected_K_with_index_p95_BF16"], 3),
                         round(v["signed_margin_p05_B_per_pool_row"], 2)) for k,v in table.items()})


if __name__ == "__main__":
    main()
