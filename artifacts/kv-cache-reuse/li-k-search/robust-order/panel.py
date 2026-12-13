"""Generate the predeclared panels, price actual backing addresses, and audit the words."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from storage import BF_UNIT, DIMENSION, GRAIN, Meter, SOURCE_ROW, Writer, bf_units
from reader import MAX_TUBE_WIDTH, query
from chain import dense
from chain_replay import as_words, fixture, independent_matrix, queries
from observe import audit
from prefix_compare import adaptive_query, price, seal_checkpoints

SIZES = [4096, 16384, 65536]
HERE = Path(__file__).resolve().parent


def values_for(n):
    rng = np.random.default_rng(61001)
    values = np.uint16(0x3e80) | (rng.integers(0, 2, size=(n, DIMENSION), dtype=np.uint16) << 15)
    rank = np.arange(n)
    values[:, 0] = np.where(rank < n // 2, 0xc000, 0x4000)
    values[:, 1] = np.where(rank % 19 < 8, 0, 0x3f80)
    for j, ix in enumerate([n // 7, n // 3, 2*n // 3, n-3]):
        values[ix, 2 + j] = 0xc280 if j % 2 else 0x4280
    return values


def noisy(n):
    rng = np.random.default_rng(41041)
    base = 0x3c80 + 512*np.arange(n, dtype=np.int64)//n
    rows = np.empty(n, dtype=SOURCE_ROW)
    rows["key"][:, 0] = base
    offsets = rng.integers(-1, 2, size=(n, DIMENSION - 1), dtype=np.int16)
    for i in range(503, n, 503):
        j = int(rng.integers(0, DIMENSION - 1))
        offsets[i, j] = 16 * (2*int(rng.integers(0, 2)) - 1)
    rows["key"][:, 1:] = base[:, None] + offsets
    rows["key"][:129] = 0x3c80
    rows["key"][np.arange(1, 129), np.arange(128)] += 1
    rows["value"] = values_for(n)
    return rows[np.random.default_rng(52000+n).permutation(n)]


def isotropic(n):
    rng = np.random.default_rng(73001)
    rows = np.empty(n, dtype=SOURCE_ROW)
    words = as_words(rng.integers(-8, 9, size=(n, DIMENSION), dtype=np.int8) / 4)
    words[:129] = 0
    words[np.arange(1, 129), np.arange(128)] = 0x3f80
    rows["key"] = words
    rows["value"] = values_for(n)
    return rows


def heldout():
    rng = np.random.default_rng(80587)
    groups = {}
    for scale in (1, 8, 64):
        group = []
        for _ in range(4):
            signs = 2*rng.integers(0, 2, size=DIMENSION) - 1
            mags = (2+rng.integers(0, 6, size=DIMENSION)) / 4
            words = as_words(scale * signs * mags)
            group.append(tuple(bf_units(w) for w in words))
        groups[f"signed_scale_{scale}"] = group
    return groups


def key_observer(rows):
    keys, ks = independent_matrix(rows["key"])
    order = np.lexsort((keys.sum(axis=1, dtype=object), keys[:, 0]))

    def inspect(q, details):
        qs = min(((abs(v) & -abs(v)).bit_length()-1 for v in q if v), default=0)
        stripped = [v >> qs for v in q]
        safe = (int(np.abs(keys).max()) * sum(abs(v) for v in stripped)).bit_length() < 62
        scores = keys @ np.asarray(stripped, dtype=np.int64 if safe else object)
        best = int(scores.max()) << (ks + qs)
        nominal = scores[order]
        up = int(np.count_nonzero(nominal[1:] > nominal[:-1]))
        down = int(np.count_nonzero(nominal[1:] < nominal[:-1]))
        result = dict(nominal_order_positive_steps=up, nominal_order_negative_steps=down,
                      negative_query_coordinates=sum(v < 0 for v in q))
        if "reference_dot" in details:
            reference, witness = details["reference_dot"], details["witness_lower_dot"]
            assert witness <= best <= reference and reference-witness <= MAX_TUBE_WIDTH
            result["actual_reference_slack_score_approx"] = round(
                (reference-best) / (BF_UNIT**2 * DIMENSION**0.5), 12)
        return result
    return inspect


def index_hash(writer):
    # The public addresses plus their payloads distinguish stable arena layouts.
    h = sha256()
    for base in writer.arena.starts:
        data = writer.arena.extents[base]
        h.update(base.to_bytes(8, "little"))
        h.update(len(data).to_bytes(8, "little"))
        h.update(data)
    return h.hexdigest()


def run_panel(family, n):
    rows = {"cycle": fixture, "noise": noisy, "isotropic": isotropic}[family](n)
    writer = Writer()
    for row in rows:
        writer.append(row)
    inspect = key_observer(rows)
    raw, old_data, old_writer = seal_checkpoints(rows, GRAIN)
    assert raw == bytes(writer.raw)
    groups = heldout()
    if family == "cycle" and n == SIZES[-1]:
        deliberate = queries()
        groups["previous_deliberate"] = [deliberate[name] for name in
                                         ("diffuse", "concentrated", "reverse", "reverse_diffuse")]
    output = {}
    for name, vectors in groups.items():
        group_source, group_index = writer.readers()
        old_source = Meter(lambda a, size: raw[a:a+size])
        old_index = Meter(lambda a, size: old_data[a:a+size])
        dense_baseline = Meter(lambda a, size: raw[a:a+size])
        individuals = []
        for q in vectors:
            source, index = Meter(group_source.get), Meter(group_index.get)
            words, details = query(source, index, writer.handle, q)
            cold = price(source, index)
            observation = audit(rows, q, words) | inspect(q, details)
            source, index = Meter(old_source.get), Meter(old_index.get)
            prev, decision = adaptive_query(source, index, q)
            previous = price(source, index) | decision
            previous["output_FP32_sha256"] = sha256(prev.tobytes()).hexdigest()
            # On a failed previous gate the actual comparator has just run dense on
            # the matching prefix. Its one full-source acquisition is also the baseline.
            if decision["branch"] == "dense":
                assert source.paid() == len(raw)
                dense_baseline.get(0, len(raw))
                dense_output = prev
            else:
                dense_output = dense(dense_baseline, n, q)
            individuals.append(dict(reader=details, cold=cold, dense_observer=observation,
                                    previous=previous,
                                    dense_output_FP32_sha256=sha256(dense_output.tobytes()).hexdigest()))
        output[name] = dict(individual_heads=individuals, new_four_head_shared=price(group_source, group_index),
                            previous_four_head_shared=price(old_source, old_index),
                            dense_four_head_shared_KV_B=dense_baseline.paid(),
                            supplied_queries_B=4*DIMENSION*2, emitted_outputs_B=4*DIMENSION*4)
    return dict(family=family, rows=n, source_sha256=sha256(raw).hexdigest(),
                index_with_addresses_sha256=index_hash(writer), writer=writer.receipt(),
                previous_single_seal=old_writer, previous_index_sha256=sha256(old_data).hexdigest(), groups=output)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=["cycle", "noise", "isotropic"])
    parser.add_argument("rows", type=int, choices=SIZES)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run_panel(args.family, args.rows)
    report = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
