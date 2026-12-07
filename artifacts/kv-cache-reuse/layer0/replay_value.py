"""Independent V dictionary, traffic and synthetic score comparison for all pinned calls."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import struct
import numpy as np

from replay_exact import digest, nearest_rank, padded, raw


def open_json(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as file:
        return json.load(file)


def independent_build(v, tokens, case):
    _, first_seen, order = np.unique(v, axis=0, return_index=True, return_inverse=True)
    by_position = first_seen.argsort()
    positions = first_seen[by_position]
    nclasses = len(positions)
    indices = by_position.argsort()[order]
    assert np.array_equal(v[positions][indices], v)
    nb = (nclasses + 255) // 256
    high = indices // 256
    low = indices % 256
    counts = np.bincount(high, minlength=nb)
    assert len(counts) == nb
    high_wire = high.astype("u1").tobytes().ljust(padded(len(high)), b"\0")
    low_wires = [low[high == b].astype("u1").tobytes().ljust(padded(c), b"\0") for b,c in enumerate(counts)]
    directory = struct.pack("<4I",1,len(v),nclasses,nb) + np.array([0, *np.cumsum(counts)], dtype="<u8").tobytes()
    directory = directory.ljust(padded(len(directory)), b"\0")
    bits = v[positions].tobytes()
    assert sha256(bits).hexdigest() == case["dictionary_sha256"]
    assert sha256(high_wire + b"".join(low_wires)).hexdigest() == case["ids_sha256"]
    assert sha256(directory).hexdigest() == case["directory_sha256"]
    assert len(bits) == case["dictionary_write"]
    assert len(directory) == case["directory_write"]
    assert len(high_wire) + sum(map(len,low_wires)) == case["id_write"]
    assert len(tokens) == case["pool"]
    tok_classes = len(np.unique(tokens))
    pair_classes = len(set(zip(map(int,tokens),map(int,indices))))
    assert (tok_classes, pair_classes, nclasses) == (case["tokens"], case["token_value_pairs"], case["classes"])
    assert tok_classes == pair_classes == nclasses
    assert case["token_determines_value"] and case["value_determines_token"]
    assert case["hash_workspace_alloc"] == case["hash_capacity"] * 16
    assert case["hash_slot_reads_logical"] == case["hash_slot_probes"] * 16
    assert case["hash_slot_writes_logical"] == 16 * nclasses
    assert case["hashed_bytes"] == case["raw_v_input"] == 256 * len(v)
    assert case["raw_compare_read"] == 256 * (len(v) - nclasses)
    return counts, indices


def probabilities(z):
    e = np.exp(z - z.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def check_call(keys, val, query, used, pool, group, built, counts, receipt, fmt):
    q = raw(query[6*group:6*(group+1)])
    k = raw(keys[:used, group])
    v = raw(val[:used, group])
    true_logits = np.matmul(q, k.T) / math.sqrt(128)
    true_p = probabilities(true_logits)
    y = true_p @ v
    rms = np.sqrt(true_p @ np.einsum("nd,nd->n",v,v))
    point = np.einsum("hd,nd->hn",q,k,optimize=False) / math.sqrt(128)
    center = np.einsum("hd,d->h",q,k[pool],optimize=False) / math.sqrt(128)
    centered = point - center[:,None]
    grid_scaled = np.rint(centered[:,:pool] * 64)
    clipped = np.clip(grid_scaled, -32768, 32767)
    nclip = np.count_nonzero(clipped != grid_scaled)
    staged = centered.copy()
    staged[:,:pool] = clipped / 64
    delta = true_logits - center[:,None] - staged
    span = np.max(delta, axis=1) - np.min(delta, axis=1)
    errors = {}
    live = receipt["i16"]
    assert (receipt["f64"]["n"], live["n"], receipt["f64"]["pool"], live["pool"]) == (used,used,pool,pool)
    for mode, width in (("i16",2),("f64",8)):
        arm = receipt[mode]
        candidate = staged if width == 2 else centered
        p = probabilities(candidate)
        measured = np.linalg.norm(p @ v - y, axis=1) / rms
        assert np.max(np.abs(measured - np.array(arm["observed"]))) < 1.e-11
        assert np.all(measured <= np.array(arm["pressure"]) + 1.e-12)
        assert not arm["fallback"] and not arm["fallback_extra"]
        assert np.all(np.array(arm["pressure"]) <= .05)
        if width == 2:
            assert arm["max_logit_interval_span"] >= max(span) - 1.e-12
            assert np.all(np.array(arm["pressure"]) >= np.sinh(span * .5) - 1.e-12)
        by_score = 2 * sum(padded(c * 6 * width) for c in counts)
        parts = built["dictionary_write"] + 256 * (used - pool)
        meta = built["id_write"] + built["directory_write"]
        key = fmt + 256 * (used - pool)
        assert arm["key"] == key
        assert arm["exact_values"] == parts
        assert arm["ids_directory"] == meta
        assert arm["spool_write_read"] == by_score
        assert arm["packed_kv_total"] == key + parts + meta + by_score
        assert arm["raw_kv_total"] == used * 256 + parts + meta + by_score
        errors[mode] = [float(max(measured)), float(max(arm["pressure"]))]
    return int(nclip), errors


def main(args):
    frozen = open_json(args.evidence)
    assert frozen["manifest"] == sha256(args.manifest.read_bytes()).hexdigest()
    assert frozen["formats"] == sha256(args.formats.read_bytes()).hexdigest()
    m = open_json(args.manifest)
    fmt = open_json(args.formats)
    packed = {(r["prompt"],r["group"],r["pool"]):r["layouts"]["deflate"]["packed"] for r in fmt["layouts"] if r["layer"]==0}
    construction = {(r["prompt"],r["group"]):r for r in frozen["construction"]}
    calls = {(r["prompt"],r["group"],r["offset"]):r for r in frozen["rows"]}
    assert len(construction) == len(frozen["construction"])
    assert len(calls) == len(frozen["rows"])
    stats = defaultdict(list)
    clipped = 0
    for job in m["prompts"]:
        prompt = job["id"]
        positions = job["query_positions"]
        pool = (positions[0] + 1 - 64) // 128 * 128
        tokens = np.load(args.capture / prompt / "token_ids.npy")
        assert digest(tokens) == job["token_ids_sha256_le_u32"]
        operand = args.capture / prompt / "layer_00.npz"
        assert sha256(operand.read_bytes()).hexdigest() == job["layer_file_sha256"]["layer_00.npz"]
        with np.load(operand) as oracle:
            k, v, q = oracle["k"], oracle["v"], oracle["q"]
        for g in range(2):
            built = construction[prompt,g]
            counts, ids = independent_build(v[:pool,g], tokens[:pool], built)
            for j in m["primary_offsets"]:
                used = positions[j] + 1
                receipt = calls[prompt,g,j]
                count, errors = check_call(k, v, q[j], used, pool, g, built, counts, receipt, packed[prompt,g,pool])
                clipped += count
                for mode in ("i16","f64"):
                    r = receipt[mode]
                    stats[job["workload"],mode].append((r["packed_kv_total"]/(512*used),
                                                       r["raw_kv_total"]/(512*used), *errors[mode]))
        print(prompt, "independent builder, wire and every score checked", flush=True)
    out = {"queries": len(calls), "exact_dictionaries": len(construction), "clipped_logits": clipped,
           "workloads": {"/".join(group): dict(n=len(rows),
                       packed_p95=nearest_rank([r[0] for r in rows]),
                       raw_p95=nearest_rank([r[1] for r in rows]),
                       max_observed=max(r[2] for r in rows),
                       max_bound=max(r[3] for r in rows))
                       for group, rows in stats.items()}}
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("manifest","capture","formats","evidence","out"):
        parser.add_argument(arg,type=Path)
    main(parser.parse_args())
