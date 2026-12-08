"""Finite query-cover lower bounds and score-width checks on immutable native pools."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

RANKS = (1, 2, 4, 8, 16, 32, 64)
WIDTH = math.log(2)
MAX_QUERIES = 64
NTEST_KEYS = 1024


def decode(array):
    return (array.astype("<u4") << 16).view("<f4").astype(float)


def nearest(values, percentage):
    return sorted(values)[(len(values)*percentage+99)//100 - 1]


def load(panel, captures):
    manifest = json.loads(panel.read_bytes())
    for case in manifest["prompts"]:
        for filename, digest in case["layer_file_sha256"].items():
            source = captures / case["id"] / filename
            assert sha256(source.read_bytes()).hexdigest() == digest
            with np.load(source) as tape:
                pos = tape["query_positions"][:MAX_QUERIES]
                assert pos.tolist() == case["query_positions"][:MAX_QUERIES]
                # All queried offsets see these before their earliest query.
                pool = ((int(pos[0])+1-64)//128)*128
                positions = np.linspace(0, pool-1, NTEST_KEYS, dtype=int)
                yield (case["id"], case["workload"], int(Path(filename).stem[6:]),
                       decode(tape["q"][:MAX_QUERIES]), decode(tape["k"][positions]), positions)


def fit(panel, captures):
    heads = defaultdict(list)
    key_rows = defaultdict(list)
    for _, _, layer, q, k, _ in load(panel, captures):
        for h in range(q.shape[1]):
            heads[(layer,h)].append(q[:,h])
        for g in range(k.shape[1]):
            key_rows[(layer,g)].append(k[:,g])
    metrics = {}
    for id_, choices in key_rows.items():
        keys = np.concatenate(choices)
        centered = keys - keys.mean(axis=0)
        cov = centered.T @ centered / len(keys)
        e, basis = np.linalg.eigh(cov)
        sigma = np.sqrt(np.maximum(e, e.max()*1.e-8))
        metrics[id_] = ((basis*sigma) @ basis.T, (basis/sigma) @ basis.T)
    fitters = {}
    for id_, blocks in heads.items():
        layer,h = id_
        q = np.concatenate(blocks)
        mean = q.mean(axis=0)
        transform, inverse = metrics[(layer,h//6)]
        scope = {}
        for name, left, right in (("query_PCA",np.eye(q.shape[1]),np.eye(q.shape[1])),
                                  ("score_PCA",transform,inverse)):
            _,_,basis = np.linalg.svd((q-mean) @ left, full_matrices=False)
            scope[name] = (mean,left,right,basis)
        fitters[id_] = scope
    return fitters


def packing(scores):
    """Greedy packing in the score-span seminorm of a fixed key subset."""
    chain = [0]
    clearance = math.inf
    for index in range(1,len(scores)):
        difference = scores[chain] - scores[index]
        distances = np.ptp(difference, axis=1)
        smallest = float(distances.min())
        if smallest > 2*WIDTH + 1.e-8:
            chain.append(index)
            clearance = min(smallest,clearance)
    return chain, clearance if math.isfinite(clearance) else None


def necessary_ranks(scores):
    """Necessary affine ranks from the minimum Frobenius residual energy."""
    n, samples = scores.shape
    centered = scores - scores.mean(axis=1,keepdims=True)
    centered -= centered.mean(axis=0,keepdims=True)
    singular = np.linalg.svd(centered,compute_uv=False)
    tail = np.r_[np.square(singular)[::-1].cumsum()[::-1],0.]
    return {f"{mult}ln2":int(np.flatnonzero(tail <= n*samples*(mult*WIDTH)**2/4)[0])
            for mult in (1, 2, 3)}


def projected_widths(q, k, rule):
    mean, left, right, directions = rule
    source = (q-mean) @ left
    coordinates = source @ directions.T
    scaled = math.sqrt(q.shape[1])
    out = []
    for rank in RANKS:
        residual = (source-coordinates[:,:rank] @ directions[:rank]) @ right
        # Taking extrema of only a fixed key subset understates the required
        # width of this residual on the complete pool.
        out.append(np.ptp(residual @ k.T / scaled,axis=1).tolist())
    return out


def run(train, train_capture, test, test_capture):
    fitters = fit(train,train_capture)
    rows = []
    for name,workload,layer,q,k,positions in load(test,test_capture):
        group_count = k.shape[1]
        dim = math.sqrt(k.shape[-1])
        for h in range(q.shape[1]):
            keys = k[:,h//6]
            logits = q[:,h] @ keys.T / dim
            chain, clearance = packing(logits)
            row = dict(prompt=name, workload=workload, layer=layer, head=h, group=h//6,
                       packing_indices=chain, minimum_packing_separation=clearance,
                       q_count=len(q), group_count=group_count,
                       necessary_affine_ranks=necessary_ranks(logits))
            row["projected_widths"] = {name:projected_widths(q[:,h],keys,rule)
                                      for name,rule in fitters[(layer,h)].items()}
            rows.append(row)
    return rows


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["layer"],row["workload"])].append(row)
    summary = {}
    for (layer,workload), scored in sorted(groups.items()):
        counts = [len(row["packing_indices"]) for row in scored]
        width = {}
        for name in scored[0]["projected_widths"]:
            trials = []
            for i,rank in enumerate(RANKS):
                values = sum((row["projected_widths"][name][i] for row in scored),[])
                trials.append(dict(rank=rank, p95_lower_width=nearest(values,95),
                                   fraction_below_log_two=sum(x <= WIDTH for x in values)/len(values)))
            width[name] = trials
        rank_bounds = {}
        for name in scored[0]["necessary_affine_ranks"]:
            values = [row["necessary_affine_ranks"][name] for row in scored]
            rank_bounds[name] = [min(values), nearest(values,50), nearest(values,95), max(values)]
        summary[f"{layer}/{workload}"] = dict(physical_heads=len(scored), queries_per_head=sorted(set(r["q_count"] for r in scored)),
                  packing_min_median_p95_max=[min(counts),nearest(counts,50),nearest(counts,95),max(counts)],
                  necessary_rank_min_median_p95_max=rank_bounds,projections=width)
    return summary


def main():
    cli = ArgumentParser(description=__doc__)
    for name in ("calibration_manifest","calibration_bf16","evaluation_manifest","evaluation_bf16","output"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    rows = run(args.calibration_manifest,args.calibration_bf16,args.evaluation_manifest,args.evaluation_bf16)
    receipt = dict(ranks=RANKS, certificate_width=WIDTH, key_witness_positions=NTEST_KEYS,
                   calibration_manifest_sha256=sha256(args.calibration_manifest.read_bytes()).hexdigest(),
                   evaluation_manifest_sha256=sha256(args.evaluation_manifest.read_bytes()).hexdigest(),
                   source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(), summary=summarize(rows), rows=rows)
    print(json.dumps(receipt["summary"],indent=2),flush=True)
    args.output.write_text(json.dumps(receipt,separators=(",",":"),sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
