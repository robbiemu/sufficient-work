"""Independently replay one routed calibration and all local and weighted scores.

python check_mixture.py ROOT bf16 audit-bf16.json
python check_mixture.py ROOT fp8 audit-fp8.json

Run on a single CPU core with the private first-panel files and frozen census.
The separate timing and gate check uses the archived scores directly.
"""

import argparse
import gzip
import json
import math
import os
from hashlib import sha256
from pathlib import Path

os.environ.update(
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    BLIS_NUM_THREADS="1",
    CUDA_VISIBLE_DEVICES="",
)

import numpy as np

from check_banks import D, TOL, arrays, digest, encode, energy, require, validate
from check_banks import signs as signs512
from check_outputs import DOMAINS, INVERSE, PLAIN, SEEDS, forward, reconstruct, signs
from heldout_check import random_masks

HERE = Path(__file__).resolve().parent
N = 48 * 12
DOMAIN = 144 * 12
TABLES = ("walsh", "mixed")
ARMS = ("plain", "selected", "single")


def read(path):
    return json.loads(path.read_text())


def layout(root, capture):
    manifest = read(root / "parents.json")
    require(
        digest(root / "inputs.npy") == manifest["inputs_sha256"] == capture["inputs_sha256"],
        "parent inputs",
    )
    windows = np.load(root / "inputs.npy", allow_pickle=False)
    require(windows.shape == (480, 60) and windows.dtype == np.int64, "window geometry")
    order = [(s, d) for s, n in (("cal", 16), ("test", 144)) for d in DOMAINS for _ in range(n)]
    parents, spans = set(), set()
    for rec, win, cell in zip(manifest["parents"], windows, order, strict=True):
        require((rec["split"], rec["domain"]) == cell, "split or domain")
        require(sha256(win).hexdigest() == rec["input_sha256"], "window identity")
        chunks = {win[j : j + 16].tobytes() for j in range(45)}
        require(rec["normalized"] not in parents and spans.isdisjoint(chunks), "parent overlap")
        parents.add(rec["normalized"])
        spans.update(chunks)
    return digest(root / "parents.json")


def inputs(root, kind, fit, test):
    import torch

    from check_routed import bf16, fp8, routing

    meta = root / "capture/capture.json"
    capture = read(meta)
    require(fit["kind"] == kind and fit["capture"] == digest(meta), "weight arm or prefix")
    parent_hash = layout(root / "data", capture)
    router, pair, down = bf16(root, capture)
    hidden, ids, normalized = routing(root / "capture", capture, router)
    require(normalized, "expected normalized top-eight scores")
    coef = np.load(root / "capture/scores.npy", allow_pickle=False).reshape(ids.shape)
    matrix = fp8(root / "fp8") if kind == "fp8" else None

    def weight(e):
        return (matrix(e, "down") if matrix else down[e].float()).numpy()

    receipts = [root / f"expert{first}.json" for first in range(0, 256, 32)]
    require(fit["census"] == {p.name: digest(p) for p in receipts}, "census receipts")
    batches = [read(p) for p in receipts]
    table_info = batches[0]["tables"]
    require(all(b["tables"] == table_info for b in batches), "census tables")
    runs = [r for b in batches for r in b["runs"]]
    require([r["expert"] for r in runs] == list(range(256)), "expert coverage")
    x = np.empty((*ids.shape, D), np.float32)
    weights = sha256()
    counts = np.zeros((256, 4), dtype=int)
    for e, run in enumerate(runs):
        flat = np.flatnonzero(ids == e)
        tokens = flat // 8
        cuts = tokens.searchsorted([N, N + DOMAIN, N + 2 * DOMAIN])
        counts[e] = [len(v) for v in np.split(tokens, cuts)]
        require(counts[e].tolist() == run["token_counts"], (e, "route counts"))
        require(sha256(tokens).hexdigest() == run["positions"], (e, "positions"))
        if matrix:
            g, u = matrix(e, "gate"), matrix(e, "up")
        else:
            g, u = pair[e].float().split(D)
        w = weight(e)
        weights.update(w)
        for part, positions in zip(("bank", "later"), np.split(flat, cuts[:1])):
            h = hidden[positions // 8]
            z = (torch.nn.functional.silu(h @ g.T) * (h @ u.T)).numpy()
            x.reshape(-1, D)[positions] = z
            block = np.vstack((z, w)) if part == "bank" else z
            require(sha256(block).hexdigest() == run[kind][part], (e, part))
    require(weights.hexdigest() == fit["weights"], "down weights")
    require(counts.sum(0).tolist() == [4608, 13824, 13824, 13824], "route totals")
    for sl, stamp in ((slice(N), fit["cal"]), (slice(N, None), test["eval"])):
        for name, a in (("x", x), ("index", ids), ("scores", coef)):
            require(sha256(a[sl]).hexdigest() == stamp[name], name)

    tables = {}
    supplied = arrays(np.ones(D))
    for name in TABLES:
        require(test["w4"][name]["table"] == table_info[name], "scored table")
        h = validate(supplied[name], table_info[name])
        selected = {}
        for e, run in enumerate(runs):
            final = run[kind]["tests"][name]["attempts"][-1]
            require(final["failures"] == 0, (e, name, "frozen certificate"))
            s = final["mask"]
            if s is not None:
                require(len(s) == D and set(s) == {"+", "-"}, "repair mask")
                selected[e] = signs512(s)
        tables[name] = h, selected
    detail = dict(
        parents=parent_hash,
        routes=counts.sum(0).tolist(),
        zero_count_cells=(counts == 0).sum(0).tolist(),
        normalized_routing=normalized,
        changed={name: sorted(s) for name, (_, s) in tables.items()},
    )
    return (x, ids, coef), weight, tables, detail


def dyadic(groups):
    """Rebuild block spectra densely and compare XOR shifts by paired differences."""
    rows = groups.astype(float)
    norms = np.sqrt(energy(rows))
    rows *= (math.sqrt(2 * math.log(2 * rows.size)) / np.where(norms == 0, 1, norms))[:, None]
    product = np.cosh(rows).prod(1)
    s = np.ones(128)
    h = np.sign(INVERSE)
    margins = []
    # Width-one children have no shift bit and leave the product unchanged.
    for width in (2, 4, 8, 16, 32, 64):
        for start in range(0, 128, 2 * width):
            left = slice(start, start + width)
            right = slice(start + width, start + 2 * width)
            a, b = [np.cosh((rows[:, k] * s[k]) @ h[:width, :width]) for k in (left, right)]
            outside = product / a.mean(1) / b.mean(1)
            shift = 0
            for depth in range(width.bit_length() - 1):
                n = 1 << depth
                x = a.reshape(len(a), n, 2, -1).mean(3)
                y = b.reshape(len(b), n, 2, -1).mean(3)[:, np.arange(n) ^ shift]
                # Even minus odd equals the product of the two half-differences.
                diff = (x[:, :, 0] - x[:, :, 1]) * (y[:, :, 0] - y[:, :, 1])
                gap = outside @ diff.sum(1)
                total = outside @ (x.sum(2) * y.sum(2)).sum(1)
                margins.append(float(abs(gap) / total))
                shift = 2 * shift + int(gap > 0)
            s[right] *= h[shift, :width]
            product = outside * (a * b[:, np.arange(width) ^ shift]).mean(1)
    mask = "".join("+" if v > 0 else "-" for v in s)
    return mask, dict(bits_checked=len(margins), min_relative_score_gap=min(margins))


def crests(groups, masks):
    """Compare all group peaks to the exact integer bound using Python integers."""
    limit = math.ceil(2 * math.log(2 * groups.size))
    fails = dict.fromkeys(masks, 0)
    to_int = np.frompyfunc(int, 1, 1)
    for i in range(0, len(groups), 512):
        rows = to_int(np.ldexp(groups[i : i + 512].astype(float), 149))
        bound = limit * (rows * rows).sum(1)
        for m in fails:
            peak = abs(forward(rows * signs(m))).max(1)
            fails[m] += int((peak * peak > bound).sum())
    return limit, fails


def coded(v, s, h):
    rotated = ((v * s) @ h.T) / math.sqrt(D)
    nonzero = np.any(rotated, axis=1)
    if nonzero.all():
        return encode(rotated)
    rotated[nonzero] = encode(rotated[nonzero])
    return rotated


def project(data, weight, masks, tables=None):
    """Project decoded inputs explicitly. Sum by reverse expert ID before subtracting."""
    x, ids, coef = data
    keys = ["reference", *masks]
    if tables:
        keys.extend((k, arm) for k in tables for arm in ARMS)
        single = signs512("".join(list(random_masks(SEEDS[0]))[1:5]))
    sums = {k: np.zeros((len(x), 2048)) for k in keys}
    local = {k: np.zeros((256, 3)) for k in keys}
    for e in reversed(range(256)):
        pos = np.flatnonzero(ids == e)
        if not len(pos):
            continue
        tokens = pos // 8
        cuts = tokens.searchsorted([DOMAIN, 2 * DOMAIN])
        c = coef.ravel()[pos, None].astype(float)
        a = x.reshape(-1, D)[pos].astype(float)
        w = weight(e).astype(float)
        ref = a @ w.T

        def add(key, output):
            np.add.at(sums[key], tokens, c * output)
            if tables is not None:
                values = energy(output if key == "reference" else output - ref)
                local[key][e] = [math.fsum(v) for v in np.split(values, cuts)]

        add("reference", ref)
        for m in masks:
            add(m, reconstruct(a, m) @ w.T)
        if tables:
            for k, (h, selected) in tables.items():

                def joint(s):
                    return coded(a, s, h) @ coded(w, s, h).T

                plain = joint(1)
                add((k, "plain"), plain)
                add((k, "selected"), joint(selected[e]) if e in selected else plain)
                add((k, "single"), joint(single))
        if tables and e % 32 == 0:
            print("Replayed held-out experts down to", e, flush=True)
    for k in keys[1:]:
        sums[k] -= sums["reference"]
    return {k: dict(tokens=energy(v), local=local[k]) for k, v in sums.items()}


def discrepancy(actual, recorded, key):
    a, b = np.asarray(actual), np.asarray(recorded)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), key)
    require((a >= 0).all() and (b >= 0).all() and np.array_equal(a == 0, b == 0), key)
    worst = float((abs(a - b) / np.where(b == 0, 1, b)).max())
    require(worst <= TOL, (key, worst))
    return worst


def calibration(data, weight, bank):
    groups = data[0].reshape(-1, 128)
    require(groups.shape == (18432, 128), "calibration geometry")
    deterministic, decisions = dyadic(groups)
    labels = dict(plain=PLAIN, dyadic=deterministic)
    draws = {seed: list(random_masks(seed)) for seed in SEEDS}
    runs = bank["pilots"] + bank["plain"]
    for trial in bank["trials"].values():
        runs.extend(trial)
    candidates = set()
    for r in runs:
        if r["arm"] == "search":
            expected = draws[r["seed"]][: r["draws"] + 1]
        else:
            expected = [labels[r["arm"]]]
        require(r["candidates"] == expected, "candidate masks")
        candidates.update(expected)
    scores = {}
    masks = sorted(candidates)
    for i in range(0, len(masks), 32):
        batch = masks[i : i + 32]
        result = project(data, weight, batch)
        scores.update({m: math.fsum(result[m]["tokens"]) for m in batch})
    worst = 0.0
    for r in runs:
        actual = [scores[m] for m in r["candidates"]]
        worst = max(worst, discrepancy(actual, r["scores"], "candidate SSE"))
        j = actual.index(min(actual))
        require(r["winner"] == j and r["mask"] == r["candidates"][j], "winner")
    limit, fails = crests(groups, {r["mask"] for r in runs})
    for r in runs:
        require(r["group_count"] == len(groups) and r["crest_limit"] == limit, "crest bound")
        require(r["crest_pass"] is (fails[r["mask"]] == 0), "crest decision")
    for n in bank["brackets"]:
        for r in bank["trials"][str(n)]:
            if r["arm"] == "search":
                labels[f"{n}/{r['seed']}"] = r["mask"]
    return labels, dict(
        dyadic=decisions,
        runs=len(runs),
        scores_checked=sum(len(r["scores"]) for r in runs),
        distinct_candidates=len(scores),
        max_relative_sse_difference=worst,
        crest_limit=limit,
        crest_groups_per_mask=len(groups),
        distinct_winners=len(fails),
        failed_crest_groups=sum(fails.values()),
    )


def evaluation(data, weight, tables, labels, test):
    require(test["labels"] == labels and set(test["a4"]) == set(labels.values()), "A4 coverage")
    require(set(test["w4"]) == set(TABLES), "W4A4 tables")
    archived = {"reference": test["reference"], **test["a4"]}
    for name, obj in test["w4"].items():
        require(set(obj["arms"]) == set(ARMS), "W4A4 arms")
        archived.update({(name, arm): row for arm, row in obj["arms"].items()})
    worst = dict(tokens=0.0, local=0.0)
    masks = sorted(set(labels.values()))
    checked = set()
    for i in range(0, len(masks), 4):
        replay = project(data, weight, masks[i : i + 4], tables if i == 0 else {})
        for key, actual in replay.items():
            for metric in worst:
                delta = discrepancy(actual[metric], archived[key][metric], (key, metric))
                worst[metric] = max(worst[metric], delta)
            checked.add(key)
    require(checked == archived.keys(), "projection coverage")
    return dict(
        distinct_a4_masks=len(masks),
        w4_arms=len(TABLES) * len(ARMS),
        weighted_token_scores=len(checked) * len(data[0]),
        unweighted_expert_domain_scores=len(checked) * 256 * 3,
        max_relative_difference=worst,
    )


def main():
    import torch

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("kind", choices=("bf16", "fp8"))
    p.add_argument("output", type=Path)
    args = p.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    frozen = args.root / f"moe-{args.kind}.json"
    archive = args.root / f"moe-{args.kind}.jsonl.gz"
    fit = read(frozen)
    with gzip.open(archive, "rt") as stream:
        test = json.load(stream)
    require(test["fit"] == digest(frozen), "fit binding")
    require({"mixture.py", "mixture_fit.py", "mixture.md", "plan.md"} <= fit["sources"].keys(), "pins")
    for name, pin in fit["sources"].items():
        base = HERE.parents[1] / "scripts" if name.startswith("replay_hadamard_") else HERE
        require(digest(base / name) == pin, name)
    with torch.inference_mode():
        data, weight, tables, detail = inputs(args.root, args.kind, fit, test)
        print("Checked inputs", args.kind, flush=True)
        labels, cal = calibration(tuple(a[:N] for a in data), weight, fit["bank"])
        print("Checked calibration", cal, flush=True)
        result = evaluation(tuple(a[N:] for a in data), weight, tables, labels, test)
    helpers = ("check_routed.py", "check_banks.py", "check_outputs.py", "heldout_check.py")
    report = dict(
        checker=digest(Path(__file__)),
        helpers={k: digest(HERE / k) for k in helpers},
        torch=torch.__version__,
        numpy=np.__version__,
        kind=args.kind,
        fit=test["fit"],
        scores=digest(archive),
        relative_tolerance=TOL,
        inputs=detail,
        calibration=cal,
        evaluation=result,
    )
    with args.output.open("x") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")
    print("Checked scores", result)


if __name__ == "__main__":
    main()
