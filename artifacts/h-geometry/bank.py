"""Frozen synthetic W4A4 experiment in bank-plan.md.

Run --fit [PATH] once, then --check [PATH] to replay and test the frozen
calibration winners. Add --json to --check for every held-out comparison.
"""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import random
from statistics import median
import sys
from time import perf_counter_ns

THREADS = dict(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
os.environ.update(THREADS)
import numpy as np

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
from replay_hadamard_layers import draw_signs
from replay_hadamard_matched_clip import ALPHA, SEEDS, WIDTH
from replay_hadamard_practical import prepared_groups, quantized_groups

PLAN = "5a42d7e3cce6b6fe979a006c2567f60cf88e16c2693c02f67b99c9cc1a067a86"
SEARCH = ["search1", "search2", "search3", "search4"]
ARMS = ["plain", "solve", *SEARCH]
PHASES = ["prepare", "construct", "score", "verify"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sources():
    files = [HERE / "bank-plan.md", HERE / "bank.py"]
    files += [SCRIPTS / f"replay_hadamard_{name}.py"
              for name in ("layers", "matched_clip", "practical", "signs")]
    pins = {p.name: sha256(p.read_bytes()).hexdigest() for p in files}
    require(pins["bank-plan.md"] == PLAN, "changed plan")
    return pins


def signs(rng):
    return np.array([1 - 2*rng.getrandbits(1) for _ in range(WIDTH)], dtype=np.float64)


def activations(triples, rng):
    hidden = signs(random.Random(20261228))
    x = np.empty((len(triples), WIDTH), dtype=np.float64)
    for row, (a, b, c) in zip(x, triples):
        tau = hidden[0]*hidden[a]*hidden[b]*hidden[c]
        row[:] = signs(rng) / (8*WIDTH)
        row[[0, a, b, c]] += (81, 673, -27, 673*tau)
    return x


def calibration():
    triples = []
    for c in range(3, WIDTH):
        a = c & -c
        if a != c:
            triples.append((a, c-a, c))
    rng = random.Random(20261230)
    w = signs(rng) / (1024*WIDTH)
    w[0] += 1
    return triples, activations(triples, rng), w


def solve(x):
    # Read the large coordinates from the numerical rows in increasing c
    # order. Origin and powers of two start at +1 and are never updated.
    active = np.nonzero(abs(x) > 1)[1].reshape(len(x), 4)
    mask = np.ones(WIDTH, dtype=np.int64)
    for row, (_, a, b, c) in zip(x, active):
        mask[c] = mask[a]*mask[b]*(1 if row[c] > 0 else -1)
    return mask


def candidates(arm, seed, x):
    if arm == "solve":
        return [solve(x)]
    masks = [np.ones(WIDTH, dtype=np.int64)]
    if arm in SEARCH:
        rng = np.random.Generator(np.random.PCG64(seed))
        masks.extend(draw_signs(rng, WIDTH) for _ in range(int(arm[-1])))
    return masks


def outputs(bank):
    return np.sum(bank[:-1]*bank[-1], axis=1, dtype=np.float64)


def errors(bank, reference, mask):
    _, groups, peak = prepared_groups(bank, mask)
    q, _ = quantized_groups(groups, peak, ALPHA)
    return (outputs(q[:, 0, :]) - reference)**2


def encode(mask):
    return "".join("+" if s == 1 else "-" for s in mask)


def trial(x, w, arm, seed):
    t0 = perf_counter_ns()
    bank = np.vstack((x, w))
    reference = outputs(bank)
    t1 = perf_counter_ns()
    masks = candidates(arm, seed, bank[:-1])
    t2 = perf_counter_ns()
    scores = [float(errors(bank, reference, m).sum()) for m in masks]
    require(all(map(math.isfinite, scores)), "nonfinite calibration SSE")
    winner = scores.index(min(scores))
    mask = masks[winner]
    t3 = perf_counter_ns()
    verified = float(errors(bank, reference, mask).sum())
    require(verified == scores[winner], "fresh calibration score")
    t4 = perf_counter_ns()
    return dict(arm=arm, seed=seed, candidates=list(map(encode, masks)), scores=scores,
                winner=winner, mask=encode(mask), verified=verified,
                ns=dict(prepare=t1-t0, construct=t2-t1, score=t3-t2, verify=t4-t3, total=t4-t0))


def schedule():
    for i, seed in enumerate(SEEDS):
        shift = i % len(ARMS)
        for arm in ARMS[shift:] + ARMS[:shift]:
            yield arm, seed


def fit(path):
    pins = sources()
    _, x, w = calibration()
    warmup = [trial(x, w, arm, SEEDS[0]) for arm in ARMS]
    trials = [trial(x, w, arm, seed) for arm, seed in schedule()]
    receipt = dict(sources=pins, width=WIDTH, alpha=ALPHA, seeds=SEEDS, threads=THREADS,
                   python=platform.python_version(), numpy=np.__version__, machine=platform.machine(),
                   system=platform.system(), release=platform.release(), warmup=warmup, trials=trials)
    with path.open("x") as f:
        json.dump(receipt, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Frozen", path, sha256(path.read_bytes()).hexdigest())


def replay(receipt, x, w):
    require(receipt["sources"] == sources(), "changed sources")
    require((receipt["width"], receipt["alpha"], receipt["seeds"], receipt["threads"]) ==
            (WIDTH, ALPHA, list(SEEDS), THREADS), "protocol")
    warm = [(a, SEEDS[0]) for a in ARMS]
    for rows, order in [(receipt["warmup"], warm), (receipt["trials"], schedule())]:
        for row, (arm, seed) in zip(rows, order, strict=True):
            expected = trial(x, w, arm, seed)
            for key in ("arm", "seed", "candidates", "winner", "mask"):
                require(row[key] == expected[key], f"changed {key} for {arm}/{seed}")
            for s, t in zip(row["scores"], expected["scores"], strict=True):
                require(math.isclose(s, t, rel_tol=1e-12), "calibration SSE")
            require(row["winner"] == row["scores"].index(min(row["scores"])) and
                    row["verified"] == row["scores"][row["winner"]], "winner verification")
            ns = row["ns"]
            require(all(type(ns[k]) is int and ns[k] > 0 for k in PHASES) and
                    sum(ns[k] for k in PHASES) == ns["total"], "calibration cost")


def costs(rows):
    times = {a: median(r["ns"]["total"] for r in rows if r["arm"] == a) for a in ARMS}
    brackets = [[a, b] for a, b in zip(["plain", *SEARCH], SEARCH)
                if times[a] <= times["solve"] <= times[b]]
    return dict(median_ns=times, brackets=brackets, competitive=times["solve"] <= times["search4"])


def metrics(bank, ref, text):
    mask = np.array([1 if c == "+" else -1 for c in text], dtype=np.int64)
    squared = errors(bank, ref, mask)
    relative = np.sort(squared / ref**2)
    require(np.isfinite(relative).all(), "invalid relative error")
    sse = float(squared.sum())
    return dict(sse=sse, nmse=sse/float((ref**2).sum()),
                p99=float(relative[(99*len(ref)+99)//100 - 1]), maximum=float(relative[-1]),
                above_3pct=int(np.count_nonzero(relative > 0.03)))


def check(path):
    frozen = path.read_bytes()
    receipt = json.loads(frozen)
    cal, x, w = calibration()
    replay(receipt, x, w)
    rows = receipt["trials"]
    selected = {r["arm"] if r["arm"] not in SEARCH else f'{r["arm"]}/{r["seed"]}': r["mask"]
                for r in rows}
    # No held-out triples are constructed until after reading and verifying the freeze.
    seen = set(cal)
    test = [(a, b, a ^ b) for a in range(1, WIDTH) for b in range(a+1, WIDTH)
            if b < (a ^ b) and (a, b, a ^ b) not in seen]
    require(len(seen) == len(cal) == 120 and len(test) == len(set(test)) == 2547 and
            seen.isdisjoint(test) and all(0 < a < b < c < WIDTH and a ^ b == c
                                          for a, b, c in cal + test), "split")
    bank = np.vstack((activations(test, random.Random(20261231)), w))
    ref = outputs(bank)
    results = {m: metrics(bank, ref, m) for m in sorted(set(selected.values()))}
    scores = {label: results[m] for label, m in selected.items()}
    ours = scores["solve"]
    gates = dict(aggregate=ours["nmse"] <= 0.015, p99=ours["p99"] <= 0.02,
                 severe=1000*ours["above_3pct"] <= len(test), plain=ours["sse"] < scores["plain"]["sse"],
                 search=all(ours["sse"] <= r["sse"] and ours["p99"] <= r["p99"]
                            for label, r in scores.items() if label.startswith("search")))
    cost = costs(rows)
    return dict(fit=sha256(frozen).hexdigest(), calibration=len(cal), heldout=len(test),
                distinct_masks=len(results), reference_energy=float((ref**2).sum()), cost=cost,
                scores=scores, gates=gates, passed=all(gates.values()) and cost["competitive"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("--fit", "--check"):
        mode.add_argument(name, type=Path, nargs="?", const=HERE / "fit.json")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.fit:
        fit(args.fit)
        return
    result = check(args.check)
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        print("PASS" if result["passed"] else "FAIL", "fit", result["fit"])
        print("calibration / held out / masks", result["calibration"], result["heldout"],
              result["distinct_masks"])
        print(result["cost"])
        print(result["gates"])
        for a in ARMS:
            scores = [r for label, r in result["scores"].items() if label.split("/")[0] == a]
            print(a, {k: (min(r[k] for r in scores), max(r[k] for r in scores))
                      for k in ("nmse", "p99", "maximum", "above_3pct")})
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
