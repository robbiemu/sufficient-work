"""Fit and replay a planted polar W1A4 bank. See edges-plan.md."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import platform
import random
from statistics import median
from time import perf_counter_ns

# Set single-thread numerical library settings before importing NumPy.
from projection import N, THREADS, canonical, close, digest, matrices, require, signs
import numpy as np

HERE = Path(__file__).resolve().parent
PLAN = "f1806059bf18a09c04d698aac39d93a32fb8886179cd26edf4a08db925ca173b"
EDGES = "37049be30f844d140409ae4b121760fdf1ba405ec2cb0b0a2f78cc4ba07d3889"
SEEDS = range(601, 616)
BUDGETS = (0, 1, 2, 4, 8, 16)
ARMS = ["fit"] + [f"{f}{k}" for f in "PW" for k in BUDGETS]
PHASES = ("setup", "construct", "select", "verify")


def protocol():
    pins = {name: digest(HERE / name) for name in ("edges-plan.md", "edges.py", "projection.py")}
    require(pins["edges-plan.md"] == PLAN, "plan changed")
    return dict(sources=pins, threads=THREADS, seeds=list(SEEDS), arms=ARMS)


def predict(z, q):
    peak9 = 9*np.max(abs(z), axis=1)
    codes = np.clip(np.rint((70*z) / peak9[:, None]), -7, 7)
    return (peak9 * (codes @ q)) / (70*N), codes


def local(v, i, j, k):
    # Fix global orientation. First two rows agree, last two disagree.
    a, b = k[:, None]*v[:, i].T, (32-k[:, None])*v[:, j].T
    return np.array([predict(v[:, 0]+u, np.sign(v[:, 0]))[0]
                     for u in (a+b, -a-b, a-b, -a+b)])


def split():
    v = matrices("P")[0]
    i, j = np.array(list(combinations(range(1, N), 2))).T
    choice = np.zeros(len(i), dtype=int)
    for k in (16, 18, 20, 22, 24):
        err = (local(v, i, j, np.full_like(i, k)) - 1)**2
        take = (err[:2] < .005).all(axis=0) & (err[2:] > .02).all(axis=0)
        choice[take & (choice == 0)] = k
    keep = choice > 0
    edges = np.column_stack((i[keep], j[keep], choice[keep]))
    require(np.all(local(matrices("W")[0], *edges.T) == 0), "Walsh outputs")
    cal, test = [], []
    components = np.arange(N)
    for i, j, k in edges.tolist():
        if components[i] != components[j]:
            components[components == components[j]] = components[i]
            cal.append((i, j, k))
        else:
            test.append((i, j, k))
    require(len(cal) == 123 and len(test) == 284 and
            len({(i, j) for i, j, _ in cal+test}) == 407, "edge split")
    return cal, test


def check_edges(cal, test):
    rows = "".join(f"{i},{j},{k}\n" for i, j, k in sorted(cal+test))
    require(sha256(rows.encode()).hexdigest() == EDGES, "exact edge certificate")


def operands(edges):
    rng = random.Random(2026122807)
    h = [1 - 2*rng.getrandbits(1) for _ in range(N)]
    x = np.zeros((len(edges), N))
    for r, (i, j, k) in enumerate(edges):
        x[r, [0, i, j]] = 1, k, (32-k)*h[i]*h[j]
    return x, np.eye(1, N)[0]


def solve(x):
    graph = [[] for _ in range(N)]
    for row, (_, i, j) in enumerate(np.nonzero(x)[1].reshape(len(x), 3).tolist()):
        tau = -1 if x[row, j] < 0 else 1
        graph[i].append((j, tau))
        graph[j].append((i, tau))
    mask = [0]*N
    for root in range(N):
        if mask[root]:
            continue
        mask[root] = 1
        todo = [root]
        while todo:
            i = todo.pop()
            for j, tau in graph[i]:
                if not mask[j]:
                    mask[j] = tau*mask[i]
                    todo.append(j)
                require(mask[j] == tau*mask[i], "inconsistent labels")
    return np.array(mask)


def candidates(arm, seed, x):
    if arm == "fit":
        return [solve(x)]
    masks = [np.ones(N, dtype=np.int64)]
    if arm[1:] != "0":
        rng = np.random.Generator(np.random.PCG64(seed))
        masks.extend(1 - 2*rng.integers(2, size=N, dtype=np.int64) for _ in range(int(arm[1:])))
    return masks


def prepare(family, x, w):
    x, w = x.copy(), w.copy()
    ref = x @ w
    require(np.all(ref == 1), "reference")
    return x, w, ref, matrices(family)[0]


def score(data, mask):
    x, w, ref, v = data
    z = (x * mask) @ v.T
    q = np.sign(v @ (w * mask))
    pred, codes = predict(z, q)
    return float(np.sum((pred-ref)**2)), pred, codes, q


def code_hash(masks, results):
    h = sha256(np.asarray(masks, dtype="i1").tobytes())
    for _, _, codes, q in results:
        h.update(codes.astype("i1").tobytes())
        h.update(q.astype("i1").tobytes())
    return h.hexdigest()


def audit(family, x, mask, pred):
    _, i, j = np.nonzero(x)[1].reshape(len(x), 3).T
    agree = mask[i]*mask[j] == np.sign(x[np.arange(len(x)), j])
    if family == "W":
        require(np.all(pred == 0), "Walsh")
    else:
        err = (pred-1)**2
        require(np.all(np.where(agree, err < .005, err > .02)), "polar separation")
    return agree


def trial(arm, seed, x, w, checking=False):
    t0 = perf_counter_ns()
    family = "W" if arm.startswith("W") else "P"
    data = prepare(family, x, w)
    t1 = perf_counter_ns()
    masks = candidates(arm, seed, data[0])
    t2 = perf_counter_ns()
    results = [score(data, mask) for mask in masks]
    scores = [r[0] for r in results]
    winner = scores.index(min(scores))
    mask = masks[winner]
    t3 = perf_counter_ns()
    fresh = score(data, mask)
    require(fresh[0] == scores[winner] and all(np.array_equal(a, b) for a, b in
            zip(fresh[1:], results[winner][1:], strict=True)), "verification")
    t4 = perf_counter_ns()
    if checking:
        for m, result in zip(masks, results, strict=True):
            agree = audit(family, x, m, result[1])
            require(arm != "fit" or agree.all(), "forest fit")
    bits = sum(1 << i for i, s in enumerate(mask) if s < 0)
    return dict(arm=arm, seed=seed, scores=scores, winner=winner, mask=f"{bits:032x}",
                digest=code_hash(masks, results), verified=fresh[0],
                ns=dict(setup=t1-t0, construct=t2-t1, select=t3-t2, verify=t4-t3, total=t4-t0))


def schedule(warm):
    for r, seed in enumerate(SEEDS[:1] if warm else SEEDS):
        i = r % len(ARMS)
        for arm in ARMS[i:] + ARMS[:i]:
            yield arm, seed


def inputs(cal, test, x, w):
    return sha256(canonical([cal, test]).encode() + x.astype("i1").tobytes()
                  + w.astype("i1").tobytes()).hexdigest()


def fit():
    config = protocol()
    t0 = perf_counter_ns()
    cal, test = split()
    t1 = perf_counter_ns()
    x, w = operands(cal)
    t2 = perf_counter_ns()
    check_edges(cal, test)
    warmup = [trial(a, s, x, w) for a, s in schedule(True)]
    trials = [trial(a, s, x, w) for a, s in schedule(False)]
    return dict(protocol=config, python=platform.python_version(), numpy=np.__version__,
                system=platform.system(), machine=platform.machine(), release=platform.release(),
                split_ns=t1-t0, calibration_inputs_ns=t2-t1, inputs=inputs(cal, test, x, w),
                warmup=warmup, trials=trials)


def replay(frozen):
    require(frozen["protocol"] == protocol(), "protocol or sources")
    cal, test = split()
    check_edges(cal, test)
    x, w = operands(cal)
    require(frozen["inputs"] == inputs(cal, test, x, w), "split or calibration inputs")
    for warm, key in [(True, "warmup"), (False, "trials")]:
        for row, (arm, seed) in zip(frozen[key], schedule(warm), strict=True):
            expected = trial(arm, seed, x, w, checking=True)
            why = f"decision {arm}/{seed}"
            scores, ns = row["scores"], row["ns"]
            require(all(close(a, b) for a, b in zip(scores, expected["scores"], strict=True))
                    and row["winner"] == scores.index(min(scores))
                    and row["verified"] == scores[row["winner"]], why)
            expected.update(scores=scores, verified=row["verified"], ns=ns)
            require(row == expected, why)
            require(set(ns) == {*PHASES, "total"} and all(type(t) is int and t > 0
                    for t in ns.values()) and sum(ns[k] for k in PHASES) == ns["total"],
                    "time accounting")
    return test


def winner_key(row):
    return ("W" if row["arm"].startswith("W") else "P") + row["mask"]


def evaluate(rows, test, x, w):
    metrics = {}
    example = {}
    for f in "PW":
        data = prepare(f, x, w)
        for row in rows:
            key = winner_key(row)
            if key[0] != f or key in metrics:
                continue
            mask = signs(int(row["mask"], 16))
            result = score(data, mask)
            sse, pred = result[:2]
            agree = audit(f, x, mask, pred)
            if row["arm"] == "fit":
                require(agree.all(), "held-out fit")
                # The forest path predicts the opposite label to this corrupted edge.
                bad = x[:1].copy()
                bad[0, test[0][1]] *= -1
                flipped = score(prepare(f, bad, w), mask)[1][0]
                require((flipped-1)**2 > .02, "flipped edge")
                example = dict(first_prediction=float(pred[0]), flipped=float(flipped))
            err = np.sort((pred-data[2])**2 / data[2]**2)
            metrics[key] = dict(sse=sse, normalized=sse/float(data[2] @ data[2]),
                                p99=float(err[(99*len(err)+99)//100-1]), maximum=float(err[-1]),
                                severe=int(np.sum(err > .01)), digest=code_hash([mask], [result]))
    return dict(metrics=metrics, inputs=inputs([], test, x, w), count=len(test), **example)


def report(rows, held):
    def metric(row):
        return held["metrics"][winner_key(row)]

    times = {}
    print("arm median_ns and ranges of normalized SSE, p99, maximum, severe")
    for arm in ARMS:
        group = [r for r in rows if r["arm"] == arm]
        times[arm] = median(r["ns"]["total"] for r in group)
        ranges = []
        for k in ("normalized", "p99", "maximum", "severe"):
            vals = [metric(r)[k] for r in group]
            ranges.append((min(vals), max(vals)))
        print(arm, times[arm], *ranges)
    for f in "PW":
        nearest = min((f + str(k) for k in BUDGETS[1:]), key=lambda a: abs(times[a]-times["fit"]))
        print("closest", nearest, "fit/+8", times["fit"]/times[f+"8"])
    ours = metric(rows[0])
    gates = {k: ours[k] < .005 for k in ("normalized", "p99", "maximum")}
    gates.update(severe=ours["severe"] == 0,
                 plain=all(ours["sse"] < metric(r)["sse"] for r in rows if r["arm"] in ("P0", "W0")),
                 search=all(ours[k] <= metric(r)[k] for r in rows for k in ("sse", "p99", "maximum")),
                 cost=times["fit"] <= min(times["P8"], times["W8"]))
    print("PASS" if all(gates.values()) else "FAIL", gates)
    return gates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run", type=Path, help="new receipt path")
    group.add_argument("--check", nargs="?", type=Path, const=HERE / "edges.json")
    args = parser.parse_args()
    path = args.run or args.check
    if args.run:
        with path.open("x") as out:
            out.write('{"frozen":' + canonical(fit()) + '}\n')
    saved = json.loads(path.read_text())
    frozen = saved["frozen"]
    pin = sha256(canonical(frozen).encode()).hexdigest()
    print("Calibration SHA-256", pin, flush=True)
    test = replay(frozen)
    t0 = perf_counter_ns()
    x, w = operands(test)
    elapsed = perf_counter_ns() - t0
    held = evaluate(frozen["trials"], test, x, w)
    gates = report(frozen["trials"], held)
    if args.run:
        saved.update(frozen_sha256=pin, evaluation_inputs_ns=elapsed, evaluation=held, gates=gates)
        path.write_text(json.dumps(saved, indent=1, allow_nan=False) + "\n")
    else:
        require(saved["frozen_sha256"] == pin and saved["gates"] == gates, "pin or gates")
        old = saved["evaluation"]
        require(old.keys() == held.keys() and old["metrics"].keys() == held["metrics"].keys()
                and old["count"] == held["count"] and old["inputs"] == held["inputs"]
                and all(close(old[k], held[k]) for k in ("first_prediction", "flipped")), "test bank")
        for name, metrics in held["metrics"].items():
            prev = old["metrics"][name]
            require(prev.keys() == metrics.keys() and all(
                    close(prev[k], v) if isinstance(v, float) else prev[k] == v
                    for k, v in metrics.items()), name)
    costs = [frozen["split_ns"], frozen["calibration_inputs_ns"], saved["evaluation_inputs_ns"]]
    require(all(type(t) is int and t > 0 for t in costs), "synthesis time")
    print("Input synthesis ns", costs, "total", sum(costs))
    if not all(gates.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
