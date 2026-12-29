"""Frozen W1A4 comparison. See bench-plan.md.

--fit PATH creates a calibration receipt. --check [PATH] replays it before
evaluation. Add --json to --check for every measured winner's results.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import platform
import random
from statistics import median
from time import perf_counter_ns

THREADS = dict(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
os.environ.update(THREADS)
import numpy as np

HERE = Path(__file__).resolve().parent
PLAN = "cc7329fee1788f8ae185854b44f16fb3c6c1e011768128c48b1d1fae3eb5ac5a"
WORD = 0x4a3500296e72d94ccf9c364782abf20e
N = 128
DEN = 70 * N * 2240
REF = -9 * 70 * N  # reference numerator at denominator DEN
SEEDS = range(601, 616)
BUDGETS = [0, 1, 2, 4, 8, 16, 32]
ARMS = ["fit"] + [f"{f}{k}" for f in "CW" for k in BUDGETS]
PHASES = ["setup", "construct", "select", "verify"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def protocol():
    pins = {name: sha256((HERE / name).read_bytes()).hexdigest()
            for name in ("bench-plan.md", "bench.py")}
    require(pins["bench-plan.md"] == PLAN, "plan changed")
    return dict(sources=pins, threads=THREADS, seeds=list(SEEDS), arms=ARMS)


def signs(bits):
    return np.array([1 - 2*((bits >> i) & 1) for i in range(N)])


def transform(family):
    idx = np.arange(N)
    if family == "C":
        return signs(WORD)[(idx[:, None] - idx) % N].astype(float)
    walsh = np.array([1 - 2*(i.bit_count() % 2) for i in range(N)], dtype=float)
    return walsh[np.bitwise_and.outer(idx, idx)]


def insert(basis, support, rhs):
    row = sum(1 << i for i in support)
    while row:
        p = row.bit_length() - 1
        if p not in basis:
            basis[p] = row, rhs
            return True
        other, bit = basis[p]
        row ^= other
        rhs ^= bit
    require(rhs == 0, "inconsistent equations")
    return False


def split():
    v = transform("C")
    gram = v.T @ v[:, 0]
    zero = np.flatnonzero(gram == 0).tolist()
    require(len(zero) == 87 and max(abs(gram[1:])) == 12, "autocorrelations")
    cal, test, basis = [], [], {}
    for i, j in combinations(zero, 2):
        corr = (v[:, 0] * v[:, i] * v[:, j]) @ v
        for k in zero:
            if k > j and corr[k] == 16:
                bank = cal if insert(basis, (0, i, j, k), 0) else test
                bank.append((i, j, k))
    require(len(cal) == len(set(cal)) == 87 and len(test) == len(set(test)) == 5500
            and set(cal).isdisjoint(test), "split")
    return cal, test


def operands(triples, labels=None):
    rng = random.Random(20261228)
    h = [1 - 2*rng.getrandbits(1) for _ in range(N)]
    x = np.zeros((len(triples), N))
    for r, (i, j, k) in enumerate(triples):
        tau = h[0]*h[i]*h[j]*h[k] if labels is None else labels[r]
        x[r, [0, i, j, k]] = (-9, 700, 700, 840*tau)
    return x, np.eye(1, N)[0]


def solve(x):
    basis = {}
    for r, indices in enumerate(np.nonzero(x)[1].reshape(len(x), 4).tolist()):
        insert(basis, indices, int(x[r, indices[-1]] < 0))
    solution = 0
    for p, (row, rhs) in sorted(basis.items()):
        solution |= (rhs ^ ((solution & row).bit_count() % 2)) << p
    return signs(solution)


def candidates(arm, seed, x):
    if arm == "fit":
        return [solve(x)]
    masks = [np.ones(N, dtype=np.int64)]
    if arm[1:] != "0":
        rng = np.random.Generator(np.random.PCG64(seed))
        masks.extend(1 - 2*rng.integers(0, 2, size=N) for _ in range(int(arm[1:])))
    return masks


def prepare(family, x, w):
    bank = x.copy()
    reference = (bank @ w) * (70*N)
    v = transform(family)
    dual = np.linalg.solve(v.T, N*w) if family == "C" else v @ w
    return bank, reference, v, dual


def codes(z, peak):
    return np.clip(np.rint((70*z) / (9*peak[:, None])), -7, 7)


def residuals(data, mask):
    x, ref, v, dual = data
    z = (x * mask) @ v.T
    peak = np.max(abs(z), axis=1)
    # The common weight is e_0, so the mask multiplies its dual by mask[0].
    signed_sum = codes(z, peak) @ np.sign(mask[0] * dual)
    return (9*peak*signed_sum - ref).astype(np.int64)


def trial(arm, seed, x, w, audit=False):
    t0 = perf_counter_ns()
    family = "W" if arm.startswith("W") else "C"
    data = prepare(family, x, w)
    t1 = perf_counter_ns()
    masks = candidates(arm, seed, data[0])
    t2 = perf_counter_ns()
    errors = [residuals(data, m) for m in masks]
    scores = [int(e @ e) for e in errors]
    winner = scores.index(min(scores))
    mask = masks[winner]
    t3 = perf_counter_ns()
    fresh = residuals(data, mask)
    verified = int(fresh @ fresh)
    require(verified == scores[winner] and np.array_equal(fresh, errors[winner]), "verification")
    t4 = perf_counter_ns()
    if audit:
        require(np.array_equal(np.sign(data[3]), data[2][:, 0]), "dual signs")
        for m, e in zip(masks, errors, strict=True):
            check_predictions(family, x, m, e)
    # Bind every timed candidate and its row errors, including losing candidates.
    digest = sha256(np.asarray(masks, dtype="i1").tobytes() +
                    np.asarray(errors, dtype="<i8").tobytes()).hexdigest()
    bits = sum(1 << i for i, s in enumerate(mask) if s < 0)
    return dict(arm=arm, seed=seed, digest=digest, scores=scores, winner=winner,
                mask=f"{bits:032x}", verified=verified,
                ns=dict(setup=t1-t0, construct=t2-t1, select=t3-t2, verify=t4-t3, total=t4-t0))


def schedule(warm):
    for i, seed in enumerate(SEEDS[:1] if warm else SEEDS):
        for arm in ARMS[i:] + ARMS[:i]:
            yield arm, seed


def fit(path):
    config = protocol()
    cal, _ = split()
    x, w = operands(cal)
    warmup = [trial(a, s, x, w) for a, s in schedule(True)]
    trials = [trial(a, s, x, w) for a, s in schedule(False)]
    receipt = dict(protocol=config, python=platform.python_version(), numpy=np.__version__,
                   system=platform.system(), machine=platform.machine(), release=platform.release(),
                   warmup=warmup, trials=trials)
    with path.open("x") as f:
        json.dump(receipt, f, indent=1, allow_nan=False)
        f.write("\n")
    print("Frozen", path, sha256(path.read_bytes()).hexdigest())


def check_predictions(family, x, mask, errors):
    # Independent closed forms from layer.md. No transforms or rounding here.
    _, i, j, k = np.nonzero(x)[1].reshape(len(x), 4).T
    tau = np.sign(x[np.arange(len(x)), k]).astype(np.int64)
    p = mask[0]*mask[i]*mask[j]*mask[k]*tau
    if family == "C":
        prediction = -9*2249*4*p
    else:
        prediction = np.where((i ^ j) == k, -9*32*(2240 - 9*p)*p, 0)
    require(np.array_equal(errors, prediction - REF), "prediction formula")


def check_exact_dual():
    # Bareiss elimination on the augmented integer matrix, then rational solve.
    v = transform("C").astype(int).T.tolist()
    a = [row + [N if i == 0 else 0] for i, row in enumerate(v)]
    prev = 1
    for k in range(N-1):
        pivot = next(i for i in range(k, N) if a[i][k])
        a[k], a[pivot] = a[pivot], a[k]
        for row in a[k+1:]:
            for j in range(k+1, N+1):
                row[j], rem = divmod(a[k][k]*row[j] - row[k]*a[k][j], prev)
                require(rem == 0, "nonexact elimination")
        prev = a[k][k]
    u = [Fraction(0)] * N
    for k in reversed(range(N)):
        rest = sum(a[k][j]*u[j] for j in range(k+1, N))
        u[k] = (Fraction(a[k][-1]) - rest) / a[k][k]
    for i, row in enumerate(v):
        require(sum(z*b for z, b in zip(u, row)) == N*(i == 0), "exact dual")
    signed = [z*b for z, b in zip(u, v[0])]
    require(Fraction(345, 1000) < min(signed) <= max(signed) < Fraction(1733, 1000),
            "dual sign margins")


def regressions(test):
    check_exact_dual()
    basis = {}
    for i, j, k in test:
        insert(basis, (0, i, j, k), 0)
    require(len(basis) == 87 and sum((i ^ j) == k for i, j, k in test) == 65,
            "held-out rank and Walsh count")
    # Exhaust the possible magnitudes and peaks, then test signed half steps.
    raw = [a + b for a in (560, 840, 2240) for b in (-9, 9)]
    for peak in (2231, 2249):
        z = np.array([[s*a for a in raw if a <= peak for s in (-1, 1)]])
        exact = [max(-7, min(7, round(Fraction(70*a, 9*peak)))) for a in z[0].tolist()]
        require(codes(z.astype(float), np.array([peak])).tolist() == [exact], "codes")
    z = np.array([[-140, -45, -27, -9, 9, 27, 45, 140]], dtype=float)
    require(codes(z, np.array([140])).tolist() == [[-7, -2, -2, 0, 0, 2, 2, 7]], "ties")
    bad = [(1, 39, 93), (1, 17, 105), (1, 39, 105), (1, 17, 93)]
    require(set(bad).issubset(test), "incompatible supports")
    x, w = operands(bad, [-1, 1, 1, 1])
    data = prepare("C", x, w)
    counts = []
    # Global inversion leaves predictions fixed. Enumerate all five other signs.
    for choices in product([-1, 1], repeat=5):
        m = np.ones(N, dtype=np.int64)
        m[[1, 17, 39, 93, 105]] = choices
        e = residuals(data, m)
        check_predictions("C", x, m, e)
        counts.append(int(np.count_nonzero(100*e**2 > REF**2)))
    require(min(counts) == 1 and set(counts) == {1, 3}, "incompatible bank")


def replay(receipt, x, w):
    require(receipt["protocol"] == protocol(), "protocol or sources changed")
    for warm, key in [(True, "warmup"), (False, "trials")]:
        for row, (arm, seed) in zip(receipt[key], schedule(warm), strict=True):
            expected = trial(arm, seed, x, w, audit=True)
            ns = row["ns"]
            expected["ns"] = ns
            require(row == expected, f"decision mismatch for {arm}/{seed}")
            require(set(ns) == {*PHASES, "total"} and all(type(t) is int and t > 0
                    for t in ns.values()) and sum(ns[k] for k in PHASES) == ns["total"],
                    "time accounting")


def costs(rows):
    times = {a: median(r["ns"]["total"] for r in rows if r["arm"] == a) for a in ARMS}
    brackets = {}
    for family in "CW":
        arms = [f"{family}{k}" for k in BUDGETS]
        brackets[family] = [[a, b] for a, b in zip(arms, arms[1:])
                            if (times[a]-times["fit"])*(times[b]-times["fit"]) <= 0]
    return dict(median_ns=times, brackets=brackets,
                competitive=times["fit"] <= min(times["C8"], times["W8"]))


def metrics(family, data, bits):
    m = signs(int(bits, 16))
    e = residuals(data, m)
    check_predictions(family, data[0], m, e)
    squares = np.sort(e**2)
    sse = int(squares.sum())
    return dict(sse=sse/DEN**2, nmse=sse/(len(e)*REF**2),
                p99=int(squares[(99*len(e)+99)//100-1])/REF**2, maximum=int(squares[-1])/REF**2,
                severe=int(np.count_nonzero(100*squares > REF**2)))


def check(path):
    raw = path.read_bytes()
    receipt = json.loads(raw)
    cal, test = split()
    replay(receipt, *operands(cal))
    rows = receipt["trials"]
    cost = costs(rows)
    regressions(test)
    # No held-out numerical operands are generated before the calibration replay.
    x, w = operands(test)
    cache, scores = {}, {}
    for family in "CW":
        data = prepare(family, x, w)
        require(np.array_equal(np.sign(data[3]), data[2][:, 0]), "evaluation dual signs")
        for row in rows:
            arm = row["arm"]
            if arm.startswith("W") != (family == "W"):
                continue
            key = family, row["mask"]
            if key not in cache:
                cache[key] = metrics(family, data, row["mask"])
            scores[f'{arm}/{row["seed"]}'] = cache[key]
    ours = scores["fit/601"]
    gates = dict(aggregate=ours["nmse"] <= 2e-5, p99=ours["p99"] <= 2e-5,
                 maximum=ours["maximum"] <= 2e-5, severe=ours["severe"] == 0,
                 plain=all(ours["sse"] < scores[f"{f}0/601"]["sse"] for f in "CW"),
                 search=all(ours[k] <= r[k] for r in scores.values() for k in ("sse", "p99", "maximum")),
                 cost=cost["competitive"])
    return dict(fit=sha256(raw).hexdigest(), calibration=len(cal), heldout=len(test),
                distinct_transform_masks=len(cache), reference_energy=len(test)*REF**2/DEN**2,
                cost=cost, scores=scores, gates=gates, passed=all(gates.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--fit", type=Path)
    group.add_argument("--check", type=Path, nargs="?", const=HERE / "bench.json")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.fit:
        fit(args.fit)
        return
    result = check(args.check)
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        print("PASS" if result["passed"] else "FAIL", "receipt", result["fit"])
        print(result["cost"])
        print(result["gates"])
        for a in ARMS:
            scores = [result["scores"][f"{a}/{s}"] for s in SEEDS]
            print(a, {k: (min(r[k] for r in scores), max(r[k] for r in scores))
                      for k in scores[0]})
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
