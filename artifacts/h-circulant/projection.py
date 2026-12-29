"""Fixed eight-output W4A4 screen. See projection-plan.md for the policy."""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
from statistics import median
from time import perf_counter_ns

THREADS = dict(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
os.environ.update(THREADS)
import numpy as np

HERE = Path(__file__).resolve().parent
BANK = HERE.parent / "kv-cache-reuse/li-k-search"
PLAN = "0a1d9a32f84682e59c359ed102e64cba7540844ad348a57b1cc0f75590afdc2b"
WORD = 0x4a3500296e72d94ccf9c364782abf20e
N = 128
ROOT = math.sqrt(N)
LAYERS = (0, 13, 27)
SEEDS = range(601, 610)
KINDS = ("plain", "menu", "+4", "+8", "+16")
ARMS = [(f, k) for f in "WCP" for k in KINDS]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def capture(layer, test=False):
    folder = BANK / ("heldout-native" if test else "native-screen")
    path = folder / "capture" / f"layer-{layer:02}.npz"
    pin, = [row.split()[0] for row in (folder / "SHA256SUMS").read_text().splitlines()
            if row.endswith("capture/" + path.name)]
    require(digest(path) == pin, str(path))
    m = 2048 if test else 256
    pos = 1024 + np.arange(m) * 15361 // (m - 1)
    with np.load(path, allow_pickle=False) as z:
        x = z["key_words"][pos]
        if test:
            return pin, pos, x
        require(z["query_positions"].tolist() == [4096, 4097, 16384, 16385], "positions")
        w = z["query_words"]
        require(w.shape == (4, 2, N), "query shape")
        return pin, x, w.reshape(8, N)


def decode(words):
    require(words.dtype == np.dtype("<u2"), "BF16 word type")
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def signs(bits):
    return np.array([1 - 2*((bits >> i) & 1) for i in range(N)])


def matrices(family):
    # Both operators carry sqrt(N). Their cross product must be N times I.
    i = np.arange(N)
    if family == "W":
        parity = np.array([1 - 2*(j.bit_count() % 2) for j in range(N)], dtype=float)
        v = parity[np.bitwise_and.outer(i, i)]
        dual = v
    else:
        a = signs(WORD)
        shifts = (i[:, None] - i) % N
        if family == "C":
            v = a[shifts].astype(float)
            dual = np.linalg.solve(v.T, N*np.eye(N))
        else:
            spectrum = np.fft.fft(a)
            v = (ROOT*np.fft.ifft(spectrum / abs(spectrum)).real)[shifts]
            dual = v
    require(np.max(abs(v.T @ dual - N*np.eye(N))) < 1e-10, "dual")
    return v, dual


def prepare(family, keys, queries):
    x, w = decode(keys), decode(queries)
    ref = x @ w.T / ROOT
    require(np.all(np.isfinite(ref)) and np.all((ref**2).sum(axis=1) > 0), "reference")
    return x, w, ref, *matrices(family)


def candidates(kind, seed):
    masks = [np.ones(N, dtype=np.int64)]
    if kind == "menu":
        a = signs(WORD)
        masks.extend(np.roll(a, t) for t in range(0, N, 16))
    elif kind != "plain":
        rng = np.random.Generator(np.random.PCG64(seed))
        masks.extend(1 - 2*rng.integers(2, size=N, dtype=np.int64) for _ in range(int(kind)))
    return masks


def quantize(z, audit=None):
    peak9 = 9*np.max(abs(z), axis=1, keepdims=True)
    units = 70*z / np.where(peak9 == 0, 1, peak9)
    rounded = np.rint(units)
    codes = np.clip(rounded, -7, 7)
    if audit is not None:
        audit["half_steps"] += int(np.count_nonzero(abs(units - rounded) == .5))
    return codes * (peak9 / (70*ROOT)), codes


def score(data, mask, audit=None):
    x, w, ref, v, dual = data
    z, u = (x * mask) @ v.T, (w * mask) @ dual.T
    if audit is not None:
        require(np.allclose((z @ u.T)/(N*ROOT), ref, rtol=1e-10, atol=1e-10),
                "unquantized compensation")
    a, ka = quantize(z, audit)
    b, kb = quantize(u, audit)
    pred = a @ b.T / ROOT
    return float(np.sum((pred - ref)**2)), pred, ka, kb


def trial(keys, queries, family, kind, seed, audit=None):
    clock = perf_counter_ns if audit is None else lambda: 0
    t0 = clock()
    data = prepare(family, keys, queries)
    t1 = clock()
    masks = candidates(kind, seed)
    t2 = clock()
    results = [score(data, mask, audit) for mask in masks]
    errors = [r[0] for r in results]
    pick = errors.index(min(errors))
    mask = masks[pick]
    t3 = clock()
    fresh = score(data, mask)
    require(fresh[0] == errors[pick] and all(np.array_equal(a, b) for a, b in
            zip(fresh[1:], results[pick][1:], strict=True)), "fresh verification")
    t4 = clock()
    if audit is not None:
        audit["tied_minima"] += int(errors.count(errors[pick]) > 1)
    # Bind all masks and integer codes, including losing candidates, after timing.
    h = sha256(np.asarray(masks, dtype="i1").tobytes())
    for _, _, ka, kb in results:
        h.update(ka.astype("i1").tobytes())
        h.update(kb.astype("i1").tobytes())
    bits = sum(1 << j for j, s in enumerate(mask) if s < 0)
    return [family, kind, seed, pick, f"{bits:032x}", h.hexdigest(), errors,
            [t1-t0, t2-t1, t3-t2, t4-t3, t4-t0]]


def schedule():
    for i, seed in enumerate(SEEDS):
        for family, kind in ARMS[i:] + ARMS[:i]:
            yield family, kind, seed


def fit():
    layers = {}
    for layer in LAYERS:
        pin, keys, queries = capture(layer)
        for arm in ARMS:
            trial(keys, queries, *arm, SEEDS[0])
        trials = [trial(keys, queries, *args) for args in schedule()]
        layers[str(layer)] = dict(alice=pin, trials=trials)
    return dict(plan=PLAN, script=digest(Path(__file__)), python=platform.python_version(),
                numpy=np.__version__, system=platform.system(), machine=platform.machine(),
                release=platform.release(), threads=THREADS, layers=layers,
                fields="transform arm seed winner mask candidates_sha256 calibration_sse ns",
                ns="setup construct select verify total")


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12)


def replay(frozen):
    require(frozen["plan"] == PLAN and frozen["script"] == digest(Path(__file__)), "sources")
    audit = dict(half_steps=0, tied_minima=0)
    for layer in LAYERS:
        pin, keys, queries = capture(layer)
        block = frozen["layers"][str(layer)]
        require(block["alice"] == pin, "calibration input")
        for row, args in zip(block["trials"], schedule(), strict=True):
            actual = trial(keys, queries, *args, audit)
            require(row[:6] == actual[:6], f"decision or codes {layer} {args}")
            require(all(close(a, b) for a, b in zip(row[6], actual[6], strict=True))
                    and row[3] == row[6].index(min(row[6])), "calibration SSE")
            ns = row[7]
            require(len(ns) == 5 and min(ns) > 0 and sum(ns[:4]) == ns[4], "elapsed time")
    return audit


def evaluate(frozen):
    held = {}
    for layer in LAYERS:
        _, keys, queries = capture(layer)
        pin, pos, test = capture(layer, test=True)
        bank = {tuple(x) for x in decode(keys)}
        keep = np.array([tuple(x) not in bank for x in decode(test)])
        pos, test = pos[keep], test[keep]
        audit = dict(half_steps=0)
        metrics = {}
        for f in "WCP":
            data = prepare(f, test, queries)
            energy = (data[2]**2).sum(axis=1)
            # Reuse identical frozen winners only during evaluation.
            for family, _, _, _, bits, *_ in frozen["layers"][str(layer)]["trials"]:
                name = f + bits
                if family != f or name in metrics:
                    continue
                sse, pred, ka, kb = score(data, signs(int(bits, 16)), audit)
                err = ((pred - data[2])**2).sum(axis=1)
                ratios = err / energy
                i = int(np.argmax(ratios))
                metrics[name] = dict(normalized=sse / energy.sum(),
                                     p99=np.sort(ratios)[math.ceil(.99*len(pos))-1],
                                     severe=int(np.sum(ratios > .03)), worst=int(pos[i]),
                                     error=err[i], energy=energy[i],
                                     codes=sha256(ka.astype("i1").tobytes() +
                                                  kb.astype("i1").tobytes()).hexdigest())
        held[str(layer)] = dict(sherlock=pin, count=len(pos), dropped=int(sum(~keep)),
                                metrics=metrics, **audit)
    return held


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def report(frozen, held):
    print("layer T arm   median_ms  nSSE_%   p99_%  severe    gates missed by menu")
    for layer, result in held.items():
        rows = frozen["layers"][layer]["trials"]
        print(f"{layer}: n={result['count']} dropped={result['dropped']} "
              f"held-out half steps={result['half_steps']}")
        for f in "WCP":
            stats = {}
            for k in KINDS:
                group = [r for r in rows if r[:2] == [f, k]]
                metrics = [result["metrics"][f + r[4]] for r in group]
                stats[k] = [median(r[7][-1] for r in group)] + [
                    median(m[field] for m in metrics) for field in ("normalized", "p99", "severe")]
            t, s, p, n = stats["menu"]
            gates = dict(SSE=s <= .015, p99=p <= .02, severe=n <= .001*result["count"],
                         plain=s < stats["plain"][1], randomSSE=s <= stats["+8"][1],
                         randomP99=p <= stats["+8"][2], cost=t <= stats["+16"][0])
            misses = ",".join(g for g in gates if not gates[g]) or "pass"
            for k, (ns, s, p, n) in stats.items():
                print(f"{layer:>5} {f} {k:5} {ns/1e6:9.4f} {s*100:8.4f} {p*100:8.4f} {n:6}",
                      misses if k == "menu" else "")
            winner = next(r for r in rows if r[:2] == [f, "menu"])
            worst = result["metrics"][f + winner[4]]
            print(f"  choice={winner[3]} worst position={worst['worst']} "
                  f"squared error={worst['error']:.9g} / energy={worst['energy']:.9g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run", type=Path, help="new receipt path")
    group.add_argument("--check", nargs="?", type=Path, const=HERE / "projection.json")
    args = parser.parse_args()
    require(digest(HERE / "projection-plan.md") == PLAN, "plan changed")
    require(quantize(np.array([[0], [0]]))[0].sum() == 0, "zero")
    tie = np.array([[-140, -45, -27, -9, 9, 27, 45, 140]])
    require(quantize(tie)[1].tolist() == [[-7, -2, -2, 0, 0, 2, 2, 7]], "nearest even")
    if args.run:
        with args.run.open("x") as file:
            file.write('{"frozen":' + canonical(fit()) + '}\n')
        saved = json.loads(args.run.read_text())
    else:
        saved = json.loads(args.check.read_text())
    frozen = saved["frozen"]
    pin = sha256(canonical(frozen).encode()).hexdigest()
    print("Calibration SHA-256", pin, flush=True)
    audit = replay(frozen)
    print("Calibration including repeated candidates", audit)
    held = evaluate(frozen)
    if args.run:
        saved.update(frozen_sha256=pin, calibration_audit=audit, evaluation=held)
        lines = canonical(saved).replace('],["', '],\n["').replace('},"', '},\n"')
        args.run.write_text(lines + "\n")
    else:
        require(saved["frozen_sha256"] == pin and saved["calibration_audit"] == audit, "audit")
        for layer, now in held.items():
            old = saved["evaluation"][layer]
            for name, metric in now["metrics"].items():
                for key, value in metric.items():
                    x = old["metrics"][name][key]
                    require(close(x, value) if isinstance(value, float) else x == value, key)
            require(old.keys() == now.keys() and old["metrics"].keys() == now["metrics"].keys()
                    and all(old[k] == now[k] for k in now if k != "metrics"), "held-out input")
    report(frozen, held)


if __name__ == "__main__":
    main()
