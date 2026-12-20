"""Replay Qwen4 H2 calibration receipts and gates from the archived binary64 scores.

Only the standard library, capture.json, fit.json, scores.jsonl.gz and the
pinned scripts and plan are needed. Does not regenerate projection scores.
"""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import inf, isfinite
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts"
SEEDS = [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
DOMAINS = ["news", "docs", "c"]
PLAIN = "+" * 128


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


# PCG64 replay from kh-sprint-2026-12-19/h2/independent.py extended to the cap.
def random_masks(seed):
    # 32-bit SeedSequence mixing for a single small unsigned entropy word.
    u = (1 << 32) - 1
    a = 0x43B0D7E5

    def aval(x):
        nonlocal a
        x ^= a
        a = a * 0x931E8875 & u
        y = x * a & u
        return y ^ (y >> 16)

    p = [aval(v) for v in [seed, 0, 0, 0]]
    for i in range(4):
        for j in range(4):
            if i != j:
                z = (0xCA01F9DD * p[j] - 0x4973F715 * aval(p[i])) & u
                p[j] = z ^ (z >> 16)
    b = 0x8B51F9DD
    out = []
    for v in p * 2:
        z = v ^ b
        b = (b * 0x58F38DED) & u
        z = (z * b) & u
        out.append(z ^ (z >> 16))
    init, seq = [
        sum(chunk[k] << pos for k, pos in enumerate([64, 96, 0, 32])) for chunk in [out[:4], out[4:]]
    ]
    mult = 47026247687942121848144207491837523525
    mod = 2**128
    inc = seq * 2 + 1
    state = ((init + inc) * mult + inc) % mod
    yield PLAIN
    for _ in range(24):
        mask = ""
        for _ in range(64):
            state = (state * mult + inc) % mod
            v = (state ^ (state >> 64)) % (2**64)
            r = state >> 122
            rot = (v >> r) | (v << (64 - r))
            mask += "+-"[(rot >> 31) & 1] + "+-"[(rot >> 63) & 1]
        yield mask


def verify_fit(fit, capture):
    require(fit["capture"] == digest(capture), "capture pin")
    outputs = json.loads(capture.read_text())["outputs"]
    require(fit["arrays"] == {k: outputs[k]["sha256"] for k in ("x.npy", "w.npy")}, "arrays")
    paths = [HERE / "plan.md", HERE / "heldout.py"]
    paths += [
        SCRIPTS / f"replay_hadamard_{k}.py" for k in ("layers", "matched_clip", "signs", "practical")
    ]
    require(fit["sources"] == {p.name: digest(p) for p in paths}, "code or plan pin")
    settings = dict(
        width=128,
        alpha=0.90,
        seeds=SEEDS,
        domains=DOMAINS,
        cap=24,
        rows_per_parent=12,
        cal_parents=16,
        test_parents=144,
    )
    require(all(fit[k] == v for k, v in settings.items()), "protocol")
    bank = fit["bank"]
    candidates = {seed: list(random_masks(seed)) for seed in SEEDS}
    dyadic = bank["pilots"][2]["mask"]
    require(len(dyadic) == 128 and set(dyadic) <= set("+-"), "dyadic mask")
    masks = {"dyadic": dyadic, "plain": PLAIN, "identity": "identity", "single": candidates[SEEDS[0]][1]}
    scores, audits = {}, {}
    elapsed = 0

    def check(row, arm, seed=None, n=0):
        nonlocal elapsed
        require((row["arm"], row["seed"], row["draws"]) == (arm, seed, n), "trial order")
        expected = candidates[seed][: n + 1] if seed else [masks[arm]]
        require(row["candidates"] == expected and len(row["scores"]) == n + 1, "candidate prefix")
        for mask, sse in zip(expected, row["scores"]):
            require(
                isfinite(sse) and sse >= 0 and scores.setdefault(mask, sse) == sse, "calibration SSE"
            )
        winner = row["scores"].index(min(row["scores"]))
        require(row["winner"] == winner and row["mask"] == expected[winner], "winner")
        require(row["group_count"] == 2304 and row["crest_limit"] == 27, "crest geometry")
        audit = row["crest_pass"]
        require(type(audit) is bool and audits.setdefault(row["mask"], audit) == audit, "crest receipt")
        costs = [row[k + "_ns"] for k in ("prepare", "construct", "score", "verify")]
        require(min(costs) > 0 and sum(costs) == row["total_ns"], "cost categories")
        elapsed += sum(costs)

    require(len(bank["pilots"]) == 3 and len(bank["plain"]) == 9, "control coverage")
    check(bank["pilots"][0], "plain")
    check(bank["pilots"][1], "search", SEEDS[0], 2)
    check(bank["pilots"][2], "dyadic")
    for r in bank["plain"]:
        check(r, "plain")
    brackets = bank["brackets"]
    require(
        brackets in ([1], [24]) or len(brackets) == 2 and brackets[0] + 1 == brackets[1], "adjacency"
    )
    clocks = {}
    for key, runs in bank["trials"].items():
        n = int(key)
        require(1 <= n <= 24 and len(runs) == 18, "budget or seed coverage")
        for i, seed in enumerate(SEEDS):
            pair = runs[2 * i : 2 * i + 2]
            d, s = pair if i % 2 == 0 else pair[::-1]
            check(d, "dyadic")
            check(s, "search", seed, n)
            if n in brackets:
                masks[f"{n}/{seed}"] = s["mask"]
        clocks[n] = {
            arm: median(r["total_ns"] for r in runs if r["arm"] == arm) for arm in ("dyadic", "search")
        }
    require(fit["setup_ns"] > 0 and elapsed <= bank["experiment_ns"], "elapsed time")
    for n in brackets:
        above = clocks[n]["search"] > clocks[n]["dyadic"]
        require(above == (n == brackets[-1] and brackets != [24]), "incorrect median bracket")
    require(bank["matched"] == (brackets != [24]), "cost verdict")
    return masks, dict(
        brackets=brackets,
        median_ns=clocks,
        matched=bank["matched"],
        plain_median_ns=median(r["total_ns"] for r in bank["plain"]),
        crest_pass={k: audits[s] for k, s in masks.items() if k not in ("identity", "single")},
    )


def ratio(a, b):
    if a == b == inf:
        return None
    return a / b if b else (inf if a else 0)


def metrics(values, reference):
    total, energy = sum(values), sum(reference)
    rel = [ratio(a, b) for a, b in zip(values, reference)]
    docs = [sum(values[i : i + 12]) for i in range(0, len(values), 12)]
    q = sorted(rel)[(99 * len(rel) + 99) // 100 - 1]
    severe = sum(100 * a > 3 * b for a, b in zip(values, reference))
    gates = {
        "aggregate": 200 * total <= 3 * energy,
        "p99": 50 * q <= 1,
        "severe": 1000 * severe <= len(rel),
    }
    return dict(
        sse=total,
        reference=energy,
        nmse=ratio(total, energy),
        p99=q,
        maximum=max(rel),
        worst_token=rel.index(max(rel)),
        above_3pct=severe,
        gates=gates,
    ), docs


def compare(a, b):
    (ours, x), (other, y) = a, b
    count = sum(10 * u > 11 * v for u, v in zip(x, y))
    ratios = [ratio(u, v) for u, v in zip(x, y)]
    gates = {
        "sse": 100 * ours["sse"] <= 101 * other["sse"],
        "p99": 100 * ours["p99"] <= 102 * other["p99"],
        "parents": 20 * count <= len(x),
    }
    return dict(
        sse_ratio=ratio(ours["sse"], other["sse"]),
        p99_ratio=ratio(ours["p99"], other["p99"]),
        parents_above_10pct=count,
        worst_parent_ratio=max(ratios),
        worst_parent=ratios.index(max(ratios)),
        gates=gates,
    )


def panel(stream, first, domain, masks, frozen):
    reference = []
    errors = {s: [] for s in set(masks.values())}
    for j in range(first, first + 144, 48):
        row = json.loads(next(stream))
        require(
            (row["domain"], row["first_parent"], row["fit"]) == (domain, j, frozen), "block identity"
        )
        require(set(row["sse"]) == set(errors), "mask coverage")
        for src, dest in [(row["reference"], reference)] + [(row["sse"][s], errors[s]) for s in errors]:
            require(len(src) == 576 and all(isfinite(x) and x >= 0 for x in src), "token scores")
            dest.extend(map(Fraction, src))
    stats = {s: metrics(v, reference) for s, v in errors.items()}
    absolute = {k: stats[s][0] for k, s in masks.items()}
    dyadic = stats[masks["dyadic"]]
    paired = {k: compare(dyadic, stats[s]) for k, s in masks.items() if k != "dyadic"}
    passed = all(absolute["dyadic"]["gates"].values()) and all(
        all(v["gates"].values()) for k, v in paired.items() if k not in ("identity", "single")
    )
    return dict(passed=passed, parents=144, tokens=len(reference), absolute=absolute, paired=paired)


def printable(value):
    if isinstance(value, dict):
        return {k: printable(v) for k, v in value.items()}
    if isinstance(value, Fraction):
        return float(value)
    return "inf" if value == inf else value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    fit = args.output / "fit.json"
    scores = args.output / "scores.jsonl.gz"
    frozen = digest(fit)
    masks, cost = verify_fit(json.loads(fit.read_text()), args.capture / "capture.json")
    with gzip.open(scores, "rt") as stream:
        cells = {
            d: printable(panel(stream, 48 + i * 144, d, masks, frozen)) for i, d in enumerate(DOMAINS)
        }
        require(not stream.read(1), "extra score rows")
    passed = (
        cost["matched"] and cost["crest_pass"]["dyadic"] and all(p["passed"] for p in cells.values())
    )
    if args.json:
        print(
            json.dumps(
                dict(fit=frozen, scores=digest(scores), cost=cost, cells=cells, passed=passed),
                allow_nan=False,
                indent=2,
            )
        )
    else:
        print(
            "PASS" if passed else "FAIL",
            "brackets",
            cost["brackets"],
            "matched",
            cost["matched"],
            "dyadic crest",
            cost["crest_pass"]["dyadic"],
            "plain ns",
            cost["plain_median_ns"],
        )
        print("Medians (ns)", cost["median_ns"])
        for d, p in cells.items():
            print(d, "PASS" if p["passed"] else "FAIL", p["absolute"]["dyadic"])
            for k, v in p["paired"].items():
                if k not in ("identity", "single") and not all(v["gates"].values()):
                    print("Failed comparison", k, v)


if __name__ == "__main__":
    main()
