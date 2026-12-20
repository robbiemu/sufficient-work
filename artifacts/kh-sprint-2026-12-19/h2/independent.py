"""Independent review of fixed PCG64 candidates, receipts and exact archived gates.
Run from the checkout root with Python assertions enabled.
"""

import gzip
import hashlib
import json
import math
import random
import statistics
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter

H = Path("artifacts/kh-sprint-2026-12-19/h2")
fit, cap, proj = [
    json.loads((H / name).read_text()) for name in ["fit.json", "capture.json", "projection.json"]
]
plain = "+" * 128


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
        sum(chunk[k] << pos for k, pos in enumerate([64, 96, 0, 32]))
        for chunk in [out[:4], out[4:]]
    ]
    mult = 47026247687942121848144207491837523525
    mod = 2**128
    inc = seq * 2 + 1
    state = ((init + inc) * mult + inc) % mod
    yield plain
    for _ in range(3):
        mask = ""
        for _ in range(64):
            state = (state * mult + inc) % mod
            v = (state ^ (state >> 64)) % (2**64)
            r = state >> 122
            rot = (v >> r) | (v << (64 - r))
            mask += "+-"[(rot >> 31) & 1] + "+-"[(rot >> 63) & 1]
        yield mask


for bank in fit["banks"].values():
    for n, runs in bank["trials"].items():
        for run in runs:
            if run["arm"] == "search":
                assert list(random_masks(run["seed"]))[run["winner"]] == run["mask"]
print("PCG64 masks regenerated")
# Artifact links, data order, split, site membership.
for key, name in [
    ("scores", "scores.jsonl.gz"),
    ("fit", "fit.json"),
    ("checker", "check_projection.py"),
    ("capture", "capture.json"),
]:
    assert digest(H / name) == proj[key]
assert fit["capture"] == proj["capture"]
for m in cap, fit:
    for k, v in m["sources"].items():
        assert digest((H / k if (H / k).exists() else Path("scripts") / k)) == v
assert cap["model"] == "Qwen/Qwen2.5-1.5B-Instruct" and fit["width"] == 128 and fit["alpha"] == 0.90
assert cap["rows_per_parent"] == 12 and not cap["smoke"]
assert cap["projections"] == [
    "model.layers." + layer + "." + s
    for layer in ("12", "4")
    for s in ("self_attn.o_proj", "mlp.down_proj")
]
assert fit["seeds"] == [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
r = cap["parents"]
assert [(s, d) for s, d, *_ in r] == [("cal", "prose")] * 24 + [("cal", "code")] * 24 + [
    ("test", "prose")
] * 576 + [("test", "code")] * 637
assert all(len(set(col)) == 1261 for col in list(zip(*r))[2:])
assert all(len(k) == 64 and int(k, 16) > 0 for s, d, p, k in r)


def permute(n, seed):
    p = list(range(n))
    random.Random(seed).shuffle(p)
    return p


w = [p for s, d, p, k in r if d == "prose"]
assert w == [f"wikitext2/train/article-{i:03}" for i in permute(600, 20261129)]
c = [p for s, d, p, k in r if d == "code"]
assert all(p.startswith("cpython-3.12.10/Lib/") and p.endswith(".py") for p in c)
p = permute(662, 20261130)
gaps = []
for i in range(24, 662):
    if [y for x, y in sorted(zip(p[:i] + p[i + 1 :], c))] == sorted(c):
        gaps.append(i)
assert gaps
print("CPython omitted parent possible seeded ranks (zero-based)", gaps)
print("Common capture s", math.fsum(cap["seconds"].values()))
test_ids = [x[2] for x in r if x[0] == "test"]


# Exact arithmetic on the archived binary64 values, scaling by a common 2^100.
def units(v):
    assert v > 0 and math.isfinite(v)
    a, b = v.as_integer_ratio()
    assert 2**100 % b == 0
    return a * (2**100 // b)


def stats(x, ref):
    ratios = [a / b for a, b in zip(x, ref)]
    order = sorted(range(len(x)), key=ratios.__getitem__)
    # Independently confirm the ordering via integer products.
    assert all(x[a] * ref[b] <= x[b] * ref[a] for a, b in zip(order, order[1:]))
    p = order[-(len(x) // 100 + 1)]
    q = order[-1]
    return (
        Q(sum(x), sum(ref)),
        Q(x[p], ref[p]),
        Q(x[q], ref[q]),
        sum(a * 100 > b * 3 for a, b in zip(x, ref)),
        [sum(x[i : i + 12]) for i in range(0, len(x), 12)],
        q,
    )


def compare(a, b):
    ratios = [Q(x, y) for x, y in zip(a[4], b[4])]
    return (
        a[0] / b[0],
        a[1] / b[1],
        sum(10 * x > 11 for x in ratios),
        max(ratios),
        ratios.index(max(ratios)),
    )


def show(*vals):
    return " ".join(f"{float(v):.10f}" if isinstance(v, Q) else str(v) for v in vals)


def timelog(runs):
    ms = sorted(r["total_ns"] / 1e6 for r in runs)
    return min(ms), statistics.median(ms), max(ms)


def median_gap(q):
    return statistics.median([100 * float(v - 1) for v in q])


with gzip.open(H / "scores.jsonl.gz", "rt") as f:
    for name, sites in [("mlp", [1, 3]), ("attention", [0, 2])]:
        bank = fit["banks"][name]
        assert bank["sites"] == sites and bank["brackets"] == [2, 3]
        dyadic = bank["pilots"][2]["mask"]
        assert set(dyadic) == {"+", "-"} and len(dyadic) == 128 and dyadic != plain
        print(
            name,
            "plain ms",
            timelog(bank["plain"]),
            "setup ms",
            bank["setup_ns"] / 1e6,
            "experiment s",
            bank["experiment_ns"] / 1e9,
        )
        print(
            "cal dyadic/plain %",
            100 * (bank["pilots"][2]["scores"][0] / bank["pilots"][0]["scores"][0] - 1),
        )
        coeff = {}
        expected = 2 * 576 * (70 if name == "mlp" else 12)
        runs = bank["plain"] + bank["pilots"] + sum(bank["trials"].values(), [])
        exp = bank["setup_ns"]
        for rr in runs:
            assert (
                rr["group_count"] == expected
                and rr["crest_limit"] == math.ceil(2 * math.log(256 * expected))
                and rr["crest_pass"]
            )
            assert (
                sum(rr[k] for k in ("prepare_ns", "construct_ns", "score_ns", "verify_ns"))
                == rr["total_ns"]
            )
            exp += rr["total_ns"]
            choices = (
                [dyadic]
                if rr["arm"] == "dyadic"
                else [plain]
                if rr["arm"] == "plain"
                else list(random_masks(rr["seed"]))[: int(rr["draws"]) + 1]
            )
            assert len(choices) == len(rr["scores"])
            assert min(range(len(choices)), key=lambda i: rr["scores"][i]) == rr["winner"]
            assert choices[rr["winner"]] == rr["mask"]
            for x, s in zip(choices, rr["scores"]):
                assert s > 0 and coeff.setdefault(x, s) == s
        assert exp <= bank["experiment_ns"] and len(coeff) == 29
        winners = {}
        for n in (2, 3):
            trial = bank["trials"][str(n)]
            assert [r["arm"] for r in trial] == ["dyadic", "search", "search", "dyadic"] * 4 + [
                "dyadic",
                "search",
            ]
            dr = [r for r in trial if r["arm"] == "dyadic"]
            sr = [r for r in trial if r["arm"] == "search"]
            assert [r["seed"] for r in sr] == fit["seeds"] and all(r["draws"] == n for r in sr)
            assert (timelog(dr)[1] < timelog(sr)[1]) == (n == 3)
            print(
                n,
                "dyadic and search ms",
                timelog(dr),
                timelog(sr),
                "paired dyadic strictly faster",
                sum(a["total_ns"] < b["total_ns"] for a, b in zip(dr, sr)),
            )
            for t in sr:
                winners[n, t["seed"]] = t["mask"]
        methods = [dyadic, plain] + list(winners.values())
        print(
            "search winners distinct",
            len(set(winners.values())),
            "plain wins",
            sum(y == plain for y in winners.values()),
        )
        allpasses = Counter()
        pooled = Counter()
        for site in sites:
            order = set(methods)
            bymask = {m: [] for m in order}
            ref = []
            while len(ref) < 14556:
                rec = json.loads(next(f))
                assert rec["site"] == site and rec["first"] == len(ref) and set(rec["sse"]) == order
                n = min(576, 14556 - len(ref))
                assert len(rec["reference"]) == n
                ref.extend(map(units, rec["reference"]))
                for m, x in rec["sse"].items():
                    assert len(x) == n
                    bymask[m].extend(map(units, x))
            for dom, a, b in [("prose", 0, 6912), ("code", 6912, 14556)]:
                data = {m: stats(x[a:b], ref[a:b]) for m, x in bymask.items()}
                lengths = b - a
                spots = {a, (a + b) // 2, b - 1} | {a + s[-1] for s in data.values()}
                assert sorted(spots) == proj["banks"][name]["sites"][str(site)][dom]["test_rows"]
                print(cap["projections"][site], dom, "rows", lengths)
                for m in sorted(order):
                    s = data[m]
                    pooled[m] += sum(bymask[m][a:b])
                    passes = s[0] * 200 <= 3 and s[1] * 50 <= 1 and s[3] * 1000 <= lengths
                    others = [t for t in methods if t != m]
                    pairs = [compare(s, data[t]) for t in others]
                    bads = [
                        sum(v[0] * 100 > 101 for v in pairs),
                        sum(v[1] * 50 > 51 for v in pairs),
                        sum(v[2] * 20 > lengths // 12 for v in pairs),
                    ]
                    if passes and not any(bads):
                        allpasses[m] += 1
                    if m not in (dyadic, plain):
                        continue
                    high = [max(v[j] for v in pairs) for j in range(4)]
                    worst = max(pairs, key=lambda v: v[3])
                    doc = test_ids[a // 12 + worst[-1]]
                    print(
                        "dyadic" if m == dyadic else "plain",
                        "absolute",
                        show(*s[:4]),
                        "abs pass",
                        passes,
                        "worst",
                        show(*high),
                        "min parent count",
                        min(v[2] for v in pairs),
                        "worst parent",
                        doc,
                        "fails SSE/p99/docs",
                        bads,
                    )
                    if m == dyadic:
                        print(
                            "vs plain SSE,p99,parents,maximum", show(*compare(s, data[plain])[:4])
                        )
                        for n in (2, 3):
                            ratios = [
                                s[0] / data[mm][0] for (k, seed), mm in winners.items() if k == n
                            ]
                            print(
                                n,
                                "dyadic better SSE wins",
                                sum(v < 1 for v in ratios),
                                "median gap %",
                                median_gap(ratios),
                            )
        print(
            "all-gate distinct masks",
            sum(
                allpasses[m] == 4 for m in methods[:2] + sorted(set(methods[2:]) - set(methods[:2]))
            ),
            "of",
            len(set(methods)),
            "dyadic and plain cells",
            allpasses[dyadic],
            allpasses[plain],
        )
        print("pooled SSE gap dyadic vs plain %", 100 * (pooled[dyadic] / pooled[plain] - 1))
        for n in (2, 3):
            ratios = [Q(pooled[dyadic], pooled[mm]) for (k, seed), mm in winners.items() if k == n]
            print(
                n,
                "dyadic pooled SSE wins",
                sum(v < 1 for v in ratios),
                "median gap %",
                median_gap(ratios),
            )
    assert not f.read()
