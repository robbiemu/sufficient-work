"""Independent replay of the two-batch experiment from the project root."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import comb, fsum, isclose, isfinite
from pathlib import Path
from statistics import fmean, median

if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT = Path("artifacts/tc-overnight")
T = ROOT / "t"
P = ROOT / "plans"
MAPS = ("head", "full")
STAGES = ("development", "audit", "final")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def sign(x):
    return (x > 0) - (x < 0)


def analyze(raw, panel, ids, errors):
    # Work in the original endpoint basis. Project q by the adjugate of
    # the endpoint Gram. The two projection coordinates omit the same det.
    assert all(isfinite(x) for row in raw for x in row)
    (q, x, y), (x1, a, c), (y1, c1, b) = [list(map(F, row)) for row in raw]
    assert (x, y, c) == (x1, y1, c1) and q == panel["query"]["norm2"]
    u, v = b*x - c*y, a*y - c*x
    det = a*b - c*c
    assert a > 0 and det > 0 and q > 0 and q*det > x*u + y*v
    for dot, group in zip((x, y), ids, strict=True):
        values = [F(panel["rows"][i][1]) for i in group]
        error = abs(dot - sum(values)/4)
        assert error <= sum(map(abs, values)) / (4 * 2**52)
        errors.append(error)

    # The derivative sign is sign((1-t)*v - t*u). A turn has eta
    # equal to the slope of the numerator divided by its local value.
    if u*v > 0:
        r = v/(u+v)
        eta = (y-x)/(x + (y-x)*r)
        signature = ["peak" if v > 0 else "valley", str(r), str(eta)]
    else:
        signature = [{-1: "decreasing", 0: "constant", 1: "increasing"}[sign(v-u)]]

    # Compare every pair exactly using the signed squared cosine.
    keys = []
    for j in range(65):
        i = 64-j
        numer = x*i + y*j
        norm2 = a*i*i + 2*c*i*j + b*j*j
        assert norm2 > 0
        keys.append(numer*abs(numer)/(q*norm2))
    assert len(set(keys)) == 65  # Empirical fact. No priority ties in these receipts.
    wins = {(i, j) for i, j in combinations(range(65), 2) if keys[i] >= keys[j]}
    ranks = [0]*65
    for i, j in combinations(range(65), 2):
        ranks[j if (i, j) in wins else i] += 1
    assert set(ranks) == set(range(65))
    order = sorted(range(65), key=ranks.__getitem__)
    offset = F(sum(j-32 for j in order[:16]), 16*64)
    return signature, wins, order, offset


def timing(z, row):
    d = z["decision"]
    assert [g["count"] for g in z["gradients"]] == [1, 4, 4]
    probe = [g[k] for g in z["gradients"] for k in ("prepare", "forward", "reverse", "factors")]
    assert min(probe) > 0 and fsum(probe) <= z["probe_s"]
    recorded = {k: z[k] for k in ("probe_s", "encode_and_sort_s", "full_gram_s", "head_gram_and_release_s")}
    recorded.update({k: v for k, v in d.items() if k.endswith("_s")})
    recorded["other"] = z["wall_s"] - fsum(recorded.values())
    assert recorded == row["measured"] and min(recorded.values()) >= 0
    assert z["wall_s"] == row["actual"] and 0 < z["peak_kib"] == row["peak"] <= 8388608
    base = fsum((z["probe_s"], z["encode_and_sort_s"], z["full_gram_s"], d["full_checks_s"]))
    direct = base + d["full_order_s"]
    charged = direct + z["head_gram_and_release_s"]
    times = dict(common=base, direct=direct, direct_with_release_bound=charged)
    for rule in ("order", "direction"):
        use_head = row[rule + "_ok"]
        times[rule + "_fallback"] = 0 if use_head else d["full_order_s"]
        change = d["head_order_s"] - d["full_order_s"] if use_head else 0
        times["gate_" + rule] = fsum((charged, d["head_checks_s"], d["gate_s"], change))
    assert set(times) == set(row["times"])
    for key, value in times.items():
        assert isclose(value, row["times"][key], rel_tol=0, abs_tol=1e-12)


def summarize(stage, rows, summary):
    counts = Counter(r["centered"] for r in rows)
    assert summary["attempts"] == summary["valid"] == len(rows) and summary["invalid"] == []
    assert summary["probes"] == len(rows)*9 and summary["actual"] == fsum(r["actual"] for r in rows)
    for k in ("exact", "order_ok", "direction_ok", "rank_ok", "kendall_ok"):
        assert summary[k] == sum(r[k] for r in rows)
    assert [summary[k] for k in ("positive", "negative", "undefined")] == [counts[i] for i in (1, -1, None)]
    assert summary["order_wrong"] == summary["direction_wrong"] == summary["order_only"] == 0
    assert summary["direction_only"] == counts[1] - summary["order_ok"]
    assert summary["shapes"] == Counter(r["head_shape"]+" / "+r["full_shape"] for r in rows)
    for k in ("tau", "recall"):
        xs = [r[k] for r in rows]
        assert summary[k] == dict(defined=len(xs), mean=fmean(xs), median=median(xs), min=min(xs), max=max(xs))
    for bucket in ("times", "measured"):
        assert set(summary[bucket]) == set(rows[0][bucket])
        for k, val in summary[bucket].items():
            assert isclose(val, fsum(r[bucket][k] for r in rows), rel_tol=0, abs_tol=1e-10)
    print(stage, len(rows), *(summary[k] for k in ("order_ok", "exact", "rank_ok", "kendall_ok",
                                                   "positive", "negative", "undefined")))


def main():
    path = ROOT / "reports/mixture.json"
    assert digest(path) == "2b8502c52a88c88664945014e091ea8e46a8846b0967d1ff1448a02d20ce12b8"
    assert digest(T/"night_mixture.py") == "18e83a3795d0d95d870c9b61f9e9dfa4621250d4cae753fb9d2762ce609a7c3a"
    r = read(path)
    draws = read(P/"draws.json")
    assert draws["training_plan_sha256"] == digest(P/"training.md")
    tasks = [(s, i, name) for s in STAGES for i, name in enumerate(draws[s])]
    assert [len(draws[s]) for s in STAGES] == [5, 26, 26]
    assert len({t[2] for t in tasks}) == r["tasks"] == len(list((T/"mixtures").glob("*.json"))) == 57
    pins = dict(driver=digest(T/"night_mixture.py"), decisions=digest(T/"mixture.py"),
                scorer=digest(T/"night_score.py"), data_sha256=digest(T/"night_data.py"),
                guard_sha256=digest(ROOT/"checks/night_guard.py"), draw_sha256=digest(P/"draws.json"),
                threads=1, revision="060db6499f32faf8b98477b0a26969ef7d8b9987")
    rows, groups, errors, clipped, witness = r["rows"], {}, [], [], []
    for pos, ((stage, i, name), row) in enumerate(zip(tasks, rows, strict=True)):
        receipt = T/f"mixtures/mixture-{pos:02d}.json"
        source = T/f"panels/{stage}-{i:02d}.json"
        assert digest(receipt) == row["receipt"] and digest(source) == row["panel"]
        z, panel = read(receipt), read(source)
        for src in (z, panel):
            assert (src["stage"], src["idx"], src["subject"]) == (stage, i, name)
        assert (row["stage"], row["idx"], row["name"]) == (stage, i, name)
        assert z["pos"] == row["pos"] == pos and z["inputs"] == panel["inputs"]
        run = z["run"]
        assert pins.items() <= run.items()
        for k in ("revision", "checkpoint", "threads", "draw_sha256", "panels_sha256", "guard_sha256",
                  "data_sha256", "label_ids", "num_params", "torch", "transformers"):
            assert run[k] == panel["run"][k]
        key = (run["first"], run["through"], run["setup_s"])
        assert list(key) == row["setup_key"] and key[0] <= pos < key[1] <= 57 and key[2] > 0
        groups.setdefault(key, []).append(pos)

        lengths = z["lengths"]
        assert len(lengths) == 64 and min(lengths) > 0
        all_sizes = lengths + [z["inputs"]["original_tokens"] - sum(lengths)]
        assert min(all_sizes) > 0 and sum(min(i, 64) for i in all_sizes) == z["inputs"]["input_tokens"]
        assert sum(i > 64 for i in all_sizes) == z["inputs"]["truncated"]
        seq = sorted(zip(lengths, range(64)))
        ends = [seq[:4], seq[-4:]]
        assert z["ids"] == [[i for n, i in e] for e in ends]
        assert row["lengths"] == [[n for n, i in e] for e in ends]
        clipped.append([sum(n > 64 for n, i in e) for e in ends])

        results = [analyze(z["grams"][k], panel[k], z["ids"], errors) for k in MAPS]
        sigs, wins, orders, offsets = map(list, zip(*results))
        sides = list(map(sign, offsets))
        centered = (sides[0]*sides[1]) or None
        flipped = wins[0] ^ wins[1]
        same = sigs[0] == sigs[1]
        # All empirical agreements are strictly monotone. Every other pair
        # has a strict reversal on the grid, already a continuum witness.
        if same:
            assert sigs[0][0] in ("increasing", "decreasing") and not flipped and centered == 1
        else:
            witness.append((pos, min(flipped)))
        n = len(flipped)
        tau = 1 - 2*n/comb(65, 2)
        overlap = len(set(orders[0][:16]) & set(orders[1][:16]))
        gate = dict(signature=sigs, certify_order=same, sides=sides, certify_direction=centered == 1)
        outcome = dict(head=orders[0], full=orders[1], centered=centered,
                       offsets=list(map(str, offsets)), overlap=overlap, recall=overlap/16,
                       exact_order=not n, inversions=n, tau=tau)
        decision = z["decision"]
        assert decision["valid"] and decision["gate"] == gate and decision["exact"] == outcome
        expected = dict(valid=True, sides=sides, order_ok=same, direction_ok=centered == 1,
                        exact=not n, kendall_ok=tau >= .5, rank_ok=overlap >= 12,
                        head_shape=sigs[0][0], full_shape=sigs[1][0],
                        centered=centered, tau=tau, recall=overlap/16)
        assert expected.items() <= row.items()
        timing(z, row)
        if centered != 1 or overlap == 0:
            print(f"{pos:02} {stage} {name} centered={centered} overlap={overlap} offsets", *offsets)
        if pos in (6, 28, 45):
            print("  top sets by index", *(sorted(o[:16]) for o in orders))
    assert len(groups) == r["setup_groups"] == 6
    assert fsum(key[2] for key in groups) == r["setup_s"] and r["peak"] == max(s["peak"] for s in rows)
    for (first, stop, _), done in groups.items():
        assert done == list(range(first, first+len(done)))
        print(f"requested [{first},{stop}) completed [{first},{1+done[-1]})")
    print("endpoint dots", len(errors), "max absolute discrepancy from exact panel average", float(max(errors)))
    print("clipped short and long inputs", *map(sum, zip(*clipped)), "both groups entirely clipped", clipped.count([4, 4]))
    print("strict grid reversals in", len(witness), "tasks. First (position, pair)", witness[0])
    print("stage tasks continuum grid recall>=.75 tau>=.5 same opposite undefined")
    for stage in STAGES:
        summarize(stage, [s for s in rows if s["stage"] == stage], r["stages"][stage])
    s = r["total"]
    summarize("total", rows, s)
    print("same continuum by shape", dict(Counter(row["head_shape"] for row in rows if row["order_ok"])))
    print("identical sets", sum(x["recall"] == 1 for x in rows))
    print("positive with recall < .75", sum(x["direction_ok"] and not x["rank_ok"] for x in rows))
    print("disjoint sets with positive direction", [x["name"] for x in rows if x["direction_ok"] and x["recall"] == 0])
    print("completed full examples", s["probes"], "setup seconds", r["setup_s"], "task seconds", s["actual"])
    for k, v in sorted(s["times"].items()):
        print(k, f"{v:.9f}")


if __name__ == "__main__":
    main()
