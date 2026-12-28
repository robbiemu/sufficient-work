"""Audit the paired C2 receipts against prior tail and integer-ledger evidence.

Run from the repository root with ordinary Python >=3.10. No panels or NumPy needed.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median
from struct import pack

HERE = Path("artifacts/tc-decision-sprint")
METHODS = ("direct", "contracted")
FIELDS = ("first", "proposal", "sweep", "repair", "total")
stats = Counter()
summary = defaultdict(list)
identities = set()
bitmax = Counter()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(path):
    return [json.loads(row) for row in path.read_text().splitlines()]


def bank(a, fmt, width=None):
    h = sha256()
    for r in a:
        h.update(pack("<" + fmt*len(r[:width]), *r[:width]))
    return h.hexdigest()


def synthetic(n, d, m, stop, injected=False):
    raw = [[0]*d for _ in range(m)]
    q = [[0]*d for _ in range(m)]
    if injected:
        act = None
        for i in range(m):
            v = (1, -1, 3, -3, 5, -5)[i % 6]
            raw[i][0], raw[i][-1] = 6, v
            q[i][0], q[i][-1] = 3, round(Q(v, 2))
    else:
        x = [[0]*d for _ in range(n)]
        x[0][stop-1:stop+1] = [3, 1]
        for j, v in enumerate([5, 2, 1] if d == 8 else [66, 10, 3, 2, 1]):
            x[j+1][j] = v
        assert sum(t*t for r in x for t in r) == 5*d
        act = bank(x, "f")
        for i in range(m):
            s = (-1)**i
            raw[i][stop-1:stop+1] = [169*s, 180*s]
            score = 3*s - Q(3*50*d, 55*d)*(3*s-Q(169*s, 60))
            assert score == s*Q(5, 2)
            q[i][stop-1:stop+1] = [3*s, round(score)]
    return act, bank(raw, "f"), bank(q, "b"), bank(q, "b", stop)


def counts(n, d, m, p, compact):
    w = d-p
    cells = sum(j+1 for j in range(p, d))
    def length(i):
        return i+1 + (m-p if compact else 0)
    updates = sum(length(i) for j in range(p, d) for i in range(p, j))
    c = dict(input_lifts=n*d+m*d, prefix_codes=m*p, energy_terms=n*d,
             gram_terms=n*cells, gram_scales=sum(map(length, range(p, d))),
             update_muls=2*updates, update_divisions=updates, weight_muls=m*d,
             residual_muls=m*(d-1), contraction_terms=m*sum(range(w) if compact else range(p, d)),
             score_muls=2*m*w, round_divisions=m*w)
    if compact:
        c["frozen_terms"] = 2*m*w*p
    return c


def verify_detail(n, d, m, p, cap, old, new, damping):
    w = d-p
    for detail, compact in [(old, False), (new, True)]:
        assert (detail["n"], detail["d"], detail["m"], detail["cut"], detail["width"]) == (n, d, m, p, w)
        expected = counts(n, d, m, p, compact)
        assert detail["counts"] == expected and detail["work"] == sum(expected.values())
        assert detail["work"] <= detail["cap"] == cap + 10000*compact
    assert new["direct_work"] == old["work"]
    assert old["legacy_estimate"] == m*w*n*n*(n+w)
    assert old["x_shift"] == new["x_shift"] and old["raw_shift"] == new["raw_shift"]
    assert new["scratch_bytes"] == 8*n*d + 8*m*d + 16*d
    assert new["output_bytes"] == 8 + 8*m*(w+1) + 16*(1+w*(w+1)//2+2*m*w)
    bits = old["bit_lengths"]
    assert bits["activation"] <= 52 and bits["weight"] <= 31
    energy = damping*50*d*(1 << (2*old["x_shift"]))
    assert energy.denominator == 1 and energy > 0
    e = int(energy)
    assert e.bit_length() == bits["energy"] == new["energy_bits"]
    assert old["minor_bit_bound"] == w*((1+50*d)*e).bit_length() <= 32768
    assert new["pivot_bits"] == bits["pivot"]
    assert new["score_bits"] == max(bits["score_num"], bits["score_den"])
    if damping == Q(1, 10):
        assert new["x_shift"] == new["raw_shift"] == 0
        assert new["initial_bits"] == (99*50*d).bit_length()
        assert new["pivot_bits"] == (55*d*e**(w-1)).bit_length()
        assert new["score_bits"] == (450*55*d*e**(w-1)).bit_length()
        assert new["update_bits"] == (0 if w == 1 else (99*50*d*e**(2*w-3)).bit_length())
    if d == 896:
        for key in ("initial_bits", "pivot_bits", "update_bits", "score_bits", "scratch_bytes", "output_bytes"):
            bitmax[key] = max(bitmax[key], new[key])
        stats["above_original_numeric_limit"] += new["work"] > cap


def costs(case, repeats):
    assert set(case["samples_ms"]) == set(case["median_ms"]) == set(METHODS)
    for method in METHODS:
        samples = case["samples_ms"][method]
        assert len(samples) == repeats
        for row in samples:
            assert set(row) == set(FIELDS)
            assert all(math.isfinite(v) and v >= 0 for v in row.values())
            assert math.isclose(row["total"], sum(row[k] for k in FIELDS[:-1]), rel_tol=1e-12)
        assert case["median_ms"][method] == {k: median(row[k] for row in samples) for k in FIELDS}
    pairs = zip(*(case["samples_ms"][k] for k in METHODS), strict=True)
    return [a["total"]-b["total"] for a, b in pairs]


def series(kind, dims, stop, current, prior, expected, damping):
    n, d, m = dims
    act, raw, ref, pre = expected
    for key, val in zip(("activation_sha256", "weight_sha256", "reference_sha256"), (act, raw, ref), strict=True):
        assert current[key] == prior[key] == val
    assert 0 < current["validation_ms"] < math.inf
    size = 1 if d == 8 else 4
    widths = (0, 1, 2, 3) if kind == "panel" else (0,)
    accepted = [x["ledger"] for x in prior["cases"] if x["ledger"]["status"] != "cap_stop"]
    for case, withheld, prev in zip(current["cases"], widths, accepted, strict=True):
        p = min(stop, d-withheld)
        w = d-p
        cap = 1000000 if w <= 2 else 1500000
        assert (prev["common_cut"], prev["sweep_stop"], prev["withheld"]) == (p, stop, withheld)
        assert prev["certified_prefix_sha256"] == pre and prev["returned_sha256"] == ref
        assert prev["repeated_codes"] == m*(stop-p) and prev["repaired_codes"] == m*w
        assert prev["unresolved_codes"] == m*(d-stop)
        ledgers = case["ledgers"]
        assert set(ledgers) == set(METHODS)
        for ledger in ledgers.values():
            assert ledger["native"] and ledger["shape_cap"] == cap
            assert (ledger["withheld"], ledger["sweep_stop"], ledger["cut"]) == (withheld, stop, p)
            assert ledger["returned_sha256"] == ref and ledger["certified_sha256"] == pre
        old, new = (ledgers[k]["repair"] for k in METHODS)
        if w:
            assert old == dict(prev["solver"], cap=cap)
            verify_detail(n, d, m, p, cap, old, new, damping)
        else:
            assert old is new is prev["solver"] is None
        savings = costs(case, size)
        if d == 8:
            stats["small_cases"] += 1
            continue
        summary[(kind, w)].append([case["median_ms"][method][k] for method in METHODS
                                   for k in ("total", "repair")])
        stats.update(cases=1, paired_samples=size, codes=m*d, certified=m*stop,
                     recomputed=m*w, withheld=m*(stop-p), unresolved=m*(d-stop))
        if w:
            stats.update(repaired=1, repair_pairs=size, positive_total_savings=sum(t > 0 for t in savings))


def check(current, prior, repeats):
    for k in ("library_sha256", "python", "torch", "numpy"):
        assert current[k] == prior[k]
    assert current["repeats"] == repeats and current["workers"] == current["warmup"] == 1
    for record in (current, prior):
        for file, h in record["sources"].items():
            assert digest(Path("scripts", file)) == h
    assert len(current["sources"]) == 13
    identities.add((current["library_sha256"], current["tail_sha256"]))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit = HERE/"c-matched-audit.jsonl"
    pins = {r["source"]["file"]: r for r in rows(audit)}
    assert set(pins) == {f"calibration_{s}_layer{j}.npz" for s in ("in", "shift") for j in (1, 22)}
    big = (248, 896, 16)
    for name, dims in [("small", (6, 8, 4)), ("forced", big)]:
        cur, prev = (rows(HERE/f"c-{t}-{name}.json")[0] for t in ("contracted", "tail"))
        n, d, m = dims
        check(cur, prev, 1 if d == 8 else 4)
        assert set(cur["forced"]) == {"1", "2", "3", "4"}
        for j, data in cur["forced"].items():
            stop = d-int(j)
            series("coupled", dims, stop, data, prev["forced"][j], synthetic(n, d, m, stop), Q(1, 10))
    new, old = (rows(HERE/f"c-{s}-pinned.jsonl") for s in ("contracted", "tail"))
    assert len(new) == len(old) == len(pins) == 4
    for r in new:
        name = r["source"]["file"]
        pin = pins.pop(name)
        prior = next(x for x in old if x["source"]["file"] == name)
        check(r, prior, 4)
        assert pin["script_sha256"] == digest(Path("scripts/audit_tc_c2_directional.py"))
        assert r["audit_sha256"] == prior["audit_sha256"] == digest(audit)
        assert r["source"] == pin["source"] == prior["source"] and r["source"]["pin_verified"]
        assert pin["complete"] and not pin["unresolved"] and pin["prefix_lengths"] == [896]*16
        assert pin["outputs"] == 16 and pin["certified_codes"] == 16*896
        natural = prior["original"]
        act = natural["activation_sha256"]
        ref = pin["codes_sha256"]
        damping = Q(pin["exact_damping"])
        series("panel", big, 896, r["original"], natural, (act, natural["weight_sha256"], ref, ref), damping)
        _, *inj = synthetic(*big, 895, injected=True)
        series("injected", big, 895, r["injected"], prior["injected"], (act, *inj), damping)
    assert not pins and len(identities) == 1
    assert (stats["cases"], stats["repaired"], stats["paired_samples"]) == (24, 20, 96)
    print("driver", digest(Path("scripts/replay_tc_c2_contracted.py")))
    print("sweep and tail libraries", *next(iter(identities)))
    print("counts once per case per method, excluding small checks", dict(stats))
    print("contracted maxima", dict(bitmax))
    print("group width cases direct_total_ms direct_repair_ms contracted_total_ms contracted_repair_ms")
    for (kind, w), values in sorted(summary.items()):
        print(kind, w, len(values), *(f"{median(v):.6f}" for v in zip(*values)))


if __name__ == "__main__":
    main()
