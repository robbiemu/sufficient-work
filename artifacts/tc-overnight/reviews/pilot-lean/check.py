"""Run with python3.11 -B from artifacts/tc-overnight. No model or network."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, isfinite, nextafter
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("assertions required")
for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    expected, path = line.split("  ")
    assert sha256(Path(path).read_bytes()).hexdigest() == expected, path

sys.path.insert(0, str(Path("t").resolve()))
import night_metrics as gate

old = Path("t/theory/pilot_rank.md").read_text()
new = Path("t/theory/pilot-rank-revised.md").read_text()
assert old.count("I¹¹O⁵I⁵O²⁷") == 1 and new.splitlines()[2].startswith("**Correction")
assert new.splitlines()[:2] + new.splitlines()[4:] == old.replace("O²⁷", "O⁴³").splitlines()
# DP over full positions. Appending an insider reverses a pair with each
# already selected outsider. Bin 3 absorbs higher counts. No marks or areas.
word = "I"*11 + "O"*5 + "I"*5 + "O"*43
dp = Counter({(0, 0, 0): 1})
for token in word:
    keep = dp.copy()
    for (i, j, z), n in dp.items():
        if token == "I" and i < 10:
            keep[i+1, j, min(3, z+j)] += n
        if token == "O" and j < 22:
            keep[i, j+1, z] += n
    dp = keep
bins = [dp[10, 22, z] for z in range(4)]
assert sum(bins) == comb(16, 10) * comb(48, 22) == 219304343511437184
print("Reversed pairs 0, 1, 2, >=3:", *bins)
for a, expected in [(1, Fraction(1189, 25662)), (2, Fraction(231263, 2360904))]:
    count = sum(bins[:a+1])
    p = Fraction(count, sum(bins))
    assert p == expected and (p <= Fraction(1, 20)) == (a == 1)
    print(f"Cutoff {a}: {count}/{sum(bins)} = {p}")

ids = list(range(64))


def rank(values):
    assert len(values) == 64 and all(map(isfinite, values))
    # Stable sorting starts from IDs in increasing order.
    return sorted(ids, key=values.__getitem__, reverse=True)


def check(h, f, order):
    assert sorted(order) == ids
    head, full = rank(h), rank(f)
    assert gate.order(h) == head and gate.order(f) == full
    # Live path passes a complete mapping, including when insertion order differs.
    assert gate.order({i: h[i] for i in reversed(order)}) == head
    u = sorted(head[:16], key=order.index)[:10]
    v = sorted(head[16:], key=order.index)[:22]
    draw = dict(order=order)
    assert gate.subset_for_cross(h, draw) == (u, v)
    sample = [x for x in full if x in u or x in v]
    pairs = sum(j for j, x in enumerate(sample) if x in u) - comb(10, 2)
    area = max(sum(x in v for x in sample[:j]) * sum(x in u for x in sample[j:])
               for j in range(33))
    probe = {i: f[i] for i in u+v}
    verdict = gate.rectangle(h, probe, draw)
    assert verdict == dict(approve=area <= 1, crossings=pairs, probes=32)
    assert (area <= 1) == (pairs <= 1)
    return verdict, len(set(head[:16]) & set(full[:16]))


# Outsider beats an insider on an equal score by smaller ID. Put the
# winning outsiders last in the draw to distinguish rank from draw order.
h = [int(i >= 48) for i in ids]
f = [int(i < 5 or i >= 59) + 2*int(48 <= i < 59) for i in ids]
assert "".join("I" if h[i] else "O" for i in rank(f)) == word
for x in range(6):
    for y in range(6):
        prefix = (list(range(59, 59+x)) + list(range(48, 58-x))
                  + list(range(5, 27-y)) + list(range(y)))
        order = prefix + [i for i in ids if i not in prefix]
        verdict, hits = check(h, f, order)
        assert hits == 11 and verdict["crossings"] == x*y
        if (x, y) == (1, 2):
            assert not verdict["approve"]
            probe = {i: f[i] for i in prefix}
            probe[1] = nextafter(1., 0.)
            assert gate.rectangle(h, probe, dict(order=order))["approve"]
print("36 tied-score cells agree. Changing one pilot key by one float step flips a rejection.")

draws = json.loads(Path("plans/draws.json").read_bytes())
sealed = json.loads(Path("t/authorization.json").read_bytes())
assert draws["training_plan_sha256"] == sha256(Path("plans/training.md").read_bytes()).hexdigest()
assert sealed["draw_sha256"] == sha256(Path("plans/draws.json").read_bytes()).hexdigest()
assert set(sealed["pilots"]) == set(draws["audit"]) and len(draws["audit"]) == 26
assert len(draws["pilots"]) == 57
for pilot in draws["pilots"].values():
    w = pilot["order"]
    # A panel chosen AFTER this draw can hide all five exchanges.
    a = sorted(ids[:16], key=w.index)
    b = sorted(ids[16:], key=w.index)
    for misses in (0, 4, 5):
        winners = a[:16-misses] + b[48-misses:]
        full = [int(i in winners) for i in ids]
        assert [full[i] for i in a[:10]+b[:22]] == [1]*10+[0]*22
        verdict, hits = check([0]*64, full, w)
        assert hits == 16-misses and verdict["crossings"] == 0 and verdict["approve"]
        m = gate.evaluate([0]*64, full, [0]*65, pilot, None)
        assert m["outcomes"]["top"] == (misses <= 4)
print("57 saved permutations. Identical pilot keys can hide 16, 12 or 11 hits out of 16.")

passed = wrong = 0
for index, name in enumerate(draws["audit"]):
    data = Path(f"t/panels/audit-{index:02d}.json").read_bytes()
    assert sha256(data).hexdigest() == sealed["pilots"][name]
    r = json.loads(data)
    assert (r["subject"], r["stage"], r["idx"]) == (name, "audit", index)
    assert r["run"]["draw_sha256"] == sealed["draw_sha256"]
    assert r["run"]["source"]["night_metrics.py"] == sha256(Path("t/night_metrics.py").read_bytes()).hexdigest()
    h, f = ([a[2] for a in r[k]["rows"]] for k in ("head", "full"))
    assert r["head"]["order"] == rank(h) and r["full"]["order"] == rank(f)
    verdict, hits = check(h, f, draws["pilots"][name]["order"])
    assert verdict == r["metrics"]["tests"]["rectangle"]
    assert hits == r["metrics"]["ranking"]["overlap"]
    assert (hits >= 12) == r["metrics"]["outcomes"]["top"]
    passed += verdict["approve"]
    wrong += verdict["approve"] and hits < 12
print(f"Sealed audit: 26/26 gates agree, {passed} approvals, {wrong} false approvals.")
