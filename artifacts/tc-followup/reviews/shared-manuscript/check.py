"""Small exact examples and audit of the recorded totals. Run from the repository root."""

from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json
import re
import runpy


base = Path("artifacts/tc-overnight")
follow = Path("artifacts/tc-followup")
draft = follow / "papers/shared.md"
assert sha256(draft.read_bytes()).hexdigest() == "d87848f5b83b4bafe59c1b5abbf2b1ca117ce1d1efe5bedc54077f92c798eba8"
links = [s for s in re.findall(r"\]\(([^)]+)\)", draft.read_text()) if "://" not in s]
for link in links:
    name, _, anchor = link.partition("#")
    path = draft.parent / name
    assert path.exists(), link
    if anchor:
        titles = re.findall("^#+ (.+)$", path.read_text(), re.M)
        assert anchor in [re.sub("[^a-z0-9 -]", "", s.lower()).replace(" ", "-") for s in titles], link
print("Local link occurrences and section fragments", len(links), sum("#" in s for s in links))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def gram(cols):
    return [[dot(u, v) for u in cols] for v in cols]


def cost(col):
    return sum(abs(t)-t*t for t in col)


assert cost((F(1, 4), 0, -F(1, 4))) == F(3, 8)
line = (F(3, 5), F(4, 5))
width = 1-F(1, 4)
skew = line[0]*line[1]*width
assert dot(line, line) == 1 and skew == F(9, 25) < width/2
assert cost(line) == F(2, 5) and 2*skew/width == F(24, 25)
assert (1+cost(line)*width/(2*skew))**2 > 2
# A 45 degree block paired with this oblique block has the maximal top
# singular value but fails the required test on the second skew pair.
assert max(width/2, skew) == width/2 and skew**3 != (width/2)**2*skew
# Matching the skew threshold is insufficient when both full Grams are invertible.
# First columns (3,3)/8 and (j,-j)/8, second product diag(1, 1/2).
for j in (0, 1):
    low, high = F(j*j, 32), F(9, 32)
    k = F(9-j*j, 64)*width
    assert k == (high-low)*width/2 and (low == 0) == (j == 0)
    assert k < high/2  # append a common zero output coordinate
assert sum(cost([F(j, 16)]) for j in range(1, 11)) == F(495, 256)
assert 10*cost([F(1, 2)]) + 20*cost([F(1, 128)]) == F(10875, 4096)
assert (F("20.05")-20)/128 == F(1, 2560) and 2*14*(15+10+10) == 980
print("Block endpoint 3/8, oblique skew 9/25, excess 2/5 above 24 beta/25")
print("Width 14 second floor 495/256, first loss 10875/4096, extra 1/2560, bits 980")

# The six-row map has the unit dependency (1,1,1,1,1,2)/3.
# Check the reflection by column inner products and the omitted row by solving it.
a = (-2, 1, 0, F(1, 2))
old = [tuple(F(i == j, 4) for j in range(4)) + (F(t, 4), -F(1+t, 8))
       for i, t in enumerate(a)]
assert all(sum(c[:5])+2*c[5] == 0 for c in old)
cols = [tuple(v-c[5]/5 for v in c[:5]) for c in old]
assert gram(cols) == gram(old) and all(cost(c) <= cost(z) for c, z in zip(cols, old))
assert sum(dot(c, c) for c in cols) == F(181, 256) < 1
x = tuple(F(t, 19) for t in (11, 1, 6, -9))
assert all(dot(x, c[1:]) == c[0] for c in cols)
rounds = runpy.run_path(str(follow / "axes/hyperplane/law.py"))["rounds"]
atoms = rounds(x, [c[1:] for c in cols])


def positive(mass):
    # Lower bound each positive square root, upper bound it for a negative coefficient.
    scale = 10**24
    return sum(b*(isqrt(q.numerator*scale**2//q.denominator) + (b < 0))
               for q, b in mass.v.items()) > 0


def check_mean(values, target):
    # The raw coefficients must cancel separately for every nonconstant radical.
    by_root = defaultdict(F)
    for value, (_, _, mass) in zip(values, atoms, strict=True):
        for q, b in mass.v.items():
            by_root[q] += b*value
    by_root[1] -= target
    assert not any(by_root.values())


def adjacent(values, target):
    assert all(t in (0, 1 if target > 0 else -1 if target < 0 else 0) for t in values)
    check_mean(values, target)
    check_mean([t*t for t in values], abs(target))


assert all(positive(p) for _, _, p in atoms)
check_mean([1]*len(atoms), 1)
for j, t in enumerate(x):
    adjacent([u[j] for u, _, _ in atoms], t)
for i, c in enumerate(cols):
    for j, t in enumerate(c[1:]):
        adjacent([v[i][j] for _, v, _ in atoms], t)
    adjacent([dot(u, v[i]) for u, v, _ in atoms], c[0])
losses = tuple(sum(map(cost, cols[k:k+2])) for k in (0, 2))
assert losses == (F(339, 320), F(191, 256))
print("Rank four atoms and shared states", len(atoms), len({u for u, _, _ in atoms}))
print("Attained entrywise losses", *losses)

# Distinct switch ratios 7, 1, 1/7 with a tie at 1. Check all endpoint choices.
pairs = [(1, F(1, 7), F(2, 5)), (F(1, 14), F(1, 14), F(4, 13)),
         (F(1, 14), F(1, 14), F(4, 13)), (F(1, 49), F(1, 7), F(6, 25))]
whole = [(sum(z*b*w for z, (_, b, w) in zip(bits, pairs)),
          sum((1-z)*a*w for z, (a, _, w) in zip(bits, pairs)))
         for bits in product((0, 1), repeat=4)]
price = sum(min(a, b)*w for a, b, w in pairs)
assert min(sum(p) for p in whole) == price
ties = sorted({b for b, a in whole if a+b == price})
assert ties == [F(2, 35)+h*F(2, 91) for h in range(3)]
assert (ties[0]+ties[1])/2 not in ties
print("Price-one contact ceilings among the sixteen whole assignments", *ties)

# Inspect small metadata and receipts only. Do not rebuild any measured curves.
census = json.loads((base / "reports/census.json").read_text(), parse_float=Decimal)
audit = json.loads((base / "reviews/census/check.json").read_text())
rows = census["projections"]
tiles = [r["tiled"] for r in rows]
assert len(tiles) == 168 and all(t["completed"] for t in tiles)
assert sum(t["blocks"] <= 16 for t in tiles) == audit["precheck"] == 120
assert sum(t["count"] > t["mixed_count"] for t in tiles) == audit["tile"]["projections_with_unsupported"] == 37
assert sum(t["count"] - t["mixed_count"] for t in tiles) == audit["tile"]["unsupported_points"] == 158
assert all(r["w_bits"] == r["m"]*(4*r["d"]+16) and r["x_bits"] == 64*(8*r["d"]+16)
           for r in rows)
saved = {"k_proj", "v_proj", "up_proj"}
separate = sum(r["w_bits"]+r["x_bits"] for r in rows)
fused = separate-sum(r["x_bits"] for r in rows if r["name"] in saved)
assert (separate, fused) == (8*195271680, 8*191133696)
private = json.loads((base / "reports/private.json").read_text())["rows"]
banks = json.loads((base / "shared/fused/stack.json").read_text())["banks"]
assert [r["pos"] for r in private if r["allowed"] == ["00", "11"]] == [0, 1, 2]
assert len(private) == 168 and all(len(r["allowed"]) == 4 for r in private[3:])
assert len(banks) == 96 and [i for b in banks for i in b["ids"]] == list(range(168))
assert banks[0]["bank"] == "b00_qkv" and banks[0]["ids"] == [0, 1, 2]
assert 8*sum(b["activation"] for b in banks)+sum(r["w_bits"] for r in rows) == fused
for b in banks:
    for policy, points in b["curves"].items():
        for _, _, actions in points:
            assert all(word in private[i]["allowed"] for i, (word, _) in zip(b["ids"], actions, strict=True))
            assert policy == "separate" or len({word for word, _ in actions}) == 1
stops = {r["pos"] for r in rows if not r["row"]["completed"]}
assert stops == {r[0] for r in audit["row"]["work_stops"]} and len(stops) == 7
folder = follow / "frontier"
setup, *times = [json.loads(s, parse_float=Decimal) for s in (folder / "timing.jsonl").read_text().splitlines()]
assert sha256((folder / "run.py").read_bytes()).hexdigest() == setup["driver"]
snapshot = sha256((base / "SHA256SUMS").read_bytes()).hexdigest()
receipts = {}
for t in times:
    name = t["case"]
    raw = (folder / "receipts" / (name+".json")).read_bytes()
    assert sha256(raw).hexdigest() == t["sha256"] and t["status"] == "complete"
    record = json.loads(raw)
    assert record["case"] == name and record["driver"] == setup["driver"]
    assert record["snapshot"] == snapshot
    checksum = record.pop("sha256")
    body = json.dumps(record, sort_keys=True, separators=(",", ":"))+"\n"
    assert sha256(body.encode()).hexdigest() == checksum
    receipts[name] = record["result"]
cases = {f"row-{i}" for i in stops}
assert set(receipts) == cases | {"fused", "separate", "penalty"} and len(times) == 10
assert sum(receipts[n]["points"] for n in cases) == 784791
assert all(receipts[n]["pairs_with_tile"] <= 50_000_000 < receipts[n]["history"]["census"]
           + receipts[n]["pairs_with_tile"]-receipts[n]["tile_pairs"] for n in cases)
elapsed = sum(t["wall_s"] for t in times if t["case"] in cases)
clocks = [round(t, 3) for t in (census["capture_s"], census["times"]["cost_s"], elapsed)]
assert clocks == list(map(Decimal, ["24.682", "45.045", "40.081"]))
penalty = receipts["penalty"]
delta = [round(F(penalty[k]["delta"])*100000) for k in ("minimum", "maximum")]
assert delta == [2096446, 17876635] and penalty["minimum"] == penalty["tail"]
print("Recorded tile prechecks, completions, projections with unsupported points", 120, 168, 37)
print("Recorded row completions and follow-up points", 161, 7, 784791)
print("Logged seconds for capture, table construction and seven additional cases", *clocks)
print("Separate and fused bytes", separate//8, fused//8)
print("Recorded deterministic extrema", *(Decimal(x)/100000 for x in delta))
