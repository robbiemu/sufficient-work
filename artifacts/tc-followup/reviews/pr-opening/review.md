# Scope of the proposed PR opening

**Internal AI check only. Supported at revision `93faf022159f7bb2e5a7be19eef32882c0a7ca3c88b39558f89e1c6d2ee816f0`.** The [revised opening](../../reports/pr-text.md) states the norm and transform assumptions, identifies the required loss pair, and gives the calibration dimensions and side information. The [initial copy](../../reports/pr-text-first.md) and [intermediate copy](../../reports/pr-text-second.md) preserve the wording reviewed.

The 14, 31 and 62 caps concern one approval decision per fixed panel under the stated coverage obligations. The resident savings refer to two model sizes. All eight chosen rankings met the Kendall target. The independence comparison holds the actual factors fixed as width grows by zero padding. The linked proof uses expected squared Frobenius loss. [Selection and timing audit](../front-page/review.md) · [Dependence audit](../dependence-article/review.md)

The correction identifies the score omitted from the [original record](../../../../records/61acb62a-c45b-49d2-89b0-60123d6ac48a.md). The [archived scorer](../../../tc-overnight/t/theory/query_sweep.py) rounds the four quotients individually before exact interpolation and the strict zero cutoff. Two archived rows reproduce an exact zero and a binary64 parameter with opposite signs. The 1,165 differences count requests among the original 31,440. Binary32 agreement applies to exact interpolation on the 104 paths. The original single-use comparison includes setup after acquisition. [Score census](../../affine/README.md) · [Earlier replay](../old-replay/review.md)

In each of the four winning libraries, the required second entry lies strictly above a competing chord at the same second loss. Row zero wins the pure second-loss comparison. The earlier [address review](../address-bit/review.md) supplies minimax optimality for both service rules on both fixed stacks. The two calibration bounds use one packet across all rational ceilings and worst-case fixed or prefix-free length. The [outside-review requirements](../../../../CONTRIBUTING.md#map-and-editorial-review) still apply to any successor record.

<details>
<summary>Reproduce the local checks</summary>

From the repository root, with Python 3 and its standard library. These checks use saved inputs and earlier reviews. No timings or model runs were repeated.

```sh
d=artifacts/tc-followup/reviews/pr-opening
shasum -a 256 -c --status "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B - <<'PY'
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
import gzip
import json
import re

x = Path("artifacts/tc-followup")
old = Path("artifacts/tc-overnight/t")
draft = x / "reports/pr-text.md"
links = re.findall(r"\]\(([^)]+)\)", draft.read_text())
local = [s.split("#")[0] for s in links if "://" not in s]
assert len(local) == 11 and all((draft.parent / s).is_file() for s in local)

def sign(values, t):
    y = (1 - t) * sum(values) / 4 + t * values[0]
    return (y > 0) - (y < 0)

for i, row, t, expected in [
    (0, 35, F(1888660894898697007, 1902742880686461107), (0, 1)),
    (4, 12, F(21685473444501, 1 << 45), (1, -1)),
]:
    panel = json.loads((old / "panels" / f"final-{i:02d}.json").read_bytes())
    four = json.loads((old / "four" / f"four-{i:02d}.json").read_bytes())
    z = sqrt(panel["full"]["rows"][row][0])
    dots = four["dots"]["full"][row][1:]
    assert (sign([F(d / z) for d in dots], t), sign(list(map(F, dots)), t)) == expected

census = json.loads((x / "affine/audit.json").read_bytes())
group = census["categories"]["original"]
assert (len(census["paths"]), group["requests"], group["changed"]) == (104, 31440, 1165)
assert sum(p["binary64"] for p in census["paths"]) == 3079

for stack, triples in [
    ("separate", [(4158, 4174, 4283), (11540, 11815, 11969)]),
    ("fused", [(4225, 4279, 4404), (11624, 11739, 11909)]),
]:
    needed = {0, *(i for triple in triples for i in triple)}
    with gzip.open(x / "frontier/tables" / f"{stack}.txt.gz", "rt") as table:
        rows = {i: tuple(map(int, line.split()[:2])) for i, line in enumerate(table) if i in needed}
    for left, winner, right in triples:
        (a, b), (c, d), (e, h) = rows[left], rows[winner], rows[right]
        assert rows[0][0] < c and a < c < e and d * (e-a) > b * (e-c) + h * (c-a)

m, k, g = 4864, 896, 76
assert 2 * (1038 + 488*g) + (factorial(g)-1).bit_length() == 76622
ceil_log_k = (k - 1).bit_length()
assert 2 * (1046 + (32*m-1).bit_length() + 2*ceil_log_k + g*(517+2*ceil_log_k)) == 83792
print("Opening scope checks passed")
PY
```

</details>
