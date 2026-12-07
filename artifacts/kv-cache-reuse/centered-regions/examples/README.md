# Centered mass certificates and archived fixed-bill comparison

The certificate checks the particular binary64 vector emitted by the reader. An exact-rational fixture reaches 4.5077984753% of weighted value RMS. The coordinate bound certifies this output at 4.5077984754%. Summing one Euclidean radius per loaded value bounds the same output at 5.9502939875%.

## Certificate

Work with one head and one common positive score scale. Every exact value class and tail row has mass `m` in its own paid interval `[L,U]`. Write `Z = Σm`, `N = Σm v`, and `Q = Σm ‖v‖²`. The ratio under test is `‖N−Zx‖/√(ZQ)`. Each unread prototype supplies paid norm endpoints. A class with heterogeneous values needs a separate representation of its variation.

For a loaded vector, use the reader's clipped midpoint `a` and `r ≥ max(a−L,U−a)`. For an unread vector, use zero as the value proxy and `U` as the nominal mass. Let `N₀ = Σloaded a v` and `Z₀ = Σloaded a + Σunread U`. Exact real arithmetic gives

```text
N−Zx = (N₀−Z₀x)
     + Σloaded (m−a)(v−x)
     + Σunread [m v + (U−m)x].
```

For coordinate `k`, the absolute value of the loaded uncertainty is at most `h[k] = Σloaded r |v[k]−x[k]|`. Its Euclidean radius is at most `‖h‖`, which also satisfies `‖h‖ ≤ Σloaded r ‖v−x‖` by the triangle inequality for vectors of absolute components. Tail rows participate on the same terms as loaded prototypes. For an unread value with norm cap `c` and `s ≥ ‖x‖`, its radius is at most `max(Uc, Lc+(U−L)s)`, since `mc + (U−m)s` is affine in `m`. Whenever `c≥s`, the upper-mass allowance `Uc` covers the whole interval.

In the checked implementation, the nominal residual covers the error of the weighted numerator reduction, the error of its nominal denominator reduction multiplied by an upper bound on `‖x‖`, and the directed residual of the actual binary64 quotient. For ordinary IEEE binary64 reductions on the supported nonempty tail, the unsigned numerator magnitude is bounded by the sum of the weights times the maximum paid value norm. The helper's reduction slack bounds the accumulated relative errors. Its `2**-600` absolute allowance covers the sum of per-operation underflows in width 128 and the supported reduction lengths. Downward sums of `L` and of `L` times the squared norm lower bounds provide the denominator `√(Z⁻Q⁻)`. A positive finite scale and a finite outward relative bound below the gate authorize each head.

The coordinate envelope depends on the coordinate system. For two loaded residual directions `(1,1)` and `(1,−1)` with equal radii `r`, the true worst loaded error has length `2r`. The coordinate box and scalar triangle both give `2√2 r`. For collinear unread values of known norm, all their possible vector errors can point the same way.

## Sharp fixtures

The first fixture pads three coordinates to width 128. Its raw tail has mass 1 and value `(−1,−1,33/32)`. Two loaded classes have values `e₃+e₁` and `e₃+e₂`, with masses in `1 ± 3/32` and `1 ± 4/32`. An unread class has mass `1/32` and norm `5/4`. These quantities emit `x=e₃`. Setting both loaded masses to their lower endpoints and the unread vector to `(−3/4,−1,0)` attains numerator residual `25/128`, mass `45/16`, and energy `6835/1024`. The squared relative error is `25/12303`. Every vector in this attaining completion is BF16-representable. The fixture supplies scalar weight intervals directly. It does not assert that a particular archived softmax head produced those intervals.

In a second fixture the tail has mass 1 and value 8. Two unread values have norm caps 2 and 1/4, with mass ranges `[1,3]` and `[1,4]`. The upper-anchor output is 1. Both masses at their upper endpoints allow residual at most 7. Masses 3 and 1 with positive unread values attain `37/4`. The lower-endpoint branch for the second class adds the required `9/4`.

## Independent enumeration

For fixed mass vector and exact paid norm magnitudes, define `F = Σloaded m v − Zx`. Worst-case unread directions give residual norm `‖F‖+Σunread m c`, attained by aligning every hidden vector with `F` when it is nonzero. For a proposed relative bound `b`, the violation function

```text
‖F(m)‖ + Σunread m c − b √(Z(m)Q(m))
```

is convex in the full mass vector. Its first term is a norm of an affine function, and the geometric mean of positive mass and energy is concave. To validate the bound throughout the box it suffices to check its corners. For an exact rational `x`, even the irrational square-root comparisons can be decided using two rational squares. The oracle uses `Fraction.from_float` on each actual emitted coordinate, and uses the known true norms from construction only in the independent audit. The reader sees the outward paid norm pairs.

For a fixed loaded realization, the unnormalized worst case over the hidden masses also has a direct finite search. Fix a direction `u` with `‖u‖=1`. Each hidden mass maximizes a linear contribution with coefficient `c−u·x`. Sorting hidden caps in descending order therefore suffices for testing the corners that put a prefix at upper endpoints. Tied caps may all take the same endpoint. This last shortcut applies to the numerator.

## Fixed-bill comparison

The three archived ledgers at `eda48b7fa944d70c9bf6cc8c53ad1610204168ba` total 122 matched calls. Replace only the older regional V component by its matched full reader's V bill. Holding all other components at their published per-call charges yields 44 wins and 78 losses. The policy's prior refinement decisions and shared lines stay in the calculation.

| Partition | Workload | Wins/calls | Paired nearest-rank p95 in percentage points |
| --- | --- | ---: | ---: |
| Development | PG-19 | 10/33 | +0.393 |
| Development | RULER | 12/33 | +0.181 |
| Earlier 32K transfer | PG-19 | 6/24 | +0.295 |
| Earlier 32K transfer | RULER | 11/24 | +0.102 |
| Further 16K/24K transfer | PG-19 | 2/4 | +0.317 |
| Further 16K/24K transfer | RULER | 3/4 | +0.025 |

For each call the counterfactual paired difference is `regional_total − full_total − (regional_values − full_values)`. Percentages use `1024 × visible_rows`, with both KV groups represented. The result describes the fixed historical decisions. A joint policy can change the key bill, the value bill, or both.

## Reproduction

The exact witnesses and fixed-bill aggregation need Python 3.9 or newer. The direct numerical check needs NumPy and the pinned prototype readers. In the commands below, `AUDIT` points at this directory, `REPO` at the baseline repository checkout, and `IMPLEMENTATION` at the directory containing `certificate.py` and `replay_joint.py`.

```sh
rtk proxy python3 -B "$AUDIT/witness_check.py" "$OUT/witness.json"
rtk proxy python3 -B "$AUDIT/screen.py" "$REPO/artifacts/kv-cache-reuse/prototype-regions" "$OUT/equal-values.json"
rtk proxy python3 -B "$AUDIT/implementation_audit.py" "$REPO" "$IMPLEMENTATION" "$OUT/implementation.json"
```

The direct numerical check exercised 24 independently generated six-head cases against every mass corner, including 1,200 head-specific corner comparisons and optimization over all unseen directions. The sharp BF16 fixture supplies another 24 corners, and the smaller-cap fixture adds four. Guards cover subnormal midpoint clipping, zero energy, zero and overflowing nominal denominators, and an overflowing nominal numerator. A forced finite mass enclosure `[0,max_binary64]` on a true mass of 1 previously let an uncaught NaN propagate through the sum. In the checked revision the actual full reader performs an additional 2,176-byte cold retry, returns `(1/3,0,…)` up to its directed floating error, and certifies all six heads. [Exact examples](witness.json) · [Numerical check and source digests](implementation.json) · [Counterfactual call receipts](equal-values.json)

The numerical record pins the source files and runtime that produced it. The checks address the vector certificate, its local failure handling, and the stated ledger repricing. Selecting and billing actual regional key/value reads on the archive has a separate replay.
