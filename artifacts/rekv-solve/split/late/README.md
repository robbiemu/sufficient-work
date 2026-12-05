# A sufficient test for a cheaper last read

This is an exploratory replay on the previously used expanded panel.
The wrapper saves reads against two fixed plans with equal prefix truncation.
A fixed permutation achieves the same operand savings with lower decision traffic.

## Decision and evidence

Continue the original 128-action fixed order unchanged until it would
issue at least two actions during a replan. Consider only closed pages
in the union of that batch and its reserved pool, if there are at most
16. Compute the prospective upper bound below for reading only K.
If a candidate qualifies, take the lowest bound with page index
breaking ties and run the actual compact guard. Otherwise continue
unchanged. The prospective bound certifies each accepted read in advance. Each action costs
10,880 bytes, the minimum price of any action. The invariant is
pointwise in **operand traffic**. After a shared failing checkpoint
even a passing fixed prefix must pay at least one action. A rejected
offer leaves the order unchanged. Extra decision traffic can cost more.

All 17 of 128 groups with a replan in any of four fixed orders were
replayed, checking IDs and charges against the original receipts.
Only four group/order pairs triggered. Each had one trigger in its
last batch. We checked every earlier possible fixed prefix offline,
keeping the issued checkpoints of prior batches and truncating only
the terminal batch. The checks of hidden alternatives and the dense
reference happen after selection.

| Order | Group | Fixed batch | Single K choice | Prospective upper | Issued | Saving versus cheapest passing prefix |
|---|---:|---|---:|---:|---:|---:|
| snapped +25 | 11 | K763, K852 | 143 | 0.04987828 | 0.04983416 | 0 |
| snapped +25 | 65 | K177, K325 | 325 | 0.04986940 | 0.04975452 | 10,880 B |
| virtual pool 4 | 67 | both 628, K635 | 624 | 0.04945540 | 0.04939387 | 5,504 B |
| snapped +50 | 113 | K57, K347 | none | — | — | 0 with equal truncation |

Group 65 is RULER seed 06, layer 0, KV group 0, position 32635.
The maximum pressure after 227 actions is 0.0500345622. The forecast
prefers K177 (0.04986609) to K325 (0.04987825). K177 would give
0.0500052954 and fail. The first passing prefix takes 229 actions
and 3,251,072 operand bytes. The qualified K325 gives 228 actions
and 3,240,192 operand bytes. Independent directed dense error is
below 0.001169. The other two accepted outputs have errors below
0.001056 and 0.011349, respectively.

Bill two 128-byte coefficient lines per candidate in case its record
straddles a boundary, one line for query-independent key and value
residual maxima and two for writing and reading a status. Compute
maxima while sealing, with a separate saved header. Keep the current
checkpoint and the seven dual sums resident during the check. A
separate state transfer would add 8,192 bytes per trigger. No latency
or physical memory claim is made. The original charges remain intact.

| Fixed order | Original 128-group charge | Extra decision bytes | Wrapper charge | Net saving over this order with free final prefix truncation on both sides |
|---|---:|---:|---:|---:|
| lpsn1~25:128 | 1,144,824,480 | 2,304 | 1,144,805,024 | 8,576 |
| lpsn1~50:128 | 1,144,832,160 | 896 | 1,144,833,056 | −896 |
| lpsn1~75:128 | 1,144,892,240 | 0 | 1,144,892,240 | 0 |
| lpvn4:128 | 1,144,823,360 | 1,152 | 1,144,808,128 | 4,352 |

The last column grants the same ideal prefix stop to both sides on
unchanged paths. If only the fixed comparator can truncate after a
rejected offer, the +50 gap is −11,776 bytes instead. The +75
case is a diagnostic comparator from an already examined panel.

**Stronger control.** On a multi-action replan, take the last planned
K singleton first and check. This fixed permutation uses no observed
correction to choose a page. It takes K852, K325 and K635 on the
three positive cases. Each succeeds on that first action, with the
same operand and checkpoint cost and no extra decision traffic.
Thus +25 with this permutation costs 1,144,802,720 bytes. It wins
over the wrapper by 2,304 bytes. It is a post-hoc control and can
waste a checkpoint, as the failure of K347 on +50 illustrates.
Snapped +50 and +75 already reach 3,240,192 operand bytes on group
65 with one fewer checkpoint. No claim of an advantage over the
stronger class of forecasts is supported.

## Prospective bound

Use the signed split reader's fixed pivot, six heads and unretained
exact weights. For one head let \(z,n,a,b,e,d\) be its current
compact mass, numerator, remaining numerator and mass bounds,
arithmetic allowance and cumulative weight bound. Let \(V,U\)
be its value scale lower bound and row upper bound. For the
candidate page let \(A,B,C\) be its key numerator, key mass and
value coefficients. Write \(r,s\) for global upper bounds on
the residual-value maximum row norm and the larger of that norm
and its operator norm, from the existing seal geometry.

The following conditions are checked before offering a read.
Inputs have \(\max|q|\le128,\max|K|\le512\), \(1\le V\le U\le128\),
\(U/V\le2,\ 0\le r\le s\le U,\ 1/2\le z\le2^{64}\). Normalized
current bounds \(a/(Vz), b/z\) are at most four, \(e/z\le.01,\ d/z\le16\)
and the current output norm divided by \(V\) is at most two.
With \(\alpha=A/(Vz),\ \beta=B/z,\ \gamma=C/(Vz)\), all three
are below .1. The contract assumes the original sealed coefficients
and signed checkpoint enclosures are valid, IEEE binary64 and
binary32 RN arithmetic and valid directed norm/exp primitives.

Use \(P=2^{-29}, L=2^{-21}\), \(h=U/V\), and define
\[
 W_0=d/(4z)+\beta,\quad E=2^{-18}W_0+P,\quad W=W_0+E .
\]
The initial \(d\) includes four times the proxy mass. Thus \(zW_0\)
bounds the page's real mass. Its exact-key measured upper weights
have sum at most \(zW\) and total enclosure width at most \(zE\).
In the inherited score routine the maximal absolute product sum
bound is \(2^{23}\), the summation allowance is \(2^{-41}\), and
the scale is below .089. Each directed logit endpoint is within
\(2^{-21}\) of the true logit, including the ordinary binary64
dot error (\(<2^{-45}\) relative to the absolute product sum),
inverse-square-root bracketing and subtraction of the fixed pivot.
The exp interval has relative width below \(2^{-18}\) after that
perturbation, plus \(2^{-900}\) per row. This uses the inherited
table and degree-seven Taylor bounds with a \(2^{-45}\) polynomial
pad and a relative table/product error below \(2^{-40}\) in the
normal range. Tiny tails fit the absolute allowance. Overflow is
excluded by the mass cap for this candidate.

Let \(u,w\) be proxy and true exact-key weights. The inherited
coefficients give \(\|w-u\|_1\le B\) and
\(\|V_{\rm real}^{\mathsf T}(w-u)\|\le A\). The disturbance
through proxy values is therefore bounded by both \(UB\) and
\(A+rB\). Including upper-weight error and compact update loss,
upper bounds on mass and numerator movement, in \(z,Vz\) units,
are
\[
 D_z=\beta+E+L,\qquad
 D_n=\min(h\beta,\alpha+r\beta/V)+h(E+L).
\]
The replacement value coefficient has upper bound
\[
 C'=(1+2^{-9})[\gamma+(s/V)(\beta+E)].
\]
Indeed each branch of the initial row/operator minimum increases
by at most \(s\) times the weight perturbation in one-norm.
The factor covers outward weight norms, products and both tape
roundings to 20 and 10 fraction bits. Absolute subnormal losses
are charged below.

The prospective arithmetic mass allowance, in current \(z\) units,
is bounded by
\[
 H=e/z+E+L+2^{-28}(d/z+3W)+P .
\]
The reduced numerator and mass bounds including arithmetic are
\[
 A_* = a/(Vz)-\alpha-\gamma+C'+P+hH,\qquad
 B_* = b/z-\beta+P+H .
\]
Subtract lower endpoints. The code inflates upper endpoints at
every non-exact elementary operation. For the hidden update,
the sums of absolute weights in the two page contributions are
below \(9z\). Binary64 dot and signed add/subtract errors are
below \(2^{-40}z\) for mass or \(2^{-40}Uz\) in vector norm,
by the termwise reduction inequality with at most 36 factors.
Before compacting, mass is below \(1.11z\) and numerator norm
below \(2.2Uz\). Their binary32 perturbations cost less than
\(2^{-22}\) in their respective units. The stored loss uses
\(1+2^{-27}\) and a directed norm. These costs fit \(L\)
for both perturbation and loss reporting. For each scalar
bookkeeping expression, inherited 128-coordinate norm slack is
at most \(2^{-40}\) relative (plus subnormal terms), one-page
sum slack below \(2^{-45}\), and all normalized operands
are below 32. The additive \(P\) pads absorb the outward
bookkeeping, interval evaluation and issuance overestimates.
In particular the scaled norm square is normal when nonzero,
and the double upward rounding of its square root makes the
square check succeed.

Let \(p=\operatorname{RN}_{64}(n/z)\) and \(Y\ge\|p\|/V\).
The new center in \(V\) units is within
\[
 R=P+[D_n+(Y+P)D_z]/(1-D_z)
\]
of \(p/V\) by the quotient identity. Write \(T=Y+R\). For a
bound \(c\) on the new normalized rounding error, the prospective
issued pressure is at most
\[
 c+\frac{A_*+B_*(.05+T+c+P)}{1-D_z}+P .
\]
Here the new output norm is at most \(T+c\). Test against
\(.05-P\) to cover the downward-rounded tolerance in the
original issue routine.

## BF16 rounding without guessing the new output

For \(0<\lambda\le1\), the function
\(\operatorname{dist}(t,\mathrm{BF16})^2-\lambda(t-p_j)^2\)
is convex between consecutive BF16 midpoints. Its maximum is
at a midpoint, where the distance is the local half-spacing.
Take a nonnegative upper bound \(\phi_j\) on the maximum.
Use the reflected nonnegative center \(|p_j|\), which covers
negative perturbations by symmetry. In each binade the best
midpoint is the closest to the center. It suffices to test
the center binade and its two neighbors. Outside them a
midpoint \(m\) is at least \(|m|/2\) from the center, while
its half-spacing is at most \(|m|/256\). These midpoints
contribute at most zero for the tested \(\lambda\ge2^{-12}\).
Subnormal cells fit the separate \(2^{-252}\) square floor.
The search need only cover the bounded range of future centers.

Summing gives
\(\sqrt{\sum_j \phi_j/V^2+\lambda R^2}\) for the BF16 nearest
distance in normalized units. Minimize over powers \(2^{-12},2^{-10},
\ldots,1\), the old rounding discrepancy plus \(R\), and \(2^{-8}T\).
Add \(2^{-22}T+P\) for subnormals, division and preliminary binary32
rounding. The latter can increase the nearest-lattice discrepancy
by at most twice the perturbation before rounding. The midpoint
calculation uses exact power-of-two scaling, integral nearest
indices, upper half-spacings and lower gaps.

## Reproduction

Rebuild the [expanded eight-prompt panel](../../README.md). The
replay loads the checked-in calibration receipt and selects its 17
groups with multiple plans automatically. It compares reconstructed
byte counts and action digests with the receipt before comparing
qualifying singletons, fixed prefixes and the last-K-first permutation.
The exact BF16 returns on the accepted paths are checked independently
using integer dot products and decimal exponential enclosures.

```sh
python3 -B artifacts/rekv-solve/split/late/replay.py "$expanded" > late.jsonl
```

The [saved replay](results.jsonl.gz) includes initial and final
pressure, operand and decision traffic, prefix checks, order choices
and exact dense references. The raw inputs are pinned by the expanded
manifest. The sufficient inequality applies to the directed K-only
chooser in [guard.py](guard.py), for the checked input ranges above.
This is an exploratory CPU replay on reused data.
