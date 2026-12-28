# Checking a C2 rounding path with integer residuals

The [offline verifier](../scripts/audit_tc_c2_directional.py) independently reconstructed all **86,016 codes** in the [development](../artifacts/tc-decision-sprint/c-dev-audit.jsonl) and [held-out](../artifacts/tc-decision-sprint/c-holdout-audit.jsonl) panels. Every interval lay strictly inside one rounding cell. All six code digests matched the FP64 full-Gram references recorded by the [directional replay](../scripts/replay_tc_c2_directional.py). Floating point supplies candidate solves. Integer arithmetic checks their residuals and decides which codes follow. An inconclusive test stops that row and suppresses the final digest.

Each panel uses 248 activation rows, 896 columns and the first 16 output rows. Layers 4 and 20 were held out. The table gives a lower bound on the smallest distance from an interval to a finite cell boundary, an upper bound on the largest radius, and one separate audit time on Spark. Bounds are in grid steps, rounded outward. The two extrema can occur at different decisions.

| Layer | Panel | Minimum distance ($10^{-6}$) | Maximum radius ($10^{-9}$) | Audit (s) |
| ---: | --- | ---: | ---: | ---: |
| 12 | Prose | 80.296 | 0.114 | 6.573 |
| 12 | Code | 68.302 | 0.104 | 6.663 |
| 4 | Prose | 51.013 | 0.055 | 6.521 |
| 4 | Code | 71.505 | 0.087 | 6.584 |
| 20 | Prose | 36.920 | 1.278 | 6.544 |
| 20 | Code | 2.894 | 1.163 | 6.579 |

The six checks took 39.464 seconds in total with Python 3.12.3 and NumPy 2.2.6. This measures the verifier from input conversion through code hashing, including proposals and residual checks. It excludes file loading, input hashing and comparison with the [development](../artifacts/tc-decision-sprint/c-dev.jsonl) and [held-out](../artifacts/tc-decision-sprint/c-holdout.jsonl) replay receipts.

## One certificate for each conditional solve

Use the [C2 rule](../records/9a1d31be-45fe-459c-9d3d-ae931769cb55.md) with the [fixed grid and damping](../artifacts/tc-decision-sprint/plan.md). Decode the activation matrix as $X=A/S$ with $A$ integral and $S$ a positive power of two. Let $C=50d$, $E=\sum_{ij} A_{ij}^2>0$. The exact damping is $E/(C S^2)$. For one raw weight row write its entries as integers $b_i$ over a common denominator. The grid weights are $w_i=3 b_i/W$ where $W=\max_i |b_i|$ or $1$ for a zero row. This includes the exact division by the maximum even when the result has no finite binary representation.

Write $a_j$ for column $j$ of $A$, $F$ for the frozen prefix, $T$ for the remaining suffix starting at $j$, and

$$
p=\sum_{i\in F}a_i(W q_i-3 b_i),\qquad
B=E I+C A_T A_T^\top .
$$

The conditional objective in the free residual $z$, after multiplication by $S^2$ and omission of constant terms, is

$$
\|p/W+A_T z\|^2+(E/C)\|z\|^2.
$$

Its unique minimizer is $-C A_T^\top B^{-1}p/W$, by substitution in the normal equations. Thus with $y=C B^{-1}a_j$ the scalar to round is $v=(3 b_j-y^\top p)/W$. This is the [sample-space identity](signed-suffix-rounding.md) for the same damped objective.

**Residual bound.** Take any integer vector $h$ and integer $D>0$. Compute

$$
r=B h-C D a_j,\quad P=\|r\|^2\|p\|^2,\quad
c=3 b_j D-h^\top p,\quad N=D W .
$$

Since $B\succeq E I$, we have $h/D-y=B^{-1}r/D$ and hence

$$
\left|v-\frac{c}{N}\right|^2
\le \frac{P}{E^2 N^2}.
$$

The bound requires no estimate of the forward error of a factorization. The verifier proposes an approximate solution of $(\lambda I+X_T X_T^\top)u=x_j$ by a reverse rank-one inverse sweep. If the returned doubles have common dyadic representation $u=h/H$, set $D=H S$ because the desired solution in the integer coordinates is $u/S$ for an exact solve. The verifier rebuilds $B$ independently, starting at $E I$ and adding $C a_j a_j^\top$ in reverse column order. A poor proposal can spoil coverage.

**Decision.** Round $c/N$ to nearest with even ties and clip to $[-3,3]$, obtaining $q$. Let $g$ be the smaller of $2c-(2q-1)N$ and $(2q+1)N-2c$, omitting the first at $q=-3$ and the second at $q=3$. The center is $g/(2N)$ from its nearest finite cell boundary. Accept if $g>0$ and

$$
(E g)^2>4P.
$$

If $g=P=0$, the value is an exact tie and the center code is also correct. A positive radius merely touching a boundary fails the strict test. Initially $p=0$, so the first decision always follows directly. After each success update $p\gets p+a_j(Wq-3 b_j)$. Induction keeps the prefix and moment identical to those of the exact path. All quantities used in the comparisons are unbounded Python integers or exact rationals.

## Example and boundary

For $X=(1,1,0)$ and raw weights $(1/4,3/8,3)$, the first code is zero. At the second step $p/W=-1/4$, $C=150$, $E=2$, $B=152$ and $y=75/76$. The true scalar is $189/304$. Even the coarse proposal $h/D=63/64$ gives center $159/256$ and radius $3/64$, strictly inside the cell for $1$. A zero proposal instead gives center $3/8$ and radius $75/4$. It would pick the wrong code without the residual test.

For $X=I_3$ and weights $(1/2,-3/2,3)$, the second scalar is exactly $-3/2$. The first moment is nonzero but orthogonal to the second key. A small nonzero key residual gives positive radius and the norm bound cannot establish the tie. Replacing the second column by zero permits an exactly zero key, resolving it. This example distinguishes failure of the sufficient test from a demonstrated disagreement.

## Reproduction and scope

Run with Python 3.10+ and NumPy. Supply the pinned NPZ files from the original capture and the held-out layers in `$DEV` and `$HELD`.

```sh
python3 -B scripts/audit_tc_c2_directional.py --self-test
python3 -B scripts/audit_tc_c2_directional.py \
  --trace "$DEV/calibration_in_p0.npz" "$DEV/calibration_shift_p0.npz" \
  --manifest artifacts/tc_spark_trace_manifest.json \
  --replay artifacts/tc-decision-sprint/c-dev.jsonl
python3 -B scripts/audit_tc_c2_directional.py \
  --trace "$HELD/calibration_in_layer4.npz" "$HELD/calibration_in_layer20.npz" \
          "$HELD/calibration_shift_layer4.npz" "$HELD/calibration_shift_layer20.npz" \
  --manifest artifacts/tc-decision-sprint/c-capture.json \
  --replay artifacts/tc-decision-sprint/c-holdout.jsonl
```

The self-test checks 270 enclosures and complete code banks against direct [rational feature-space solves](../scripts/exact_tc_c2_schur.py), including four singleton ties. It also exercises an incorrect trial, boundary contact, clipping, the smallest subnormal and the largest finite binary32 value. A matched receipt compares input SHA-256, dimensions and the row-major signed byte code digest. Matching digests rely on the usual file-integrity assumption and on the replay having recorded its outputs faithfully. The replay itself compares each returned bank and each screened prefix with its reference.

This is a full-input audit of the observed outputs. It does not establish that an FP64 sketch by itself encloses the exact answer on other inputs, or that any screen's guard is uniformly sound. Its reverse checks take $O(d n^2)$ integer operations and its forward checks $O(m d n)$ for $n$ activation rows and $m$ output rows, with $O(n^2+nd+md)$ stored numbers in addition to the loaded arrays and floating proposals. These are arithmetic counts. Integer widths and the cost of the extra full-input pass matter. The validation time is separate from the [frozen timed methods](../artifacts/tc-decision-sprint/freeze.md).

A follow-up for [C2a](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md) is whether storing rounded prefix coefficients with an outward error bound per column can keep the same decisions while avoiding activation reads during screening. Building and checking such a summary would need its own cost comparison.
