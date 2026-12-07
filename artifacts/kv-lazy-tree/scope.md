# Scope of the retrieval bounds and a test for a shared profile

This note supplements [proof.md](proof.md), SHA-256
47f2aa67d95c633e72e7682057f8292ba22a873dbc7d600c8ad88c1bb675012d,
and [anchor.md](anchor.md), SHA-256
b7aba2f39cb6771313c1a2c5ce633f1670fbabfb81127650cc7ebbdcfa28107a.

## Assumptions for interpreting the bounds

- Zero missed *sample* mass permits large missed ordinary attention mass.
  Neither method by itself satisfies the deterministic K3 missed-mass rule.
  The claimed cost concerns exact retrieval through the last sampling
  request. If a call ends in exact attention, charge the fallback too.
- Reproduce the exact window and pool of the reference. Obtain its
  $V_{\max}$ over the **pool** as specified in
  [Li's proof](https://arxiv.org/html/2610.24991v1#A1).
  For an append-only expanding prefix pool one may publish the cumulative
  maximum norm after each complete block. For a disjoint pool frontier one
  may take the maximum of its maxima, handling boundary rows directly.
  Including an extra large value from the window can change a stopping
  level. A differently rounded or looser valid norm bound can also change it.
- For the loose ball example, take dyadic leaf size $B\ge2$ and use
  equally many signs in each chronological leaf. The centers and radii
  are ideal exact numbers. The example need not occur for a spatial
  partition that separates the signs.
- On the unmodified $\tau_0=1$ grid, score span at most $\Delta$ for one
  head over pool and window forces $s\ge n\exp(-\Delta)$ by summing its
  first-level hit probabilities. Hence a span bounded independently of
  $n$ prevents sublinear expected sample counts. The dispersed warm-row
  family uses unbounded span. Starting above the largest weight changes
  the pivot cost argument and the schedule.
- The asymptotics count persistent records and distinct rows. They do
  not imply sublinear heap work, numerical comparison costs, scratch
  traffic, index construction or hardware time. The probability model
  requires independent fresh draws within each call. The exact finite
  fixture checks the law for integer marks on dyadic cutoffs. A floating
  implementation needs separate outward bounds and exact decisions, or
  a separately specified finite reference rule.

## A necessary condition for the weighted extension

The extra assumption in [anchor.md](anchor.md) is testable even before
choosing any anchors. On a fixed region $R$ of $m$ pool rows put
$D_h=\sum_i w_{ih}$, $a_h=\max_i w_{ih}$ and $K_h=D_h/a_h$.
All weights are positive. Write $v_i$ for the positive scalar clock
rate, independent of the cached value vector, and $V=\sum_i v_i$,
$M=\max_i v_i$. To dominate each head pointwise with $C_h v_i$ and
inflate its mass and maximum by at most $\kappa$ requires

$$
D_h\le C_hV\le\kappa D_h,\qquad
a_h\le C_hM\le\kappa a_h.
$$

Dividing and intersecting over heads gives
$K_{\max}/\kappa\le V/M\le\kappa K_{\min}$. Consequently
$\kappa\ge\sqrt{K_{\max}/K_{\min}}$. A peaked and a diffuse head
can conflict even if they require few samples. This is a condition
on the uniform approximation guarantee. One bad root alone says
little about actual traversal cost.

## Exact best distortion on one region

There is also a sharp oracle test. It permits arbitrary positive row
rates selected for this region after seeing all its exact scores. As
such it lower-bounds distortion achievable by an indexed common profile.
Set $A_i=\max_h w_{ih}/a_h$ and $B_i=\max_h w_{ih}/D_h$. The smallest
feasible distortion is

$$
\kappa_{\rm opt}=\min_{1\le t\le m}
\max\left(1,\frac{t}{K_{\min}},
             \sum_i\max\left(\frac{A_i}{t},B_i\right)\right).
$$

To prove necessity normalize $M=1$ and let $t=V$. Then
$C_h\le\kappa\min(a_h,D_h/t)$, so pointwise domination gives
$\kappa v_i\ge y_i(t)=\max(A_i,t B_i)$. Taking a maximum and a
sum yields the two bounds $\max_i y_i=\max(1,t/K_{\min})$ and
$\sum_i y_i/t$ on the required $\kappa$. For sufficiency, for any
$t$ choose $v_i=y_i(t)$ and $C_h=\min(a_h,D_h/t)$. Domination
follows from the definition, while $\max v_i$ and $\sum v_i/t$
directly bound maximum and mass inflation respectively.
The increasing $t/K_{\min}$ meets the nonincreasing sum in
$[K_{\min},m]$. At the left endpoint the sum is at least one,
and at the right endpoint every summand is at most $1/K_{\min}$.
One can locate an optimum by bisection. Each node may have a
different optimizer. These separate tests do not check simultaneous
realization by one indexed profile.

For a four-row example take head weights $(1,1/12,1/12,1/12)$ and
$(1/4,1/4,1/4,1/4)$ with unit window pivots. Here $K_{\min}=5/4$
and $K_{\max}=4$. At $t=5/2$ both bounds equal 2. Rates $(2,1,1,1)$
and coefficients $1/2,1/4$ attain that distortion.

For $n$ rows give one head weights $(1,n^{-2},\ldots,n^{-2})$,
another constant weight $1/n$, and both exact window maxima 1.
Two orthogonal queries sharing two-coordinate keys realize these
scores. With shared uniforms the expected first union size is
$2-1/n$. Yet $K_{\min}=1+(n-1)/n^2$ and $K_{\max}=n$ for $n\ge2$.
Here $A_i=1$ and the sum in the oracle on $[K_{\min},n]$ is
$1/K_{\min}+(n-1)/t$. The optimum
$(1+\sqrt{1+4(n-1)K_{\min}})/(2K_{\min})$ grows as $\sqrt n$.
This rules out a constant distortion proof of the stated form even
with perfect knowledge of the node.

## Empirical gate

On fixed decoder groups, first compute these two oracle lower bounds
by node size from dense scores. If they are small, evaluate a
single realizable anchor, its pointwise soundness, and actual
mass and maximum inflation, charging all profile selection and
exact additive-rate metadata. If the global worst factor is large,
retain the per-size estimate $\min(n/m,2\kappa_m s)$ with $\kappa_m$
the worst factor among size-$m$ nodes. A very loose bound in finitely
many coarse nodes can be cheap. Compare the two traversals on
identical true draws and active levels, including pivot, fallback,
window, offset and scratch costs. This is an empirical gate for
the weighted sampling extension only. A literal K3 replay still
needs a separate missed-attention-mass certificate or an exact scan.
