# Independent check of the fixed-point tables

**Supports the eventual constants, the switches away from the joint transition, and the amplitude table.** I found no material error in these claims in [positive-fixed.md](../../shared/theory/positive-fixed.md), lines 1–63 and 81–264. The joint transition and its exact-first estimates are outside this review. This is a Codex proof and replay review on base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [input hashes](inputs.sha256) identify the exact evidence, including the manuscript, the supplied checker and its output.

The [four-draw contract](../../shared/theory/positive-vectors.md#contract) is essential. Three binary fields cost three bits per draw in total. All sixteen signed entries share one scale and cost $16b$ bits once. The books stay fixed, computations are exact and coins are available only to encoders. The result supplies sharp finite-precision bounds for this instance of the [GF question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The general distortion question and optimization with unequal entry widths remain open.

## What the table gives

Use the manuscript's notation $K=2^{b-1}$, $T=4^d$, $\alpha=K/T$, $Q=2T^2 B$ and $C=1565/7252$. The integer $E$ is the sum of the four nearest first squared errors in units of $1/T^2$. The entries below are successive values of $2^{2b}\min D_1$, beginning at zero budget. At equality the new value applies. The definitions of $Q_4,Q_7$ are in the [budget statement](../../shared/theory/positive-fixed.md#exact-budgets-up-to-any-fixed-distance-below-the-joint-cutoff).

| Format | Width | Values | Switches in $Q$ |
| --- | --- | --- | --- |
| Two's complement | Odd | 8, 7, 4 | $9,Q_4$ |
| Symmetric | Odd | 10, 8, 7, 4 | $2,Q_7,Q_4$ |
| Two's complement | Even | 4 | None |
| Symmetric | Even | 8, 4 | 1 |

These values apply eventually over all splits, uniformly for $0\le B\le C-\delta$ with fixed $0<\delta<C$. They also hold at the stated balanced split for local encoders through $C$. For odd widths, allowing both endpoints moves the first switch from $Q=9$ to $Q=8$.

## Assignments and coins

With $D_1\to0$ each separated first label needs a close cell. All four are used, so each draw misses its designated cell with probability $O(D_1)$. The nearest second choice within the designated row therefore has mean loss at most $B/(1-O(D_1))$. I minimized the mixed second loss by projecting each used word's stacked targets onto its two column vectors for every one of 16 mixed placements and 16 binary assignments. The exact minimum is $C$. Invertibility at every mixed placement gives continuity of these finite least-squares costs. This excludes even varying mixed assignments below $C-\delta$. Locality forces the two lows together through their common row marginal.

For pure tables let $D$ be the low row difference, $P$ the first low row and $H_2$ the second high row. For fixed $\alpha$, bounded $E$ and $B\le C$, the manuscript's basis identity and low error projection give
$$
 \nu=Dw/T\ge 2(1-\sqrt B)-o(1)>1,
 \qquad |V_2|(1-\sqrt B)/\alpha^2-o(1)\le |t|\le\sqrt{10E}.
$$
These bounds rule out the reversed order in the cases used. The missing $H_2 w/T$ diverges, so the high word differs from $w$. Its prediction in the low row either escapes or has all bounded subsequential limits on the diagonal. Each target is at least $\sqrt2$ from that line. The designated distances are at most $\sqrt{2C}+o(1)$ and the targets are $\sqrt5$ apart. Thus even a joint choice across rows cannot lower the designated second losses. The first and second minima coexist in a local table because the source inputs distinguish each required choice. This explains why coins cannot fill the gaps between integer numerators. Changing decoder books with a coin would invalidate this argument.

## Finite and diverging determinants

I checked the small-determinant reduction separately. For $E\le7$ at $\alpha=1$, the integer $m_0=|t|$ is at most 8. The low word bounds give $0\le y_i<m_0$ and $\|y\|_1\ge6$ after sign normalization. A zero coordinate would force $\|b_0\|^2\ge36>5E$. Thus $4\le m_0\le8$. Evaluating the three minors at 0 and 1 and eliminating the scale gives $\max J=67$ over 2,684 error tuples. At $J=0$ we have $m_0\le6$. For $\Delta>212$ and $m_0\le5$, the largest possible bound on $|D_i|$ is $5/6+(3+35/6)4/213<1$. At $m_0=6$ the analogous upper bound $1+50/213<2$ forces both integer coordinates to equal the sign of $t$ to give $Dy=t$. Because $7-6s/t>0$ and $y_2>0$, the first limiting high entry then exceeds 1. This verifies the bounded cutoff.

The [independent checker](check.py) then skips the $J$ filter. From $D=(s-7t/6)P^*+(t/6)H_2^*$ with stars denoting the limiting rows divided by $T$, integrality gives $|D_i|\le13$. For each such row $D=(i,j)$ satisfying $Dy=t$, solve
$$
 x_1=(s y_1+j\Delta)/t,\qquad x_2=(s y_2-i\Delta)/t.
$$
The original slots $x,2x+y$ now determine each matrix row directly. For each $\Delta\le212$, exponents 8 through 219 include all eventual residues of $4^d$ since the power-of-two factor has vanished and the remaining period is at most 212. The checker bounds the constant part of every entry numerator by less than $4^8$, making the cap tests stable at the sampled representatives. Of 498 candidate systems before error matching, the same 16 possibilities survive. At determinant 67 the case $y=(5,1)$ requires both high entries to hit their endpoints and limiting second loss at least $9/100$. The others need at least $25/144>4/25$. For determinant 32 the sole mean that can compete is 3. Its equation $3w_1-5w_2=96$ gives the extreme $w_1=-T+s_0$ and exactly $Q_4$.

For diverging determinants at $E\le7$ and $\alpha=1$, the cap and $\nu>1$ force $D=(1,1)$ after signs, with both low word coordinates of order $T$ and positive. The 46 signed $J=0$, $|t|=6$ tuples reduce to two by high-row integrality, the cap and positivity of $Pw/T$. The checker solves the high rows directly as $A_iP+B_iD$. Vanishing minors at zero give constant $A_i$ and affine $B_i$ in these cases. Their denominators leave just the parity of each $P$ coordinate for $4\mid T$. The second high row forces $P\ge0$ in the surviving cases, so bounded $Pw/T$ bounds $P$.

For $P=(u,v)$ ordered increasingly, $r=v-u$ divides $2T$. The symmetric cap forces $r\ge4$, and $u=0$ would give $r\mid T-2$. Projecting the low error perpendicular to $(v,v+1)$ gives the unique best pair $(1,5)$ with limiting budget $8/61$. A further unit lost from $w_1=T-1$ costs order $T^{-1}$ against rounding at most $61/(8T^2)$. The nearest second coordinate is therefore the stated $j$.

**Endpoint example.** With two's complement and budget tending to zero, the only pair here is $(0,2)$. The low matrix has rows $(0,2),(1,3)$, so exact low second output requires $(T,T)$. The other first-book column $(-T,T)$ conflicts in the first coordinate under either sign. Reducing the low word to $(T-1,T)$ costs one squared unit. In the high row the residual at $y$ is $(-2,-2)$. A competitor with bounded residual differs by a bounded vector because the determinant has order $T$ and entries are $O(T)$. Its coordinates must sum to zero, giving changes by multiples of $(-11,-20)$. Hence the high minimum is 8. This gives 9 overall, or 8 with both endpoints. The symmetric pair has the same high minimum with steps $(-22,-40)$.

## Last units and amplitude

For fixed $x,y$, the coefficient of $x$ in $w$ converges in a discrete set with spacing $1/|\Delta|$. A ratio of affine functions must then be constant. The checker tests this by equality at two arguments, imposes divisibility of $My$ and tests integrality of the other coefficient times $y$ when applicable.

* At the odd symmetric cap with $E\le9$ and second numerator at most 1, $Dw\ge2T-1$ rules out diverging determinants. For bounded ones the high word is $y$ and $\|y\|_1\ge7$. Only $a=\pm(2,-2), f=0, y=(4,4)$ survive. The high residual is divisible by four and vanishes.
* For $1<\alpha<2$ and zero second loss, all ten diverging candidates with $J=0$, $E\le3$ and $|t|\ge4$ fail integrality. The bounded cases with $E\le3$ reduce to $a=\pm(1,-1), f=0, y=(2,2)$. At the even symmetric cap the only $E=1$ candidates have unit $a$, $f=0$ and $y=(2,2)$.

In these three cases the entries of $H_2/T$ sum to $S=3/2,3,3$ respectively. Write $x+y/2=(p_*+r,p_*)$ with $r>0$ after a permutation. Divisibility of the low row values forces $r$ to be a power of two and $p_*=ra_*$ with integer $a_*$. The first entry of $H_2/T$ is $10/r-Sa_*$. In the first and last cases the leading low-word term reaches both coordinate bounds, so the strict cap and $H_2(x+y/2)=10T$ force $a_*\ge1$. The open intervals $(1/2,1),(5/4,7/4),(1,2)$ that would allow both entries below $1,7/4,2$ respectively contain no admissible value. Checking through $r=16$ suffices since $10/r\le5/8$ thereafter, with nonpositive multipliers in the middle case either giving at most $5/8$ or at least 3. The middle endpoint is achieved at $r=8,a_*=0$ with the sign of the saturated column reversed. The constructions have integer caps $T+5,7T/4,2T$ at $E=4,2,1$ respectively. Thus for fixed $\alpha>1$ the inclusive zero-budget minimum moves from 4 to 2 at $7/4$ and to 1 at 2. The strict cap requires crossing each of those two thresholds. The odd table gives the separate values at $\alpha=1$.

## Optimizing the split

A direct check also gives the needed [real cap bound](../../shared/theory/positive-uniform.md#statement) in this regime. Along any competitor with $D_1=O(K^{-2})$ the designated first predictions differ from their targets by $O(K^{-1})$. Solving on $x,y$ gives
$$
 D=O(K^{-1})P+\left(t/(TV_2)+O(K^{-2})\right)H_2.
$$
For smaller splits $\alpha\le1/2$, the missing product obeys $|H_2w/T|\le2\alpha K$. Hence $2(1-\sqrt B)-o(1)\le2\alpha^2|t|/|V_2|$, giving
$$
 4K^2D_1\ge\alpha^2 E\ge(1-o(1))\frac{18}{5\alpha^2}(1-\sqrt B)^2.
$$
At fixed width the successive values of $\alpha$ differ by a factor of four. Using $C<(93/200)^2$ leaves strict margins over 10 for odd widths at $\alpha\le1/4$ and 4 for even widths at $\alpha\le1/2$. The even bound also beats 8 as $B\to0$. For larger splits $E=0$ would force $D=0$ by independence of the first words, contradicting $\nu>1$. Thus $\alpha^2 E$ already exceeds every table value. This covers sequences with varying budgets and splits.

## Replay and boundary

The [supplied replay](../../shared/theory/check_positive_fixed.py) and [independent replay](check.py) both matched their transcripts byte for byte with Python 3.11.15. The latter checked 396 explicit book and cell combinations over $d=5,\ldots,40$. At $d=5,6$ it also minimized each designated second error over the complete integer box for every compatible sign choice by scanning one coordinate and rounding the quadratic minimum in the other. These finite checks supplement the asymptotic proof.

The eventual qualification matters. With $d=4$, $T=256$ and odd symmetric width 9, the $E=4$ construction fits at $Q_4=14450<Q_7=17341$. The large-width order $Q_7<Q_4$ fails at that width. I did not determine the smallest width where every asserted optimum holds.

Run from the project root after placing the bundle under `artifacts/tc-overnight/reviews/fixed`.

```sh
set -o pipefail
review=artifacts/tc-overnight/reviews/fixed
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$theory/check_positive_fixed.py" | cmp - "$theory/check_positive_fixed.txt"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```
