# Review of the two-level price bound

**Supported under the stated assumptions.** This internal Codex AI review covers [the pivot proof](../../axes/layer-pivots/README.md) and [the second projection](../../axes/layer-pivots/partner.md) at manifest SHA-256 e968b8a0719f215ab50b6db81b48c948645f8b0b978944e26d114a11898ec5dd. The [input hashes](inputs.sha256) pin both texts, the replay and the background results. I found no counterexample.

For positive amplitudes on orthogonal reducing planes, interior ordinary angles and no further active directions, (2) allows any number of levels within the ratio $501/500$. Estimate (3) pays for (2) when there are at most two levels on that side. Multiplicities, private widths and the opposite positive spectrum are unrestricted. The result gives all supporting prices, the exact conditionally randomized frontier and every deterministic **cost pair** on its declining part, including limits. In the four-plane example, planes 1 and 3 both have two amplitudes above their respective minima. The [single-threshold result](../../axes/column-coupling/README.md) leaves that configuration open.

## Checking the pivot inequality

I use the notation of (1)–(7). Relative to $u_i$ and the perpendicular $t_i$ for which $v_i=c_i u_i+s_i t_i$, one has $d_i=w_i u_i+(s_i-c_i)t_i$. The columns in the two projections of $G_s$ are the upper $v_i$ on one side and the upper $z_i$ together with the lower $u_i$ on the other, before applying $R^\top$. Both families are orthonormal. The strict overshoots of $G_0$ form a matching. Every subset still has a signed mask with row Gram equal to its coordinate projection. The [compression argument](../../reviews/dual-price/matching.md) therefore applies at every level even when a retained summand changes sign. Each pivot receives one duration, so the cuts are nested.

A signed pivot with $L\le b_-$ uses at most $b_-(g-1)$, strictly less unless $L=b_-$. At larger pivots the weighted credits sum to at most the total credit since each column is used at most once. Every ordinary entry has at most one column share and one row share. These sum to at most its slack. For $T\ge L-b_->0$, the difference $(2-g)^2-(2-g^2)=2(g-1)^2>0$ makes the dual tail estimate strict. In the remaining case $T<L-b_-$ normalize $L=1$.

The identity (5) remains valid after extending the right frame to an orthogonal basis and mapping the extra vectors to fresh left axes with singular value zero. On an added axis the component of $By$ is $-\alpha_i$ and $x$ has zero component there. This verifies $\|Ye-f\|\le t+r$ with $\|Ye\|=1$ even if $e$ meets the original private kernel.

For $1-b_-\ge1/10$ the common-threshold [local proof](../../axes/column-coupling/README.md#the-local-estimate) and [review](../pivot-coupling/review.md) use pivot $1/b_-$. In its column estimate the second endpoint has weight $1-b_-$. Restoring units gives the two terms of (6) plus the unused $(1-p)(1-b_--T)$. The column coefficient is at least $.06(2-\sqrt{34}/3)>.003$, and the row coefficient is $.4(2-\sqrt3-5(\sqrt2-1)/8)>.003$. Extending the integral to $b_+$ changes its negative by
$$
 (b_+-b_-)(1-p)-\sum_i (b_i-b_-)\alpha_i f^\top d_i .
$$
Reducing the credit adds at most $\sum_i (b_i-b_-)\alpha_i^2 w_i$. The combined upper bound pairs $Ye-f$ with a vector of norm at most $\sqrt2(b_+-b_-)$ by orthogonality of the planes, also on the added axes. The factor $\sqrt2/500<.003$ suffices. This use of (6) has no dependence on the number of thresholds.

For $1-b_-<1/10$, $\min(\tau,b_i)=1-q_i$. At $a_i<1$ the coefficient $q_i a_i-(a_i-b_i)_+$ equals the minimum in the numerator of $h_i$ before the factor $w_i$. At $a_i\ge1$ it is nonpositive, including $b_i>1$. Expanding $\langle Me,MHe\rangle$ first with $Me=f+x$ and then $M^\top f=e+y$ gives both negative pairings in the proof. For the row, centering the interval $[-d/4,d]$ leaves norm at most $5d/8$ after discarding a multiple of $e$.

For the column, $a_i h_i\le (1-q_i)w_i a_i/(1+a_i)\le (1-q_i)w_i/2$ below one. Hence both coordinates of $Z$ are contractions toward zero of the respective coordinates of $v$, even for negative $\alpha_i$ and complementary angles. The difference between the two sides of the square completion after (7) is exactly
$$
 1-\tfrac12\|Ge\|^2+\langle v-Z,Z\rangle\ge0 .
$$
The operator $(I-tA)^{-1}A$ is diagonal and nonnegative in those same coordinates. Substitution of (5) thus costs at most $t\|J\|\|Z\|/(1-t)+r\|Z\|/(1-t)$. As $t<1/6$, the half squares absorb the first term. The final margin is at least
$$
 \theta t(g-1)+r\left[(1-\theta)(1-5d/8-\sqrt2/4)-\theta t/(1-t)\right].
$$
The bracket exceeds $.155-.12>0$, and at $t=0$ the column term vanishes directly. This proves the required strictness.

## Checking the second projection

I switch to the notation of (8)–(13). Testing each row against its polar row direction gives $e(N)\ge D(P)+E+\delta(T-\operatorname{rank}Q)$. At $\delta=0$ this already proves the inequality and the necessary row condition. For positive $\delta$ the [rank-one bound](../../axes/stability.md#a-sharp-cost-certificate) applies to each transposed row of length at most $1+\delta$. Summing controls $\|\mathcal O(N^\top N)\|_*$ by $(1+\sqrt2)(1+\delta)E$.

Cancellation in $\mathcal O(W)+c\mathcal O(Q)$ matters for a private kernel. Compression on both sides by $W$ gives a positive semidefinite contribution from $\mathcal O(W)$. The lost part of $\mathcal O(Q)$ equals
$$
 -(I-W)\operatorname{diag}Q-W\operatorname{diag}Q(I-W).
$$
Its nuclear norm is at most $2\|\mathcal O(W)\|_*$ since $\operatorname{diag}Q$ factors through $\operatorname{diag}W$ by a diagonal contraction, and $(I-W)\operatorname{diag}W=-(I-W)\mathcal O(W)$. Twice the test against $WF_+W$ is valid by tracelessness. The resulting loss is at most $4c(\|A\|_*+c\Omega)$. The coefficient of $\delta\Omega$ in (9) decreases with $\delta$ and is greater than $.8$ at $1/500$.

For (10), write $x=\sqrt{p(1-p)}$. Then $\sqrt{1+2x}-1\le x$. The cross block has these $x$ as singular values up to zeros. Subtracting the sign conjugate and halving leaves both cross blocks with total nuclear norm at most $\Omega$. Integrating the two projector bounds with the larger weight gives $\sqrt2\,\Omega/2$.

In (11) the discarded absolute sum is at most $2E$. Applying $I-vQ$ preserves this upper bound on the sum of discarded row lengths and on the nuclear norm. The rationalization denominator for $h_i$ is at least $2(1-v)>1$. Thus the remaining nuclear cost is at most $(1+\delta)(v+v^2)\Omega\le2\delta\Omega$. In (12) the weights $|z|/s_{li}$ are at most one. After replacing $Y$ by $Z$ and $x_j$ by $|z|$, the two sums for each side and column are $2s_{li}q_i$ and $-s_{li}q_i$. Rows where $Z$ vanishes can be dropped. The errors are bounded by $2\sqrt2\Delta$ and $2E$ respectively.

Disjoint supports make the normalized shortened columns a contraction. Testing $Z-Y$ against them controls the removed lengths by $\Delta$. The Gram difference in (13) has nuclear norm at most $2\|Y-Z'\|_*\le4\Delta$ and $WQ=Q$ supplies the trace identity. The cut-norm sum costs at most $\sqrt2$ times the nuclear norm by stacking dual tests on opposite sides. The three errors in units of $\sqrt2\Delta$ are therefore $2,4,2$. Substituting (11) gives coefficients $16\sqrt2+2<25$ and $1/\sqrt2+16\sqrt2\delta<.708+23\delta$. The final comparison $.76>.754$ is strict when $\Omega>0$. If $\Omega=0$ and $E>0$, then $25\delta E<E$ also gives strictness. This proves (3) and forces disjoint columns at equality.

## Contacts and limits

At equality, all cuts on the interval of length $b_->0$ use the entire matching and have $F(P_0,E)=D(P_0)$. The disjoint normalized columns of $N$ stay orthogonal on each side. Their lengths must equal their absolute sums on each side. Thus each two-entry column straddles the cut. Strictness of (4) isolates every pivot above $b_-$. No ordinary slack is consumed, so pivots at $b_-$ are isolated too. The other dual entries in those rows and columns have magnitude below one.

Each pivot gives a unit singular pair with $f=U\alpha$. Since $0<p_f<1$, the matched rows correspond bijectively to the two-entry columns. The bounds $\sqrt{p_f}+\sqrt{1-p_f}-1$ sum to $D(P_0)$, forcing equality separately by the lowest layer. Strict concavity fixes the cosine on each support. Projecting $f$ identifies $V\alpha$ as a singular column up to sign, fixing $b_i=b$ there too. Its actual charge is $bw_i$ and its integrated allowance is $\min(L,b)w_i$, so $b\le L$. For every $a_i>b_i$, full use of the credit implies $\sum_{\text{larger pivots}}\alpha_i^2=1$. Orthogonality forces those coordinate directions into the span. Counting dimensions within joint groups now forces every strict assignment and allows a subset at each tie. Rotations within repeated groups leave these costs unchanged. An empty matching forces $D(P_0)=0$ and no positive credit.

With [free real axes and a shared weight](../../../tc-overnight/shared/theory/nuclear-axes.md#model), integer outputs with conditional product means give the entrywise bounds $E_i\ge e_i$ in each mode. Multiplying the second physical spectrum by any $\lambda>0$ preserves the ratio. A zero objective weight gives the trivial bound by nonnegativity. The slopes $-A_i/B_i$ in increasing order give the polygon, with negative excess budgets infeasible and zero first excess after the final vertex. The active planes lie in the shared image, so extending the chosen axes there first permits one partial identity weight. A finite common scaling puts both private kernel blocks in range. The unpriced products have operator norms at most one, keeping the active fields in range. Adjacent mean-preserving ternary input rounding attains the costs with $2k(m+n_1+n_2)$ bits, plus one bit for mixing two supplied modes at an unconditional budget.

For budget $B$ on a declining face of value $f(B)$, choose a supporting $\lambda>0$. Then
$$
 E_1-f(B)=\lambda(B-E_2)+(E_1-e_1)+\lambda(E_2-e_2)
             +[e_1+\lambda e_2-f(B)-\lambda B].
$$
Each term is nonnegative on feasible deterministic policies. At limiting contact all vanish. Compactness of the outer axes and continuity of $e_i$ yield the same contact pair at limiting axes even if the inner gauge diverges.

## Independent examples and scope

The [rational checks](check.py) use no routines from the submitted checker.

* Three close levels with $a=b$ give a unit pivot in the near case. The input axis has a kernel component. In each of three tilts the deficit for the prescribed duration is between 155 and 156 millionths. The column share is below 27 millionths, and the row share exceeds 770 millionths. At zero tilt the entire column tail vanishes. This tests (4) in the multilevel setting.
* Put $x=3/5,y=4/5$, $(c,s)=(1023,64)/1025$, and $\delta=1/c-1$. Use left singular columns $(x,y),(-y,x)$ and right columns $(xc,yc,-s),(-y,x,0)$ at scales $1+\delta,1$. Then $N$ is the two-column identity followed by $-(s/c)(x,y)^\top$. The $(1,2)$ Gram entry vanishes by exact cancellation of two nonzero terms. The row-length excess is below $10^{-6}$ while $\delta C(H)=4/5115$. The entrywise excess $146/1705$ covers the charge. Zero output rows can be appended for the ambient planes.
* At price one take $1000A=(750,501,501,500,250)$, $1000B=(501,501,501,500,500)$ and cosines $(7/25,3/5,3/5,4/5,20/29)$. Of 32 assignments, eight minimize the price and yield six distinct second excesses in units of $10^{-5}$, namely $12024,32024,32064,52064,52104,72104$. The tied planes include a repeated group and a complementary angle at a different scale. The midpoint $(8011/25000,73087/145000)$ needs mixing by the contact proof.

The [weighted target](../../plans/weighted-planes.md) remains open for general spectra and for deterministic values between contacts. A next question is whether one private Gram can pay for several nested upper projections despite cancellation. The [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also requires other rate, clipping, coupling and codebook regimes.

## Replay

Python 3.11.15 reproduced the supplied transcript exactly, including 144 pivot matrices, 81 partner matrices, the failed pointwise charge and the four-plane polygon. Run from the repository root with assertions enabled. Both transcript comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/layer-pivots artifacts/tc-followup/reviews/layer-prices
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | diff -u check.txt -)
done
~~~
