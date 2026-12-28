# A certificate from rounded dot products

A single small linear calculation can protect against simultaneous error in **all paid measurements**. The target here is the angle between the two **fixed** selections. The two lists of winner IDs must already be known. For an unknown reference list the certificate would have to hold for every possible list. Certifying the ranking itself, making the measurements and proving their error envelopes are separate costs.

Let columns of $G$ be 64 candidate gradients and columns of $Q$ the four query gradients. The saved observations are $n_i=\|g_i\|^2$, $d_i=Q^\top g_i$ and $H=Q^\top Q$. Denote this observation map on the joint Gram by $\mathcal O$. These are 330 independent entries. Use weights $c_i=\mathbf1\{i\in S\}-1/4$ and $d'_i=\mathbf1\{i\in F\}-1/4$ for supplied size-16 sets. Write $x=Gc,y=Gd'$, both scaled by 16 compared with centered means. Fix $\rho=4/5$.

## One inequality with arbitrary trial vectors

For $\lambda\in(1/2,2)$ put $a=1-\rho\lambda$, $b=1-\rho/\lambda$, $A=a+b>0$, $K=1-\rho^2$, $s=ac+bd'$, $z=c-d'$. Direct expansion gives
$$
 A\left[2\langle x,y\rangle-\rho(\lambda\|x\|^2+\|y\|^2/\lambda)\right]
 =\|Gs\|^2-K\|Gz\|^2 .
$$
Strict positivity implies both updates are nonzero and their cosine exceeds $\rho$ by AM–GM.

Choose any query coefficients $u,w_i\in\mathbb R^4$. Write $R=\{i:z_i\ne0\}$ and $t=\sum_{i\in R}z_iw_i$. Choose $\mu_i>0$ on $R$ with $\sum_{i\in R}1/\mu_i\le1$. A lower bound for the right-hand side is
$$
 L= 2u^\top\sum_i s_i d_i-u^\top H u
 -K\left[
 \sum_{i\in R}\mu_i(n_i-2w_i^\top d_i+w_i^\top H w_i)
 +2t^\top\sum_i z_i d_i-t^\top Ht\right].
$$
For the first term discard $\|Gs-Qu\|^2$. For the subtracted term expand $\|Gz-Qt\|^2$ and bound it from above by $\sum_{i\in R}\mu_i\|g_i-Qw_i\|^2$ by weighted Cauchy–Schwarz, using $z_i=\pm1$ on $R$. Empty sums are zero. This argument needs no inverse, no conditioning assumption and no independence across rows, measurements or trials. Choosing trial vectors from the observations is legitimate since every fixed choice gives a pointwise inequality. Approximate solutions affect power only if the final inequality and weight constraint are checked rigorously.

The [rational implementation](screen.py) uses a rounded least-squares fit for each $w_i$, their weighted sum for $u$ and reciprocal residual lengths for $\mu_i$, rounding up after normalization. A scalar suggested by the [sharp exact test](completion.md) and the trial 1 suffice for the comparisons here. It combines coefficients **before** paying for the box. An observation with center $o_j$, error radius $r_j$ and combined coefficient $l_j$ contributes $l_jo_j-|l_j|r_j$. We use $e=1/1024$ times the observed diagonal for squared norms, and $e$ times the geometric mean of the two observed diagonals for other entries, rounded outwards. The box may include impossible Grams. Positivity certifies every feasible choice in the box. Nonpositivity alone proves nothing. Inconsistent observations and unexplained precision errors must be reported.

## When a known orthogonal block is available

Let $F$ be the full 68 by 68 Gram and $P$ a Gram in a fixed orthogonal block. A feasible pair has $P\succeq0$ and $F-P\succeq0$. Extend $J=ss^\top-Kzz^\top$ with zero query rows and columns. Write $L$ for the symmetric matrix of coefficients of the preceding lower bound on a joint Gram, splitting off-diagonal coefficients equally. A valid lower bound is
$$
 \langle J,P\rangle+\langle L,F-P\rangle
 =\langle L,F\rangle+\langle J-L,P\rangle .
$$
Three data contracts follow.

* With only $\mathcal O(F)$ use $P=0$.
* With an exact visible block and separately measured moments of the omitted block, price just the error on $\mathcal O(F-P)$. In [the first replay](../selection/paid.py) the visible block is a separately summed numerical Gram. Both component tables are checked for positive definiteness by rational congruence and strict diagonal dominance. Treating the stored floats as exact data defines the comparison.
* With the full moments and an uncertain visible Gram, price $\mathcal O(F)$ and $P$ separately on the right. This never needs the difference of two noisy numbers to be accurate relative to a small hidden value. One may instead bound the visible penalty by row-class sums of absolute coefficients. This additional contract requires all pairwise visible entries, or the corresponding tested linear combinations and their error bounds. No assumption of exact proxy arithmetic is implicit.

Even an orthogonal block can be expensive to acquire. Repeated requests or a previously stored candidate metric are natural uses. If the readout and input weights are tied, a readout contribution to a shared parameter generally fails the orthogonality check.

## How to interpret a negative finding

The [sharp test](completion.md) allows a planar residual adversary. In its first four-row example only the **unseen component** of the midpoint vanishes. The full midpoint is $(3,0)$, giving $(9-1)/(9+1)=4/5$. [Independent check](../reviews/completion/review.md). The rational adverse constructions fix the two sets, norms and all requested query dots or exhibit in-box replacements. An adverse result means those data admit a failure. It need not be the gradient of the original network or agree with a separate observed proxy Gram, anchor or selection score. For example, the [archived near-threshold witness](../reviews/completion/box_witness.py) preserves the singleton order while changing the remaining candidate geometry. This is why retaining the extra block can change the answer.
