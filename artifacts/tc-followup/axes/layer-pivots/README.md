# One arbitrary spectrum against two close levels

Internal Codex AI calculation for [weighted support](../../plans/weighted-planes.md). Independent review pending.

**Claim.** On orthogonal reducing planes with arbitrary interior ordinary angles, one list of positive singular values can be arbitrary. Suppose the other has at most two values with ratio at most $501/500$, each of arbitrary multiplicity. Then at every positive price and in all axes,
$$
 e(M)+e(N)\ge\sum_i\min(a_i,b_i)w_i.                                   \tag{1}
$$
Here $e(M)=\|M\|_{1,e}-\|M\|_*$ is entrywise absolute sum less nuclear norm. Use the priced scales in
$$
 M=U\operatorname{diag}(a)R^\top,\qquad N=V\operatorname{diag}(b)S^\top,
 \qquad U^\top V=\operatorname{diag}(c_i),\quad s_i=\sqrt{1-c_i^2},
 \quad w_i=c_i+s_i-1 .
$$
The four frames have orthonormal columns, including at arbitrary private widths. The $c_i$ lie in $(0,1)$ and there are no additional active directions. Only $b$ has a restriction. The proof gives the exact conditionally randomized polygon and its deterministic contacts in the stated ternary model.

## Two estimates

Write $P_s$ for the projector onto the $v_i$ with $b_i>s$. For any projector $P$ with orthonormal frame $V_P$ and coordinate projector $E$, set
$$
 F(P,E)=\|EV_P\|_*+\|(I-E)V_P\|_*-\operatorname{rank}P,
 \qquad C(P)=\max_E F(P,E),\quad
 D(P)=\sum_j\sqrt{P_{jj}}-\operatorname{rank}P.
$$
Thus $F$ sums cosine plus sine minus one on the paired principal angles. The two block nuclear norms are at most their total row lengths, so $C\le D$.

For **any number of levels** in $b$ with $b_+/b_-\le501/500$, where $b_+,b_-$ are the maximum and minimum, we construct nested coordinate projectors $E_s$ with
$$
 \sum_i\min(a_i,b_i)w_i-e(M)
 \le\int_0^{b_+} F(P_s,E_s)\,ds.                                    \tag{2}
$$
For **two levels** the [second estimate](partner.md) gives
$$
 e(N)\ge b_- D(P_0)+(b_+-b_-)C(P_{b_-}).                              \tag{3}
$$
It uses the right singular projection of the upper level, even when the private frame has a kernel. Together these give (1).

## A matching whose rows leave at different times

Use $z_i=(u_i-c_i v_i)/s_i$, $d_i=v_i+z_i-u_i$, $D_0=[d_i]$, $Y=UR^\top$ and
$$
 G_s=Y+\sum_{b_i>s}d_i R_{:,i}^\top,\qquad G=G_0.
$$
The low directions keep their polar vectors $u_i$. Thus both $P_sG_s$ and $(I-P_s)G_s$ are contractions. Also $\|G\|_{\rm op}\le\sqrt2$, $\|G-Y\|_{\rm op}\le1$, $U^\top D_0=\operatorname{diag}(w_i)$ and $\|d_i\|^2=1-2w_i$.

The entries of $G$ with magnitude above one form a matching, since each squared row and column length is at most two. For each such entry use its column axis $e$ and its row axis $f$ signed to make $g=f^\top Ge>1$. Define $L=f^\top M e$. Choose a duration $\tau\in[b_-,b_+]$ for each entry. At level $s$ retain entries with $s<\tau$ and let $E_s$ project onto their rows. The [matching bound](../../reviews/dual-price/matching.md#a-dual-bound-for-one-projection) gives
$$
 \sum_{s<\tau}(f^\top G_s e-1)\le F(P_s,E_s).
$$
Indeed for the retained signed mask $J$, $JJ^\top=E_s$. Pair the two contractions with $P_sJ,(I-P_s)J$. The resulting nuclear norms minus the number of retained rows give $F$ by the equality of nonzero compression spectra. Individual summands may be negative.

Since $\langle G,M\rangle=\sum_i a_i(1+w_i)$, we must bound $\langle G,M\rangle-\|M\|_{1,e}$ after subtracting the total credit $\sum_i(a_i-b_i)_+w_i$. At a pivot with $L\le b_-$ take $\tau=b_-$, which pays its contribution $gL-|L|$. For $L>b_-$ use the credit
$$
 W=\sum_i\alpha_i^2(a_i-b_i)_+w_i,\qquad \alpha=R^\top e .
$$
These columns are distinct, so the total credit suffices. Set
$$
 x=Me-Lf,\quad y=M^\top f-Le,\quad t=\|x\|,\quad r=\|y\|,
 \quad \theta=3/5,\quad T=\theta t+(1-\theta)r.
$$
We show that some allowed duration gives
$$
 L(g-1)-\int_0^\tau(f^\top G_s e-1)\,ds-W
 \le \theta(t-\langle x,Ge\rangle)
       +(1-\theta)(r-\langle y,G^\top f\rangle).                       \tag{4}
$$
It is strict for nonzero tails. Each tail contains only ordinary entries. Replacing its Euclidean norm by its absolute sum bounds the right side by the indicated fractions of available entrywise slack. Each ordinary entry supplies at most one share of each type. Summing proves (2).

If $T\ge L-b_-$ take $\tau=b_-$. Both dual tails have norm at most $\sqrt{2-g^2}<2-g$, which suffices strictly. Otherwise divide $M,a,b,t,r,T,\tau$ and the integration variable by $L$ so that $L=1$ and
$$
 T<1-b_-.
$$
Write $p=f^\top Ye\in[g-1,1]$. We will use
$$
 f-Ye=-A x+B y,\qquad
 A=(I+\sqrt{MM^\top})^{-1},\quad B=U\operatorname{diag}((1+a_i)^{-1})R^\top. \tag{5}
$$
Along $u_i$ this reads $((a_i f^\top u_i-\alpha_i)-(a_i\alpha_i-f^\top u_i))/(1+a_i)=f^\top u_i-\alpha_i$. On the orthogonal complement $A=I$ and $x$ has component $-f$ there. In particular $\|f-Ye\|\le t+r$.

### When $1-b_-\ge1/10$

Take $\tau=b_+$, which is below one. First give every direction the common threshold $b_-$ in (4), using $\tau=b_-$ and the corresponding credit. By the [local pivot proof](../column-coupling/README.md#the-local-estimate) and its [audit](../../reviews/pivot-coupling/review.md#checking-1), the right side exceeds this common-threshold left side by at least
$$
 \theta t(1-b_-)(2-\sqrt{34}/3)
 +(1-\theta)r(2-\sqrt3-5(\sqrt2-1)/8)
 \ \ge\ .003(t+r).                                                 \tag{6}
$$
To see the quantitative form, rescale there to threshold one and pivot $1/b_-$. The column tail bound in (7) there is $2-p$ at one endpoint and $\sqrt{34}/3-p$ at the other, with weight $1-b_-$ on the second. The row tail bound is $\sqrt3+5(\sqrt2-1)/8-p$. The unused $(1-p)(1-b_--T)$ is nonnegative in our units.

On restoring the individual thresholds, the left side increases by at most
$$
 (b_+-b_-)(1-p)+
 \sum_i(b_i-b_-)\alpha_i(w_i\alpha_i-f^\top d_i).
$$
Indeed the credit decreases by at most $\sum_i(b_i-b_-)w_i\alpha_i^2$. Since $1-p=\langle Ye-f,Ye\rangle+1-\|Ye\|^2$, we complete $R$ to a square orthogonal frame and extend $Y,G$ identically into fresh left coordinates on the new directions, as in the cited proof. Use zero scales there, zero $d_i$, and pad $f$ by zeros. This preserves the tails, all pairings and (5). Now $\|Ye\|=1$, so the display equals
$$
 \left\langle Ye-f,\ (b_+-b_-)Ye+
            \sum_i(b_i-b_-)\alpha_i d_i\right\rangle
 \le \sqrt2(b_+-b_-)(t+r).
$$
The vector bound follows from orthogonality across planes and $\|u_i+z d_i\|\le\sqrt2$ for $0\le z\le1$. Since $b_+-b_-\le1/500$, (6) covers this increase strictly when either tail is nonzero.

### When $1-b_-<1/10$

Take $\tau=\min(1,b_+)$. Put $q_i=(1-b_i)_+$ and set
$$
 h_i=\begin{cases}
 w_i\min(q_i a_i,(1-q_i)(1-a_i))/(1-a_i^2)& a_i<1,\\
 0 & a_i\ge1.
 \end{cases}
$$
Then $0\le h_i\le w_i/2$ by maximizing the minimum at $q_i=1-a_i$ for fixed $a_i<1$. Also $a_i h_i\le(1-q_i)w_i/2$. Define
$$
 H=R\operatorname{diag}(h_i)R^\top,\quad
 Z=\frac{\sum_i q_i\alpha_i d_i+MHe}{\theta},
 \qquad K=G^\top f-\frac{He}{1-\theta}.
$$
We can drop the nonpositive term $(1-\tau)(p-1)$ in the left side of (4). What remains is
$$
 \sum_i q_i\alpha_i f^\top d_i-W
 =-\left\langle x,\sum_i q_i\alpha_i d_i\right\rangle+
    \sum_i\alpha_i^2 w_i\big(q_i a_i-(a_i-b_i)_+\big).
$$
The last sum is at most
$$
 \sum_i\alpha_i^2 h_i(1-a_i^2)=e^\top H e-\langle Me,MHe\rangle
 =-\langle y,He\rangle-\langle x,MHe\rangle .
$$
This follows by separating $a_i<1$ from $a_i\ge1$. Thus the margin in (4) is bounded below by
$$
 \theta(t-\langle x,Ge-Z\rangle)+(1-\theta)(r-\langle y,K\rangle).        \tag{7}
$$

For the row, put $d=\sqrt2-1$. With the same completion of $R$ as above,
$$
 K=G^\top(f-Ye)+e+R\operatorname{diag}(w_i-5h_i/2)R^\top e .
$$
The coefficients lie in $[-d/4,d]$. Center this interval and use $y\perp e$. Since $t+r<1/4$ by $T<1/10$, we obtain
$$
 r-\langle y,K\rangle\ge r(1-5d/8-\sqrt2/4).
$$

For the column put $v=D_0\alpha$. In the orthonormal basis $u_i$ and their perpendicular partners on the planes, **each coordinate of $Z$ lies between zero and the corresponding coordinate of $v$**. On $u_i$ this uses
$$
 q_iw_i+a_i h_i\le (1+q_i)w_i/2\le\theta w_i.
$$
On the perpendicular partner it uses $0\le q_i\le\theta$. Consequently $\|Z\|\le\|v\|\le1$, $\langle v,Z\rangle\ge\|Z\|^2$, and $v-Z$ pairs nonnegatively with $Z$ under any nonnegative diagonal weighting in this basis.

For $t>0$ put $n=x/t$ and $J=n-Ge+f+Z$. Using $n\perp f$, $\|Ge\|^2\le2$ and completing a square gives
$$
 1-\langle n,Ge-Z\rangle\ge
 \tfrac12\|J\|^2+g-1+\tfrac12\|Z\|^2+\langle Ye-f,Z\rangle .
$$
From (5), $Ye-f=t A n-B y$ and $n=J+Ye-f+v-Z$. Thus
$$
 Ye-f=(I-tA)^{-1}\big[tA(J+v-Z)-By\big].
$$
Here $t<1/6$ and $(I-tA)^{-1}A$ is a nonnegative diagonal weighting in the stated basis. The $v-Z$ term has the desired sign. Hence the final pairing is at least
$$
 -\frac{t}{1-t}\|J\|\|Z\|-\frac{r}{1-t}\|Z\|.
$$
The two half squares pay the first term. The column term in (7) before its factor $\theta$ is therefore at least $t(g-1)-tr/(1-t)$, also at $t=0$. Since
$$
 (1-\theta)(1-5d/8-\sqrt2/4)>\theta/5\ge \theta t/(1-t),
$$
(7) suffices strictly whenever either tail is nonzero. This finishes (4).

## Equality at a positive price

Use the two-level hypothesis. Equality forces every row of $N$ to have at most one nonzero entry by [the partner estimate](partner.md). Thus its normalized nonzero columns form a disjointly supported singular frame for $P_0$. At the lowest interval of (2) the matched set of rows is fixed, say with projector $E$. The matching bound there and $F(P_0,E)\le D(P_0)$ must both be equalities. On either side of the cut the normalized columns remain orthogonal. Equality of the block nuclear norms with the row sums forces at most one entry per column on either side.

All matching pivots have $L\ge b_-$ with the prescribed sign. Those with $L>b_-$ have zero tails by strictness. Thus no ordinary slack is consumed, and the tails of pivots with $L=b_-$ vanish too, since the rest of each such row and column has dual magnitude strictly below one. Every matched $f,e$ is a singular pair of $M$, so $f=U\alpha$ with unit $\alpha=R^\top e$ supported on $a_i=L$. These vectors are orthonormal. They span every index with $a_i>b_i$ because all the positive credit has to be used.

For each matched row put $p_f=\sum_i c_i^2\alpha_i^2\in(0,1)$. It meets a two-entry column of the normalized frame of $N$, and every two-entry column occurs once. The bounds
$$
 g=\sum_i\alpha_i^2(c_i+s_i)\le\sqrt{p_f}+\sqrt{1-p_f}
$$
sum after subtracting one to equality by the lowest interval. Strict concavity gives constant $c_i$ on the support of $\alpha$. The selected normalized column is $V\alpha$ up to sign, by projecting $f$ onto $P_0$. Thus $b_i$ too is constant there, say $b$. The contribution of this column to $e(N)$ is $b w_i$. The matching integral for the pivot gives $\min(L,b)w_i$ since $p=1$ and the chosen duration reaches $\min(L,b)$. Equality forces $b\le L$. Counting the orthonormal vectors in each common scale and cosine group now assigns precisely the higher first-to-second ratios to $N$, allowing a subset at a tie. This includes the empty matching. The conclusion classifies cost pairs and permits rotations inside repeated joint groups.

## Budgets and a four-plane check

Use the [free-axis model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with operator-norm contractions $C_t=AB_t$, shared weight $m\times k$, private widths $n_t$, a common orthogonal output change, private orthogonal input changes and common invertible inner gauge. Round adjacently in range to ternary values with one reused weight draw and correct scalar and product means conditional on each supplied mode. For expected squared Frobenius errors subtract the separate floors $\|C_t\|_*-\|C_t\|_F^2$ to get excesses $E_t$. Integer outputs satisfy $z^2\ge|z|$, so each excess dominates the entrywise excess of the oriented product.

For unpriced scales $A_i,B_i$ start at $(E_2,E_1)=(0,\sum A_iw_i)$ and add $(B_iw_i,-A_iw_i)$ in decreasing $A_i/B_i$ order. Interpolate between neighbors and continue at zero first excess, with a negative second budget infeasible. At each positive price $\lambda$ apply (1) to $a=A,b=\lambda B$. These support bounds give the exact conditionally randomized minimum. Align one task on each plane and isolate private singular columns to attain the assignments. The [shared partial identity](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) extends the output axes inside the shared image first and scales the common kernel basis for range. Charge $2k(m+n_1+n_2)$ scalar bits and one supplied mode bit for mixing neighbors. Deterministic contact on the declining polygon requires the stated assignments, even for limiting costs by compactness of the outer axes and continuity of both entrywise costs at a positive supporting price.

Take cosine-sine pairs $(3,4)/5,(7,24)/25,(4,3)/5,(24,7)/25$ and
$$
 A=(1,3/4,1/2,1/4),\qquad B=(.501,.5,.501,.5).
$$
The polygon visits $(0,.84),(.2004,.44),(.3204,.26),(.5208,.06),(.6408,0)$. The second edge midpoint $(.2604,.35)$ requires randomization. Both upper scales of $B$ pair with scales above the minimum of $A$. At price one, aligning $M$ on all planes makes the single threshold $.5$ miss $.001w_1$ on the first plane. The integral retains that row for the upper interval.

The ratio bound is sufficient. In particular the partner proof needs its quantitative gap between $2(\sqrt2-1)$ and $1/\sqrt2$. Can its right-projection argument pay for several nested upper projections from a single Gram matrix? This would combine with (2) for further spectra. General (P), the deterministic interiors and the [full finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

### Why the full dual cannot simply be reused at every level

Take two planes with $(c_i,s_i)=(3,4)/5$ and $a=b=(501/500,1)$. Let $v_1$ be the first coordinate. In its orthogonal complement choose the frame $(z_1,v_2,z_2)$ with first row $(1,2,2)/3$. For that row and a private axis with $\alpha=(3,4)/5$ the unmodified dual gives $g=19/15$. At a level strictly between the two amplitudes, the proposed charge $\min(g-1,\alpha_1^2w_1)=18/125$ is positive while $C(P_s)=0$, since the remaining partner line is coordinate. Thus this pointwise version of a threshold argument fails. The actual $G_s$ replaces $v_2+z_2$ by $u_2$ and has no overshoot there.

## Replay

Use Python 3.11 from the repository root with assertions enabled. The [checker](check.py) exercises the two estimates and the polygon with rational operations. The proofs give the general bounds.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/layer-pivots
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
