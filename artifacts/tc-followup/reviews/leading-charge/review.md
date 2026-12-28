# Review of the leading singular line charge

**Supported under the stated hypotheses.** This internal Codex AI review covers the [clipping proof](../../axes/polar-support/README.md) at `725dd3c31357`, source manifest `9e5dd8cc60f3`, on base `8e0069e156`. The [input hashes](inputs.sha256) identify the full revisions. I checked (1), strictness, the reduction to (3), the equal ordinary angle case, and the positive-price contact argument against [the weighted target](../../plans/weighted-planes.md). The submitted replay matched.

## Clipping and strictness

Let $a$ be the clip level, with $0<a\le A$ and $\sigma_2\le a$. Write $b=A/a$ and normalize to $a=1$. At $b=1$ the claim is the row inequality with equality exactly for at most one nonzero per row. For $b>1$ I obtain the following full test for equality in (1).

* The right singular line is a coordinate line.
* The left unit vector $u$ has at most two nonzero entries.
* Each row of $M$ has at most one nonzero entry.

Indeed, for a coordinate right line the residual columns and $u$ must have disjoint row support by equality in $\sqrt{x^2+y^2}\le |x|+|y|$. Every residual row must also have equal Euclidean and absolute sums. Finally $G(u)=\|u\|_1$ holds exactly when the signs on its support fit into the dual ball of Euclidean radius $\sqrt2$. These requirements suffice by substitution.

For $\|r\|_\infty\le1/\sqrt2$, put $H=M^\top M$. In the [off-diagonal estimate](../../axes/stability.md#a-sharp-cost-certificate), a normalized row of absolute sum $l$ has off-diagonal outer product of nuclear norm at most $l^2-1$ for $l\le\sqrt2$ and at most $2$ for $l\ge2$. Between these cutoffs the sole positive eigenvalue satisfies $1\le l/(2\sqrt\lambda)$ by its secular equation, giving norm $2\lambda\le l^2/2\le(1+\sqrt2)(l-1)$. Scaling rows back and summing gives slack over row lengths of at least $d\|\mathcal O(H)\|_*/b$, where $d=\sqrt2-1$. Testing against $2rr^\top-I$ gives
$$
 \|\mathcal O(H)\|_*\ge2(b^2-1)(1-\|r\|_4^4)\ge b^2-1 .
$$
The row-length increase is at least $b-1$ by squaring the note's row estimate. Thus the slack exceeds $(b-1)d$ even at the cutoff.

For $1/\sqrt2<c<1$ I checked the leftover private directions explicitly. In the notation of the note, $u=(cx+sy)/b$ and $v=sx-cy$. The remaining row length $t$ is unchanged by clipping. This gives the stated identity for $p^2$ and
$$
 J^2-p^2\ge 2(m|xy|+hxy)/b^2,\qquad
 p^2\ge(1-h/m)(\xi^2x^2+B^2)\ge(1-h/m)J^2/2 .
$$
Since $2m/(m-h)=1+z^2$, rationalizing on $xy>0$ pays $\gamma$ times the sum of the positive products. The other rows contribute nonnegative slack. Also $y^2\le Y^2(1-t^2)$ and $kY=m/b\ge1$, so $\sqrt{y^2+t^2}+B\le(1+k)Y$. This pays $(1-k)y^2/Y$, with zero contribution for an empty tail. Summation loses $(1-\rho)(1-k)c^2/Y$ relative to $(1-k)Y$. The positive products cover $h+(1-\rho)cs$, and $1/(1+k)\le 2d\le b\gamma$ absorbs the loss even at $\rho=0$. This verifies (5).

For (6), subtract $(1-\xi)\|x\|_1$ from the subadditive bound on $(b-1)G(u)$. Since $\xi\le1$, replacing that norm by $G(x)$ gives an upper bound. Its net coefficient is nonnegative by the displayed square difference in the note. I verified the expansions using $2m/b=2+K$ and $m-h=b/z$. The bound by $\Psi$ uses $b\ge z$ from $2cs\le1$, $2cs\ge s/c$, and $b/(b+1+X+Y)\ge d/(1+1/z)$. The first summand in $\Psi$ is convex as a decreasing convex function of a positive concave denominator.

Here is an independent endpoint check. Put $x=1/z$ and $J_*=(1+x)(\sqrt{1+x^2}-x)$. This function decreases from $1$ to $2d$ on $[0,1]$. At zero in the parameter $\tau$, the stated difference from $2d$ is positive for $x>0$. At one use $x^2/(1+\sqrt{1+x^2})=\sqrt{1+x^2}-1$ to factor
$$
 (1+x)(J_*-\Psi(1))
 =(x-d)J_*+d\left[\sqrt2(1-x)-(1+x)^2/4\right].
$$
For $x\le d$, using $J_*\le1$ gives the lower bound $d[d-1/4+x(2-x)/4]>0$. For $x\ge d$, using $J_*\ge2d$ gives $d[3/4-d+(1/2-d)x-x^2/4]\ge d(1/2-d)>0$. Thus (6) is strict throughout its branch.

**Boundary.** Consider the contraction $M=\left(\begin{smallmatrix}191&12\\12&184\end{smallmatrix}\right)/200$ with singular values $1,7/8$ and $u=r=(4,3)/5$. Clipping to $1/2$ violates the hypothesis on $\sigma_2$. The proposed lower bound would be at least $\operatorname{tr}M'+G(u)/2=83/40$, exceeding $\|M\|_{1,e}=399/200$ by at least $2/25$.

## Full images and equality

For a flat tail $M'(M')^\top=a^2P_S$ before normalization. Subtracting the nuclear baseline gives (2). Between consecutive singular levels the two images are full, lines or empty. A line pays either the maximum fold cost or the cost of reaching a coordinate line. Splitting the opposite frame on that axis and its complement gives nuclear norms summing to its rank plus the new fold cost. For two lines move both. The angular distance bound and subadditivity of the capped $f$ suffice. On the full pair use (3). The diagonal cross-frame of the reducing planes then integrates each fold over exactly $\min(a_i,b_i)$, including ties. This reduction needs (3) at the axes in question.

For a common ordinary angle with cosine $c$ and sine $s$ in $(0,1)$, I also checked contact directly via the [repaired row estimate](../row-cost/review.md#repair-of-the-common-angle-step). For paired frames $U^\top V=cI_h$ take row lengths $x,y$, joint projection mass $t$ and $z=x+y$. The row slack is
$$
 z(1+c+s-z)-s(1+c)t+2(xy-c)_+ .
$$
For $z\le1+c$ use $s\sqrt t\le z$ and concavity between the two endpoints. The first two terms at these endpoints are $s(1+c+s)(\sqrt t-t)$ and $s(1+c)(1-t)$, both positive at $0<t<1$. For $z\ge1+c$ reduce to $t=1$ and use strict concavity on the triangle with vertices $(1,c),(c,1),(1,1)$. The three slacks there are $0,0,s(1-c)$. Projecting off the left factors of terms with $xy>c$ in $U^\top V$ gives $\sum\min(c,xy)\ge hc$. Hence the summed inequality gives (3), and equality forces every row slack to vanish.

Every active row in equality has $t=1$ and lengths $(1,c),(c,1),(s,0)$ or $(0,s)$. Indeed the lower endpoint $z=s$ forces $xy=0$ by $s^2t=x^2+y^2-2c\langle U_j,V_j\rangle\le z^2-2(1-c)xy$. The upper endpoint $z=1+c$ forces $xy=c$. By (1) and equality on the lowest interval, the normalized columns are singular frames with disjoint supports on each side. Each nonaxis column of the second frame therefore has entries of magnitude $c$ on rows where the first image contains the axis and $s$ on rows perpendicular to that image. Its projection has squared length $c^2$, forcing exactly one $c$ and then one $s$. Exchanging sides proves that all such pairs are isolated. In this argument the row lengths are invariant under changing from paired frames to normalized columns.

The note's more general equality argument also works assuming (3). Deleting a column costs at most the cutoff by interlacing. Rotating to a pivot costs at most the angle by [clipped angular transport](../../../tc-overnight/shared/theory/principal-angles.md#angular-change-under-subspace-motion). The supports stay disjoint within each task. Since $-f''>0$ and $f'(\pi/4)=0$, equality after integration forces equality at every cutoff and $\|u_j\|_1=G(u_j)$ for every normalized column. Small cutoffs count two-entry columns. Each positive fold needs two dimensions in its component, so a connected component of $k\ge2$ edges has too few coordinates for $k$ folds.

## Prices and limits

For interior angles the polar isometry of $P_T|_S$ identifies each paired basis. Within a fixed cosine group the products of the two transported Gram spectral projections have invariant traces. These count each joint pair of squared scales in both bases, including degeneracies. Thus a deterministic contact pays one actual scale per plane, necessarily the cheaper priced one with either choice at a tie. At a strictly decreasing budget, support equality forces saturation of the second budget. A sequence approaching contact has a convergent subsequence of outer axes. The continuous entrywise lower bounds at the limit must meet the same supporting line, so noncompact inner transforms cannot add contacts.

Under the [ternary assumptions](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) integer second moments and conditional product means transfer the support bound to excess distortions $E_1,E_2$. In the common-angle class, (4) applied to $M,\lambda N$ gives
$$
 E_1+\lambda E_2\ge\sum_i \min(a_i,\lambda b_i)w_i .
$$
Only the entrywise lower bound is scaled. As $\lambda$ falls through $a_i/b_i$, plane $i$ switches to paying on task two, giving the stated decreasing ratio order. The shared partial identity lift works at all vertices with unpriced product operator norms at most one. Supplied real transforms are free, scalar fields cost $2k(m+n_1+n_2)$ bits, and mixing neighboring vertices takes one mode bit. Whole-plane necessity applies per fixed mode. Mixtures can meet intervening budgets.

**Tied prices.** Take $(c,s)=(3,4)/5$, $a=(1,1/2,1/2,1/2)$ and $b=(1/2,3/4,1/2,1/2)$. At unit price the support is $4/5$. The first plane pays on task two, the second on task one and the last two are tied. Deterministic second excesses on this line are $1/5,2/5,3/5$. Thus $2/5$ is a contact inside a collinear segment. Swapping the first two entries of $b$ raises support to $9/10$.

This settles the stated subclass of (P). General angles still require the full row comparison for this reduction. Iterating (1) would need to recover entrywise slack from the clipped row sum. The exact deterministic curve between contacts and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Replay

The [independent check](check.py) uses Python 3.11.15 and rational arithmetic with integer upper enclosures for square roots. It checks the endpoint factorization, 432 rectangular examples, the failed lower clip and both four-plane price examples. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support
d=artifacts/tc-followup/reviews/leading-charge
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
