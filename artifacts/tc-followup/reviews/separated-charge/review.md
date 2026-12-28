# Audit of support under separation between planes

**Supported under the stated hypotheses.** This internal Codex AI review checks the [proof](../../axes/polar-support/separated-planes/README.md) at `9ae0bf6d1316` with manifest `111b3763511d`. The [input hashes](inputs.sha256) pin both revisions. The submitted replay matched. I found no failing step in (2) or its implication for [the weighted target (P)](../../plans/weighted-planes.md).

The scope is finite rank, positive priced scales, ordinary angles strictly between zero and $\pi/2$, mutually orthogonal reducing planes and no other active directions. Zero ambient rows are harmless. Each finite angle list admits a finite $K$ for the $\kappa$ test. The scale intervals still have to pass (1). Within a group both the ordinary angle and the priced minimum must agree. Equal folds alone do not ensure $U^\top V=cI_r$.

## Mixing and the projected charge

For (3), include the unused mass at height zero. With the note's notation, the pairwise inequality at distinct indices gives
$$
 F^2-\mu^2\ge(1-q)R,\qquad
 S^2\le[(1-q)\max d_i+q\sum d_i]R\le(1+q)(1-p_*)R .
$$
Indeed $\max d_i\le1-p_*$ and $\sum d_i\le1-p_*^2$. Since $(1-p_*)F^2\le R$, this yields $FS\le\sqrt{1+q}R$. For $S>0$, $R>0$ and $F+\mu<2F$, giving strictness even at a tight separation ratio. At $F=0$ all charges vanish.

For a unit direction in a group, write $x,y$ for its coefficients against the two frames. Using the orthonormal frame $(U,(V-cU)/s)$ gives
$$
 s^2=\xi^2+\eta^2-2c\langle x,y\rangle\le z^2-2(1-c)t .
$$
Thus $z\ge s$. For $z>1+c$ the identity in (4) uses $t-c\ge z-1-c>0$. In this case the charge at $p=1$ is strictly below $z$ since $z-s<2$. At $p=c/t$ the ratio is bounded by $t(1-s/z)/A\le\kappa$. The charge difference is affine on each piece and the correction concave, including at zero. This proof normalizes before applying the estimate, avoiding the [extra-row issue](../row-cost/review.md#repair-of-the-common-angle-step).

For the group cap, projecting away the first factors of $d$ over-cap terms leaves $c$ times a projector of rank at least $\max(r-d,0)$. The remaining nuclear norms therefore cover the missing charge even if those factors are dependent. For the two maxima $a_*,b_*$, the norm bound follows by testing $a_*Ue+b_*Vf$ on unit $e,f$ and using $\langle Ue,Vf\rangle\le c$. Cauchy gives
$$
 \|\operatorname{diag}(a)x\|_2\ge m\xi+\sum_i(a_i-m)x_i^2/\xi
$$
with zero at $\xi=0$. Replacing $1/\xi$ by one recovers the excess scales. Applying the row triangle inequality across groups now pays (4) from (3). Private orthonormal frames preserve each row length.

## Contact and price range

Every mixed active axis has $S>0$, so equality forces each group to occupy its own coordinates. At $p=1$, equality requires $z=s$ or $z=1+c$. The frame identity forces $t=0$ in the first case. In the second, $t\ge z-1=c$ and the row slack $2(t-c)_+/A$ must vanish, giving $t=c$. The only active row types are
$$
 (1,c),\quad(c,1),\quad(s,0),\quad(0,s).
$$
For singleton groups this forces an aligned task on every plane, with the cheaper priced task paying the fold cost.

At fixed axes the priced excess is affine. Its second-task coefficient is nonnegative since the nuclear norm is at most the sum of the nuclear norms of the separate rows. Thus the zero-price floor, interpolation between breaks and the constant support beyond the last break cover all prices when the tests pass at every break.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integer outputs and conditional product means give the entrywise bound. Only the objective is repriced. The unpriced operator norm cap of one and a common kernel rescaling keep the partial-identity lift in range for both tasks. Adjacent rounding with one shared weight attains the whole-plane endpoints. Free real transforms and one mode bit beyond $2k(m+n_1+n_2)$ scalar bits give their conditional mixtures. Any decreasing-budget contact saturates the second budget by a positive supporting price. Compactness of fixed-dimensional outer axes and continuity of both row costs preserve that equality in a deterministic limit. The exact deterministic interiors, unrestricted (P) and [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Two additional deductions for independent checking

**Grouped costs.** Let the first two row types above have counts $d_1,d_2$. Equality in the summed cap gives $d_1+d_2=r$. The two frame traces give counts $d_2,d_1$ for the last two types. Replacing $1/\xi$ by one is strict if $0<\xi<1$ and some $a_i>m$ has $x_i\ne0$. Thus these heavier directions are supported on the first type, and those with $b_i>m$ on the second. By orthogonality their numbers fit $d_1,d_2$ respectively. Summing the tight row bounds gives priced excesses $(mwd_2,mwd_1)$. These are whole-plane costs since the remaining slots can be filled by tied planes.

**Extreme breaks suffice.** At any successful price, separate groups force strict dominance of both unpriced scales in the same order. A common group excludes that dominance by equality of the priced minima. Thus two successful prices have identical partitions and order. At the smallest break the minima equal $\lambda b_i$, and at the largest they equal $a_i$. Passing both makes each unpriced list constant within every group. Take the smaller successful $K$. The separation slack
$$
 s_i\min(a_i,\lambda b_i)-K\|a_j u_j+\lambda b_j v_j\|_2
$$
is concave in $\lambda$, hence nonnegative between those breaks. The angle test still holds for that $K$.

**Boundary.** Use four planes with $(c,s)=(4,3)/5$, $a=(1,1/2,1/2,1/2)$, $b=(1/2,1,1/2,1/2)$, then one plane with $(c,s)=(7,24)/25$ and both scales $1/64$. At price one, (1) is tight for $K=12$. Rotate the two tied directions together by the $(4,3)/5$ rotation and adjust the private frames. The original third plane has nonzero projections onto four coordinate axes at equality. With the singleton aligned on task one the second excesses are $163,323,483$ divided by $800$. At price $1/2$ the first two planes have different minima and neither order separates. The one-price certificate alone leaves the other breaks unsettled.

## Replay

The [independent checks](check.py) use Python 3.11.15 fractions for 1,820 scalar mixtures, 465 charge tests, 300 candidate plane pairs and the grouped boundary. They test the examples and algebra. The general arguments above are analytic. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support/separated-planes
d=artifacts/tc-followup/reviews/separated-charge
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
