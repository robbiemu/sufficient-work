# Unequal angles and separated magnitudes across planes

A partial answer to [the weighted support problem](../../../plans/weighted-planes.md), pending independent checking. Ordinary angles and both lists may vary in arbitrary rank. Here the separation is **between different planes**. The two scales **on the same plane** can coincide, including at a price where its preferred assignment changes.

Use positive objective-weighted scales $a_i,b_i$, unit lines $u_i,v_i$ on mutually orthogonal reducing planes, and
$$
 c_i=\langle u_i,v_i\rangle=\cos\alpha_i\in(0,1),\quad
 s_i=\sin\alpha_i,\quad w_i=c_i+s_i-1,\quad
 m_i=\min(a_i,b_i),\quad A_i=1+c_i+s_i .
$$
For $K>1$ put
$$
 q=\frac{2K}{K^2+1},\qquad \beta=\frac{1-q}{2\sqrt{1+q}},\qquad
 \kappa_i=\frac{1+c_i}{2A_i}\left(1-\frac{s_i}{\sqrt{2+2c_i}}\right).
$$

Assume $\max_i\kappa_i\le\beta$ and one can order the planes so that
$$
 \boxed{\qquad m_i s_i\ \ge\ K\sqrt{a_j^2+b_j^2+2c_j a_j b_j}
 \qquad\text{for every }i<j.\qquad} \tag{1}
$$
It suffices to check neighbors in that order. Each $\kappa_i<1/2$ and $\beta\to1/2$ as $K\to\infty$, so every finite angle list admits such a test with finite $K$.

For any common output axes and any private orthonormal frames, the corresponding products $M,N$ satisfy
$$
 L(M)+L(N)\ \ge\ \sum_i(a_i+b_i+m_i w_i), \tag{2}
$$
where $L$ sums the Euclidean row lengths. This implies (P) by the entrywise norm bound. Equality in (2) forces each reducing plane to be spanned by two coordinate axes, with one task aligned to an axis in that plane.

## A scalar estimate for mixing the planes

Let $p_i\ge0$ sum to one and $h_i\ge0$ have positive values separated pairwise by factors at least $K$. An extra value zero may receive unused weight. With $d_i=p_i(1-p_i)$,
$$
 F=\sqrt{\sum p_i h_i^2}\ \ge\ \mu+\beta S,\qquad
 \mu=\sum p_i h_i,\quad S=\sum d_i h_i. \tag{3}
$$
The inequality is strict for $S>0$.

Indeed $2h_i h_j\le q(h_i^2+h_j^2)$ for distinct indices. Thus with $R=\sum d_i h_i^2$,
$$
 F^2-\mu^2=\sum_{i<j}p_i p_j(h_i-h_j)^2\ge(1-q)R.
$$
Let $p_*=\max_i p_i$. Every $d_i\le1-p_*$, using $p_i\le1-p_*$ off a maximizing index. Also $\sum d_i\le1-p_*^2\le2(1-p_*)$. A second use of the pair bound gives
$$
 S^2\le\sum_i d_i h_i^2\left((1-q)d_i+q\sum_j d_j\right)
 \le (1+q)(1-p_*)R .
$$
Since $R\ge(1-p_*)F^2$, this gives $FS\le\sqrt{1+q}R$. For $S>0$ we have $R>0$ and $\mu<F$, so division by $F+\mu<2F$ proves strictness in (3). At $S=0$ the ordinary root-mean-square bound suffices.

## Cost of one projected coordinate

For a fixed output axis, let $p_i$ be its squared projection onto plane $i$. For a nonzero projection let $\xi_i,\eta_i$ be the absolute inner products of its **unit** direction with $u_i,v_i$. A zero projection can take any unit direction in that plane. On one plane suppress subscripts and put $z=\xi+\eta$, $t=\xi\eta$. The determinant of the two lines gives $z\ge s$. Also $2t\le\xi^2+\eta^2\le1+c$ by the largest eigenvalue of $uu^\top+vv^\top$, and $z\le\sqrt{2+2c}$.

Apply a separate version of the [common-angle rank cap](../../row-cost/notes.md#restoring-a-rank-constraint-for-a-common-angle) on each plane. Define the coordinate charge
$$
 Q(p)=\frac{p(\xi^2+\eta^2+s(1+c))+2\min(c,pt)}{A}.
$$
Summed over all output axes on this plane it gives at least $A$. Indeed $\sum p=2$, $\sum p\xi^2=\sum p\eta^2=1$, and $\sum pt\ge c$ by the triangle inequality for $\langle u,v\rangle$. Capping each contribution at $c$ preserves this last lower bound. Use $A^2=2(1+c)(1+s)$.

The cost of using this charge in place of the scalar expression $pz$ obeys
$$
 Q(p)\le pz+\kappa p(1-p)z . \tag{4}
$$
For the proof expand
$$
 A(Q(p)-pz)=p(z-s)(z-1-c)-2(pt-c)_+ .
$$
The case $z\le1+c$ follows at once. Otherwise $t\ge z-1>c$ by $(1-\xi)(1-\eta)\ge0$. The displayed expression is affine on each side of $p_0=c/t$. At zero it vanishes and at one it is nonpositive by $z-1-c\le t-c$ and $z-s\le2$. At $p_0$ we have
$$
 \frac{Q(p_0)-p_0z}{p_0(1-p_0)z}
 \le\frac{t}{A}\left(1-\frac{s}{z}\right)\le\kappa .
$$
Concavity of $p(1-p)$ on either interval proves (4).

## Paying all the charges together

Set $h_i=a_i\xi_i+b_i\eta_i$. These lie in the intervals
$$
 m_i s_i\le h_i\le \sqrt{a_i^2+b_i^2+2c_i a_i b_i}.
$$
The upper bound uses the larger of the lengths of $a_i u_i\pm b_i v_i$. Thus (1) gives the hypothesis of (3). Add a zero value for any unused weight. The two row lengths together dominate $F$ by the Euclidean triangle inequality applied to the vectors with components $\sqrt{p_i}a_i\xi_i$ and $\sqrt{p_i}b_i\eta_i$. Combining (3) and (4) bounds their sum below by
$$
 \sum_i\big[m_i Q_i(p_i)
 +p_i(a_i-m_i)\xi_i^2+p_i(b_i-m_i)\eta_i^2\big].
$$
Indeed $h_i\ge m_i z_i$ and $0\le\xi_i,\eta_i\le1$. Summing over axes proves (2).

If any axis has a projection weight strictly between zero and one on a plane, $S>0$ on that axis and (2) is strict. Otherwise exactly two coordinate axes belong to each plane. On a single plane the two nearest-axis angles $x,y\in[0,\pi/4]$ sum to at least the folded angle $p$. Their excess costs are $a f(x)$ and $b f(y)$ for $f(x)=\cos x+\sin x-1$. The strict increase and strict concavity of $f$ on this interval force one of $x,y$ to vanish at equality with $m f(p)$.

### Equal-angle groups

The support estimate also permits grouping planes with a **common ordinary angle and common priced minimum within each group**. Use (1) between groups with the group's common $m_i$ on the left and the two separate largest priced scales within group $j$ on the right. Impose the same $\kappa$ test on their angles.

Indeed on one group with $r$ planes, let $p$ be the squared projection weight and $\xi,\eta$ the lengths of the two projections of the normalized direction onto the task subspaces. The group frame matrices $U,V$ have $U^\top V=cI_r$. Thus $\xi+\eta\ge s$ by applying the plane determinant bound componentwise and using the Euclidean triangle inequality. Also $\xi^2+\eta^2\le1+c$ by the direct sum. The charge (4) applies unchanged. It sums to at least $rA$ since $\sum p=2r$, $\sum p\xi^2=\sum p\eta^2=r$ and $\sum\min(c,p\xi\eta)\ge rc$ by the rank cap. To see the last claim, project the sum of row outer products $U^\top V$ off the span of the first vectors in the terms with $p\xi\eta>c$. If there are $d$ such terms the rest cover nuclear norm at least $(r-d)c$.

For the normalized direction with coefficients $x_i,y_i$ on the group's two frames take $h=\sqrt{\sum a_i^2x_i^2}+\sqrt{\sum b_i^2y_i^2}$. The advertised bounds on $h$ follow from its lower bound $m(\xi+\eta)$ and upper bound $(\max a_i)\xi+(\max b_i)\eta$, the latter at most $\sqrt{(\max a_i)^2+(\max b_i)^2+2c(\max a_i)(\max b_i)}$ by the cross-frame operator norm. By Cauchy the first root is at least $m\xi+\sum(a_i-m)x_i^2$ since $\xi\le1$, and likewise for the second. This recovers all the additional individual scale terms in (2). Equality forces coordinate axes to respect groups. The preceding within-plane equality conclusion was for singleton groups.

## From support at the break prices to all budgets

For unpriced scales $a_i,b_i$ it suffices to check (1) and the $\kappa$ test for the lists $a,\lambda b$ at each distinct $\lambda=a_i/b_i$. The ordering and the choice of $K$ may vary with the price. At fixed axes the left side of the priced inequality is affine in $\lambda$, and the desired support is piecewise affine with precisely these possible breaks. At zero use the individual floor. Beyond the last break the excess support is constant and the actual priced excess is nondecreasing. Thus (P) holds at every price.

In the [weighted plane model](../../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integer outputs with conditional product means give excess distortion at least the entrywise excess above each nuclear floor. This uses operator norms at most one, free real transforms, one reused weight draw and in-range adjacent unbiased ternary rounding. Starting at $(0,\sum_i a_iw_i)$ in second then first excess coordinates, add $(b_iw_i,-a_iw_i)$ in decreasing $a_i/b_i$ order and continue at zero first excess. The support bounds give the lower polygon, attained by the [whole-plane endpoints](../../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) and conditional mixtures of neighbors using one mode bit beyond the scalar charge. With singleton groups, equality at a decreasing budget implies equality at a break price, hence a whole-plane point for deterministic axes. This also rules out a limiting deterministic contact elsewhere, since a sequence of outer axes has a converging subsequence with continuous row costs.

### Three unequal ordinary angles

Take
$$
 (c_i,s_i)=(4,3)/5,\ (5,12)/13,\ (7,24)/25,\qquad
 a=(1,1/64,1/4096),\quad b=(1/2,3/256,1/4096).
$$
All three folds differ. At $\lambda=2,4/3,1$, the order shown works with $K=12$ in (1). Here one can even replace $\kappa_i$ by $(1+c_i)/(2A_i)\le3/8<\beta$. Each support test includes a plane with equal priced scales, so the [within-plane ratio test](../../superlevels/quadratic.md) alone leaves a gap. The first polygon segment spends $1/5$ on the second task to save $2/5$ on the first.

### Boundary and next question

The correction in (4) can be essential. Take two identical planes with $c=4/5$, $s=3/5$ and all scales one. Use an axis with half its squared mass on each internal bisector. The sum of row lengths there is $6/\sqrt{10}$ while the two $Q$ charges sum to $39/20$, strictly larger. This defeats summing the separate caps on each row without paying for mixing. Combining those planes in a group restores the common-angle support. Can a group tolerate varying minima, as in the [near-flat result](../near-flat/README.md), while keeping the other groups separate?

## Replay

From the repository root run

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support/separated-planes
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~

The standard-library checks square rational inequalities for the hypotheses and boundary and integrate the example's rounding exactly. The proof is analytic.
