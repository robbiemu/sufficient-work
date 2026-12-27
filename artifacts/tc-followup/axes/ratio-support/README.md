# A tradeoff determined by separated switch prices

Consider the [reducing-plane support question](../../plans/weighted-planes.md). Each pair of target singular lines $u_i,v_i$ spans a plane orthogonal to all other pairs. Both active spectra are positive, with no other active directions. Write $a_i,b_i$ for the singular values, $c_i=\langle u_i,v_i\rangle\in(0,1)$ after signing, $s_i=\sqrt{1-c_i^2}$, $w_i=c_i+s_i-1$, and $\lambda_i=a_i/b_i$. At price $\lambda_i$ the cost of assigning plane $i$ to either task is the same.

Here is a sufficient condition in any finite rank.

* Adjacent **distinct** switch prices in increasing order differ by a factor of at least 20.
* $1/5\le c_i\le3/5$ for every plane. At any one price, tied planes share both scales and the ordinary angle.

Then at every $\lambda\ge0$ and in every choice of output axes and private frames,
$$
 r(M)+\lambda r(N)\ \ge\ \sum_i \min(a_i,\lambda b_i) w_i,\qquad
 r(X)=\sum_j\|X_{j,:}\|_2-\|X\|_* .                              \tag{1}
$$
Here $M,N$ are the two oriented products. The two scale lists may have different orders. There is no size test between planes at a fixed price. The [earlier magnitude test](../polar-support/separated-planes/README.md) allows a different range, including closer switch prices. [Plan](../../plans/ratio-support.md)

## Consequence for two products using one weight

Use the [in-range ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with $C_t=AB_t$, $\|C_t\|_{\rm op}\le1$, $A$ of shape $m$ by $k$, inputs of widths $n_t$, free real common inner gauge, common orthogonal output and private orthogonal input axes. Round adjacently to $\{-1,0,1\}$ with correct scalar means, one shared weight draw and correct product means **conditional on each mode**. For expected squared Frobenius loss $D_t$ use the excess
$$
 E_t=D_t-\|C_t\|_*+\|C_t\|_F^2.
$$

The exact conditionally randomized minimum of $E_1$ at every ceiling on $E_2$ is the following polygon in $(E_2,E_1)$ order. Start at $(0,\sum a_i w_i)$. In decreasing switch price order add $(b_iw_i,-a_iw_i)$ for each plane. Join neighboring points and continue at first excess zero. Below zero the second excess ceiling is infeasible.

Indeed integer products satisfy $Z^2\ge|Z|$. Taking expectations bounds excess below by entrywise absolute sum minus nuclear norm, hence by the row excess. Equation (1) gives the supporting lines, which survive conditional mixing. [Align one task on each plane](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family), isolate private singular columns and lift a common partial identity through the shared weight. The complementary input rows can be made small by a common finite kernel scaling. This realizes each endpoint by adjacent rounding with the other task paying its scale times $w_i$. A supplied mode bit beyond $2k(m+n_1+n_2)$ scalar bits mixes adjacent policies. Designing and using the transforms and coordinating draws are separate work. The real matrices here have no bit charge. An expected budget can be exceeded in an individual draw.

**Fixed axes.** On the declining polygon, deterministic contact is possible exactly at costs of assigning whole planes in switch order, taking any subset of the current ties. The proof below covers limiting contacts. It does not compute the deterministic optimum strictly between them.

## Proof at a switch

It suffices to check (1) at the positive switches. The left side is affine and the right side is affine between them. Include zero by nonnegativity. Beyond the last switch the right side is constant. Multiply the second list by the price, then divide both lists by the common tied scale. The tied group has both scales one and common parameters $c,s$. All other planes have larger scale $a$ and smaller scale $b$ with $a\ge Rb$. The heavier task may differ by plane.

Here is the more general test, which can be used separately at each switch. Define
$$
 A=1+c+s,\quad L=\sqrt{2+2c},\quad
 \rho=\frac{2(1+c)(L-s)}{A(L+1+c)},\qquad
 \epsilon=1-\sqrt{1-2/R-1/R^2}.
$$
Require $R>3$ and
$$
 \rho\ \le\ \min\left\{\frac{1-9/R^2}{2},\ \frac12-\frac{\epsilon}{c}\right\}.       \tag{2}
$$
The [rational interval checks](check.py) establish (2) for the range above with $R=20$ and also throughout $[1/10,71/100]$ with $R=36$.

### The tied group

On one output axis let $p$ be its squared projection onto the tied group's span. Normalize that projection when nonzero. Denote the lengths of its two projections onto the tied frames by $\xi,\eta$. Set $z=\xi+\eta,\ t=\xi\eta$. At zero weight use any unit direction in the group. For its rank $h$, the following charge summed over axes is at least $hA$.
$$
 Q(p)=\frac{p(\xi^2+\eta^2+s(1+c))+2\min(c,pt)}{A}.
$$
In fact the sums of $p,p\xi^2,p\eta^2$ are $2h,h,h$. The two frames have cross product $cI_h$, a sum of row outer products with nuclear norms $pt$. Project off the left factors of the $k$ terms exceeding $c$. The remaining terms cover at least $(h-k)_+c$ of nuclear norm. Therefore $\sum\min(c,pt)\ge hc$, and $A^2=2(1+c)(1+s)$ proves the charge.

Write the two coefficient vectors of the normalized projection as $u,v$. Orthogonalizing the second frame against the first gives
$$
 s^2=\xi^2+\eta^2-2c\langle u,v\rangle,\qquad
 s\le z\le L,\qquad z^2\le s^2+2(1+c)t .
$$
For the upper bound $L$, project along the sum of the two maximizing unit frame directions. Each of $\xi,\eta$ is at most one. Expanding gives
$$
 A(Q(p)-pz)=p(z-s)(z-1-c)-2(pt-c)_+.
$$
Hence $Q(p)\le pz$ unless $z>1+c$. In that case $t>c$, and
$$
 Q(p)\ \le\ pz+p(1-p)\rho t .                                      \tag{3}
$$
To see this, at $p=1$ use $t-c\ge z-1-c$ and $z-s<2$. At zero it is immediate. At $p=c/t$ use $2(1+c)(t-c)\ge(z-1-c)(z+1+c)$ to bound $(Q(p)-pz)/(p(1-p)t)$ by $2(1+c)(z-s)/(A(z+1+c))$, increasing up to $\rho$. Between these three tests the difference $Q(p)-pz$ is affine on each piece and the allowance is concave.

### The other planes

In an individual such plane take a normalized projected direction with signed inner products $X,Y$ against the heavy and light lines. Use $x=a|X|$, $y=b|Y|$, $\chi=|X|$ and denote the plane's own sine by $s'$. Its quadratic charge and slack satisfy
$$
 W=a X^2+bXY+b s'(1-X^2),\qquad
 x+y-W\ \ge\ (1-2/R)(1-\chi)x.                                  \tag{4}
$$
Indeed the left side is at least $(1-\chi)[(a-bs')\chi+b|Y|-bs']$. Use $\chi+|Y|\ge s'$ by the two-line determinant and $a\ge Rb$. Multiplying $W$ by the squared projection onto this plane and summing over axes yields $a+b(c'+s')$ with its own cosine $c'$.

### Mixing the tied group with one other plane

Put $q=1-p$. Locally order the tied lengths $\xi,\eta$ by **task identity** with $\xi$ on this other plane's heavy task. No order of lengths is presumed. We claim
$$
 \sqrt{p\xi^2+q x^2}+\sqrt{p\eta^2+q y^2}
 \ \ge\ Q(p)+qW .                                                   \tag{5}
$$
For $z\le1+c$ this follows by the arithmetic and quadratic means and (4). For $z>1+c$ both lengths exceed $c$, so an increment of $p q\rho\,\xi\eta$ suffices by (3). Use
$$
 \sqrt{p\xi^2+q x^2}\ \ge\ \sqrt{p(1-qd^2)}\,\xi+q d x              \tag{6}
$$
whenever $q d^2\le1$, by Cauchy. Write $e$ for the other task's coefficient.

* If $\chi\le1/(R-2)$ take $k=1-3/R$, $d=1-pk$ and $e=1$. By (4), $dx+ey\ge W$. The first coefficient in (6) is
$$
 p\sqrt{1+q(2k-k^2)+q^2k^2}\ \ge\ p[1+q(2k-k^2)/2].
$$
This gives the required increment since $2k-k^2=1-9/R^2$ and $\eta\le1$.
* Otherwise take $d=1+p/R$ and $e=1-p$. We still have $dx+ey\ge W$. Indeed $y\le x/(R\chi)$ and $(1-2/R)(1-\chi)\ge (1/\chi-1)/R$. The two tied coefficients in (6) are bounded below by
$$
 p\sqrt{1-2q/R-pq/R^2}\ \ge\ p(1-q\epsilon),
 \qquad p\sqrt{1+q+q^2}\ \ge\ p(1+q/2).
$$
The first inequality uses the chord of the square root after replacing $p$ inside the root by one. Both radicands are nonnegative. The increment is at least $pq(\eta/2-\epsilon\xi)\ge pq\,\xi\eta(1/2-\epsilon/c)$, as required.

Unused mass is allowed by putting $x=y=W=0$ in the first case. When $0<p<1$ and $z>1+c$ the square-root estimate in the first case, or its second-task counterpart in the second, is strict.

### Combining all the planes

If $q>0$, average (5) over the other planes with weights their squared projections divided by $q$, including any unused mass. Return to common task order before averaging. Concavity of the square root bounds the average from above by the sum of the actual two row lengths. When $q=0$ use $z\ge Q(1)$. Summing over rows gives the required two nuclear norms plus the right side of (1) at this price. This proves the bound even when many different magnitudes occupy the remaining planes.

### Equality costs

Equality excludes every positive tied projection with $z>1+c$ by strictness just proved and strictness at $p=1$ in (3). Thus the quadratic means, (4) and the tied charge without any mixing increment must all be tight. On each other plane $|X|\in\{0,1\}$ throughout its positive projections, forcing the heavy task's zero excess and the lighter task's full plane cost. Since the quadratic and arithmetic means agree, each task's length is its projection-weighted arithmetic mean, so these amounts add separately.

A tied projection has either $z=s$ and $t=0$, or $z=1+c$ and $pt\le c$. In the second case its two lengths are at least $c$. Such a row cannot have $p<1$. Indeed equality in the means would require a second pair of identical lengths from another plane. At $|X|=0$ one length vanishes. At $|X|=1$ the light to heavy ratio is at most $1/R<c$ by (2) and $\epsilon>1/R$. Unused mass cannot match either. Consequently every such row has $p=1$ and $t=c$, with lengths $(1,c)$ or $(c,1)$. The other types are $(s,0),(0,s)$. The two traces give $h$ rows of the first two types combined. If their respective counts are $h_1,h_2$, the sums of $p$ on the last two types are respectively $h_2,h_1$. The two excesses are therefore $(h_2 w,h_1 w)$, just the costs of assigning the tied planes one at a time.

For contact under a hard second-loss ceiling, a positive supporting price forces saturation of the ceiling and equality through both row bounds. The same holds in a deterministic limiting sequence by compactness of the orthogonal axes and continuity of the row costs. Only the costs are classified. The construction above realizes them without requiring every equality orientation to be a whole-plane frame.

## Example and limits

Take $I_6$ as the shared weight and one private singular column per plane, with
$$
 (c_i,s_i)=(7,24)/25,\ (5,12)/13,\ (3,4)/5,\qquad
 a=(1/2,1,1/10),\qquad b=(1/80,1/2,1).
$$
The switch prices are $40,2,1/10$. Both scales increase from plane one to two, then only the second increases. The polygon has vertices
$$
 (0,152/325),\quad(3/1000,113/325),\quad
 (2039/13000,1/25),\quad(7239/13000,0).
$$
A fair mixture on the middle segment yields $(1039/13000,63/325)$, below every deterministic first excess at that ceiling. Its conditional mode index costs one bit beyond $2\cdot6(6+3+3)=144$ scalar bits.

At $c=1/5$ the choice $R=19$ fails (2). At $c=4/5$, even the limiting right side $1/2$ is insufficient. Both concern this certificate. They give no counterexample to (1). Does a different charge cover the small ordinary angles where the cost of mixing is hardest to recover?

## Replay

Run from the root with Python 3.11 and assertions. The 400 and 610 interval boxes enclose every cosine in the stated closed ranges by integer square roots with outward rounding. The [other checks](check.txt) test the algebra on rational inputs and the example by exact expectations.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/ratio-support
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
