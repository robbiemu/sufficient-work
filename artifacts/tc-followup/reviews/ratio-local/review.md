# Which separation factors work for the mixed row bound?

**Supported under the stated hypotheses.** This internal Codex AI audit checks the [local test](../ratio-support/local-test.md) at `09dd5e1f72c8` and the [bounded-angle deduction](../ratio-support/review.md#smaller-ratios-when-both-angles-are-bounded) at `b7b9f3abd03c` against the [price proof](../../axes/ratio-support/README.md) at `61ac5470bb59`. The [input manifest](inputs.sha256) fixes both bundles and the [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Both prior replays matched.

Fix $R>3$ and a tied cosine $0<c<1$. Write $r=1/R$, $s=\sqrt{1-c^2}$ and $u=c/(1+s)$. The mixed row bound (5) with the stated charges $Q,W$ holds for every tied direction, every mixing weight, both task orders and every other plane with $a\ge Rb>0$ and $0<c'<1$ exactly when
$$
 c>r,\qquad B(c)=\frac{(1-r/c)^2}{2(1+r^2/c)}\ge u. \tag{L}
$$
The least **integer** factors for uniform validity of (5) depend on the permitted other angles.

| Tied cosine interval | Other cosine arbitrary in $(0,1)$ | Other cosine in the same interval |
| --- | --- | --- |
| $[1/5,3/5]$ | 10 | 7 |
| $[1/10,71/100]$ | 17 | 13 |

The last column gives sufficient separation of successive distinct switch prices for the all-price support bound. The exact necessity result concerns a uniform test on individual rows. The examples below explain the distinction.

## The unrestricted other angle

Use the local test's notation. In a single tied plane turn a small positive angle $\theta$ away from the heavy task's line toward the other. Then $t=c+s\theta+O(\theta^2)$ and $z=1+c+s\theta+O(\theta^2)$. With $p=c/t$ the cap is exact, $q=1-p$ tends to zero from above and $(Q-pz)/(pqt)\to u$. At $X=1$ set $b=ra$, $c'=\delta/r$. Here $W=x+y$. Subtracting $pz+qW$ from the two roots and dividing by $pqt$ gives the limit
$$
 \frac{1}{2c}\left(1+c-2(1+\delta)a+(1+\delta^2/c)a^2\right).
$$
The minimizing $a=c(1+\delta)/(c+\delta^2)$ is positive. If $c\le r$, choosing $\delta$ equal or arbitrarily close to $c$ from within $(0,r)$ makes this limit arbitrarily small. For $c>r$ taking $\delta\uparrow r$ gives $B(c)$. Any strict deficit therefore occurs at admissible positive angles. This proves both necessary conditions.

Two checks expose the boundaries.

* At $c=3/5$ the test reduces to $1-10r+5r^2\ge0$ for $R>3$. The exact threshold is $R=5+2\sqrt5$. The limiting argument allows equality.
* Take $c=40/401$, $s=399/401$, $r=200/1203$. Then $B(c)=802/4609>u=1/20$ but $c<r$. With $c'=3/5$, $a=1$ and $X=1$ both limiting differences vanish in the two roots. The [finite row](check.txt) fails (5). Dropping $c>r$ would give a false test.

For $c>r$ the endpoint argument is valid. The product $c\sqrt{c+r^2}(1+s)^{-1/2}$ is convex because both factors are positive, increasing and convex. Subtracting the scaled product from $c-r$ gives a concave function. I used $c=2u/(1+u^2)$ to check endpoint signs independently. For $0\le z_0<1$, $2z_0-c(1+z_0^2)$ has the sign of $z_0-u$. With $z_0=B(c)$ the signs at both ends are positive at 10 and 17 and negative at the upper ends at 9 and 16, respectively.

## Checking sufficiency and strictness

Only $z>1+c$ with $0<p<1$ needs the improved estimate. Use $\xi$ on the other plane's heavier task, even if $\xi<\eta$. The condition (L) implies $r\le c(1-\sqrt c)\le4/27$. The slack (4) is at least $(1-2r)(1-\chi)x$. Up to $\chi=r/(1-2r)$ this covers $(1-3r)x$. Above the cut it covers $(y-rx)_+$ since $y\le rx/\chi$. I checked the following steps of the local proof.

* For (A) the estimate at $q_0$ extends with a constant allowance by concavity of $pq$ and affinity of $Q-pz$ on each piece. The bounds $\Delta\le q_0t$, $t\le(1+c)/2$, $q_0\le v$ and $\Delta\le\eta-c$ give the three claimed terms for $q\ge q_0$. Below $q_0$ the cap subtracts $2(q_0-q)/(pA)$ after division by $pt$. Here $F'(q)=u+1-16/(4+q)^2\le u+q_0/2\le2/A$. The subtraction suffices even with the smaller $g(q)$.
* At small $\chi$ the increment is at least $(1-d^2)/(2-3q/2)$ by $\sqrt{p(1-qd^2)}\le1-q/2$. For $d=3r$, $1-d^2\ge(1-r)^2\ge2B(c)$ and $1-d^2>2/3$. The tangent has slope $3(1-d^2)/8>1/4$, strictly covering $g(q)$ for $q>0$. This also works on unused mass.
* At large $\chi$ the only needed slack is $x+y-W\ge(y-rx)_+$. The choice $d=1+prK$, $e=1-pK$ then pays $W$. The heavy radicand is admissible since $H^2-(1-2j)=pj(2-qj)\ge0$. In the two rationalizations the numerators use $j^2-a_0^2=-j^3(1+j/4)$ and $K^2-b_0^2=K^3(1-K/4)$. The negative correction is controlled by $H+1-qa_0\ge1$ and $r^3/\eta=r^2(1-K)/(1+rK)$. The final comparison $3/(8+6q)>1/(4+q)$ is strict. Since $K>0$, strictness survives even when $B(c)=u$.
* For (B) one can substitute $K-k=(1-k)v/(1+r^2/\eta)$ in the square completion. At $k\ge1/2$ the comparison $7k(1-k)/8\ge(1-k^3)/4$ reduces to $(2k-1)(2-k)\ge0$. The increment covers a weighted average of $v/4$ and $g(q)$, hence their minimum. At $k\le1/2$ the lower line dominates the convex portion of the required allowance by its two endpoints. It starts at least at $7k^2/12\ge c/[2(1+c)]$ and reaches at least $29/112>1/4$ at $v_*$. Thereafter it is increasing.

For the smaller factors take $(\chi_0,r_0)=(2/5,1/10)$ or $(1/4,1/17)$ respectively. Below or at $\chi_0$ use $d=1-(1-2r)(1-\chi_0)$. Above it put $\tau=1-\chi$, $D=1-r(1+1/\chi_0)$. Division by $x$ gives
$$
 (W-x)/x\le-\tau+r|Y|+rs'\tau(1+1/\chi)
 \le-D\tau+rc'+rs'\sqrt{2\tau}.
$$
Maximize over $\sqrt\tau$, then over $c'$ using $D>rc'$. The [arithmetic](check.py) gives the following quantities. In the low branch $1-d^2>2/3$ and $z_0=(1-d^2)/2>u$ by the same endpoint sign test.

| $R$ | $1-d^2$ | $D$ | Upper bound for $(W-x)/x$ | Distance below $r_0$ |
| --- | --- | --- | --- | --- |
| 7 | $33/49$ | $1/2$ | $121/1225$ | $3/2450$ |
| 13 | $2343/2704$ | $8/13$ | $118559/2080000$ | $64497/35360000$ |

Together with (4) this gives $x+y-W\ge(y-r_0x)_+$ in the high branch. Only the tied angle must pass (L) with $r_0$. The actual other scales need only satisfy $b/a\le1/R$.

## A failing row and its completion

I checked both cited failures at ratios 6 and 12 by enclosing each root between consecutive multiples of $10^{-32}$. Let $e,f$ be the two unit projected directions in the separate planes. Complete the row $\sqrt p\,e+\sqrt q\,f$ with $-\sqrt q\,e+\sqrt p\,f$ and the two in-plane perpendiculars. This gives four orthogonal axes. At price one the required sum of both tasks' row lengths in normalized units is $1+c+s+a+b(c'+s')$. The [replay](check.txt) gives these gaps, rounded here.

| Ratio | Gap in (5) | Gap of completed sum |
| --- | --- | --- |
| 6 | $-4.007\cdot10^{-7}$ | $+0.12556$ |
| 12 | $-5.550\cdot10^{-8}$ | $+0.05734$ |

The tested rows pass at 7 and 13 with the same angles and larger ratio. Scaling all four singular values by $20/21$ puts the examples in the operator norm range without changing any sign. The check also includes 108 strict rows with nonparallel tied coefficient vectors, both task orders and projections on either side of the cap. Feasibility in a tied group of rank two follows from $|\xi^2+\eta^2-s^2|<2c\xi\eta$, which determines a possible cosine between the vectors.

## Support and limiting contacts

Assume finitely many orthogonal reducing planes, positive scales, no other active directions, and a common ordinary angle and common scales within each tie. At a positive switch the normalization is common to the tied group. In the sum of outer products $cI_h$, project off the left factors of the $k$ terms with $pt>c$. The remaining terms have total nuclear norm at least $(h-k)_+c$, so the cap still sums to at least $hc$. The signed $XY$ in $W$ sums with projection weights to $c'$. After restoring task order the square roots are concave in the squared lengths, so the weighted row inequalities imply the full row bound. Affinity between switches, nonnegative excess at zero and monotonicity after the final switch extend it to every price.

Equality rules out $z>1+c$ on every positive tied projection, including at $p=1$ since $z-s<2$ and $t-c\ge\Delta$. Otherwise both quadratic means must be exact and (4) forces $\chi=0$ or $1$. At $z=1+c$ both lengths are at least $c$. Neither unused mass nor $\chi=0$ matches both, and at $\chi=1$ the light to heavy ratio is at most $r_0<c$ in the bounded proof or $r<c$ in the unrestricted proof. Thus $p=1$, $t=c$. At $z=s$ the other possibility is $t=0$. If the counts of $(1,c),(c,1)$ are $m,n$, summing both traces gives $2h=2hs^2+2c^2(m+n)$. Therefore $m+n=h$. The separate traces give masses $n,m$ of $(s,0),(0,s)$, allowing fractional projections. These are exactly the separate costs of whole-plane choices.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), product means conditional on each mode and integer decodes give $E_t\ge\|T_t\|_{1,e}-\|T_t\|_*\ge r(T_t)$. At positive supporting price, approaching the polygon with $E_2\le B$ forces $B-E_2$, both differences $E_t-r(T_t)$ and the row support gap to tend to zero. A convergent subsequence of the orthogonal axes therefore gives the same cost classification for limiting deterministic contact, regardless of the inner gauge. The argument applies on the declining polygon. The flat continuation can leave budget unused.

An explicit check uses $A=I_8$, two widths of four, $R=7$ and scale pairs $(1/7,1/7)$ twice, $(1,1/7)$ and $(1/98,1/14)$. The first three cosines are $3/5$, the fourth $7/25$. At price one align the third plane to task one and the fourth to task two. Each tied plane contributes $2/35$ to one excess. Deterministic contact requires $E_2$ in $\{2/35,4/35,6/35\}$. The midpoint $(E_2,E_1)=(3/35,108/1225)$ needs mixing, even allowing deterministic limits. The script enumerates all 16 assignments here and for a second instance at 13.

In this example also align plane one to task one. Rotate the two complementary axes of planes one and three by $\pi/4$. Task one still vanishes there, and both task-two row norms remain $s/7$. But one such task-two row is now proportional to $e_1+e_3$ in private singular coordinates, while the first aligned row is proportional to $e_1$. These independent, nonorthogonal vectors cannot both be one-sparse in any private orthogonal frame. The cost classification therefore permits equality of row bounds on axes where entrywise equality is impossible.

Whole-plane assignments are feasible by the common partial identity lift through $\operatorname{im}A$, a finite common kernel scaling and private singular columns. The unpriced product operator norms must be at most one. The shared weight decode is deterministic, and in-range adjacent input rounding gives exactly the absolute entry means as second moments. Two supplied choices of free real transforms and one mode bit beyond $2k(m+n_1+n_2)$ scalar bits attain a chord with an expected ceiling, 257 bits total in the example.

This checks a subclass of the [weighted target](../../plans/weighted-planes.md). The unrestricted support question, deterministic values between contacts, clipping, charged real transforms, general vector and nested-lattice codes remain open here. A follow-up is whether the orthogonality constraints on the remaining axes always offset the local deficit at ratios 6 and 12.

## Replay

Run from the repository root with Python 3.11.15 and assertions.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
for d in "$x/axes/ratio-support" "$x/reviews/ratio-support" "$x/reviews/ratio-local"
do
    shasum -a 256 -c "$d/inputs.sha256"
    (cd "$d" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
