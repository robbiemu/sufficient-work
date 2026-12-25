# Independent review of two budget converses

**Verdict.** I support both results at the [pinned revisions](inputs.sha256). I found no failing replay, counterexample or missing hypothesis in their stated ranges.

* [Larger scales on the same plane](../../shared/theory/same-middle.md) gives the deterministic minimum at every budget for two equal **ordinary** angles $0<p\le\pi/6$ and both scale ratios at least two. With equal ratios the range reaches $\arctan(3/4)$. This answers the middle interval left in the [earlier review](../alignment/review.md). Conditional mixtures attain the lower convex envelope of the whole-plane points.
* [Alternating scales](../../shared/theory/weighted-dual.md) gives the deterministic minimum and conditional chords for two ordered **folds** $0<p_1\le p_2\le\pi/6$ with $a_1/a_2,b_2/b_1\ge2$. Its matrix test for any number of planes proves the last deterministic interval under the stated endpoint conditions. The argument assumes no active directions outside the reducing planes.

Both give partial results for the [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The two products have operator norms at most one. The model uses a shared decoded weight, common orthogonal left axes and invertible inner map, private orthogonal right axes, in-range adjacent mean-preserving ternary rounding and unbiased products. Any coupling satisfying those conditions is permitted. For inner width $k$ the scalar format charges $2k(m+n_1+n_2)$ bits, plus one mode bit for the stated mixtures. Transform sets and their application are free. The results leave general spectra, clipping, biased products, other codebooks and finite budgets charging the transforms open.

## Common lower bound and attainment

The [weighted plane lemmas](../../shared/theory/weighted-planes.md) and [rank-two estimates](../../shared/theory/same-order.md) match the revisions in the [weighted review](../weighted-planes/review.md) and [alignment review](../alignment/review.md). For each integer output entry $Z$, $\mathbb E Z^2\ge|\mathbb E Z|$. Product means turn this into $e_t\ge\|T_t\|_{1,e}-\|C_t\|_*\ge0$ for either task. This also excludes negative excess budgets.

Every active plane lies in $\operatorname{im}A$ because its two lines span it. Thus the [common lift](../../shared/theory/nuclear-axes.md) applies after placing the plane axes, extending through $\operatorname{im}A$ first. The resulting partial identity is deterministic, and one finite kernel multiplier suffices for both inputs. The operator norm bound keeps active rows in range. Private rotations isolate the singular columns. Adjacent rounding then pays exactly each singular value times the corresponding $f$-cost in excess.

## The same-order converse

In the same-order note, $E_t=e_t/s_t$. The row estimate (2) applies separately with each $a_t$, and the image estimate (5) uses only the two subspaces. I use the earlier outer-interval theorem only where the scales are proportional.

* If $\eta_t\ge p$, put $D=D(S_t)$. At $a_tw\le E_t<(a_t+1)w$, the bound $D\le w+(E_t-a_tw)$ permits at most $p+I(E_t-a_tw)$ radians on that side of the two unit allocations. The other side pays at least $F(E_t-a_tw)$. Above this range assigning both planes to $t$ suffices.
* At $E_t<a_tw$ in this case, $D\le E_t/a_t<w<d$. The high-row argument for (5) forces exactly two rows with squared projection length above $1/2$ and largest ordinary angle at most $I(D)$ to their coordinate space $Q$. Every direction of the other image has angle $p$ to $S_t$, so its distance to a coordinate line in $Q$ is at least $p-I(D)$. For a line in $Q^\perp$ the bound is $\pi/2-p-I(D)\ge p-I(D)$. Capping at $\ell$ preserves the lower bound. The other row cost is at least $w+F(D)$, yielding $E_{t'}\ge w+a_{t'}F(E_t/a_t)$ by decrease of $F$.
* If both $\eta_t<p$ and their sum is below $\pi/2-p$, distinct nearest coordinates would put the corresponding large singular lines farther apart than $p$. At the common coordinate the projected directions satisfy $\theta_1+\theta_2\ge p$. Equal ordinary angles make the cross matrix of the two frames a scaled orthogonal matrix, whose diagonal magnitudes agree. Thus $|\langle z_1,z_2\rangle|>\sin p$ and the remaining line angle belongs to $[p,\pi/2-p)$. The nearest-coordinate triangle inequality gives $\eta(z_1)+\eta(z_2)\ge p$, including either cap. With (3) the two shares can therefore be chosen independently to total $p$ on each plane.

The strict sum condition holds automatically through $\pi/6$. Beyond that angle the ratios agree. An actual cost at least $aw$ invokes the earlier outer result with that task as the budget. When both costs are below $aw$ and the strict sum condition fails, concentrating the two $\eta$ values gives $f(\eta_1)+f(\eta_2)\ge w+6/25$ because $\pi/2-2\arctan(3/4)$ has cosine and sine $(24,7)/25$. Consequently $E_1+E_2\ge(a+1)w+(a-1)6/25$.

The earlier result handles budgets through $w$. I checked the sum comparison on $[w,aw]$. The common fixed point follows from $F(F(y))=y$. For the chosen arcs on either side, $B$ plus the candidate has its maximum there since $f(x)+f(p-x)$ increases for $x\le p/2$ and is symmetric. The excess over $(a+1)w$, divided by $a$, is below $0.13$. For $2\le a<5/2$, the fixed point lies away from the symmetric split by $t$ satisfying $2a f'(p/2)\sin t=w$. Using $p>\arctan(8/15)$ gives $\sin t\ge 2/(5\sqrt{17})$. The drop from the symmetric maximum is at least $4/(85\sqrt{17})>0.01$. Both ranges give the required bound $(1-1/a)6/25$. Since $E_2\le B$, the sum comparison bounds $E_1$ in the required direction.

Full feasible spending and concavity in the split give all four nonconstant table entries. Each lies on or above its endpoint chord. The lower convex envelope has slopes $-a_1/a_2$ and $-1$ in increasing order, merging on a tie, followed by zero. Applying the bound conditional on the mode and then averaging proves the randomized converse. Mixing the two neighboring whole-plane policies gives equality.

## The conditional estimate and interval proof

[Plane compression](../../shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm) applies simultaneously to all rows in the right singular plane. It preserves the left Gram. The pivot projection has $c\sqrt{1-n^2}=\cos\eta$, which gives the applicable product threshold in each range. The coefficient rows have first norm $am$, inner product $(a^2-1)n\sqrt{1-n^2}$ up to sign, and absolute determinant $a$. This verifies $|b|=anL$ and the perpendicular component $1/m$.

Outside the pivot, a right rotation gives diagonal magnitudes $ams,1/m$, validating (4). The support-function bound follows even from $\|-hX+gY\|_1\ge G(z)/m$ and the two remaining nonnegative coefficients. Lower bound the absolute second coordinate of $X/a$ by $(gnL-\rho h/m)_+$ **before** rationalizing its Euclidean norm. That lower coordinate is at most $nL$, so the denominator in the note is an upper bound for the rationalized denominator. At $s=n=0$ the remainder is zero. Expanding $g+h-1=2gh/(1+g+h)$ gives $mhV$. The required right side before dropping $G(z)$ is $(1-m)(c+s-\rho G(z)/m)$, at most the right side of (5).

For $h\ge32n^2$, the stated $m>0.988$ and $V>0.06$ give $mhV\ge n^2 T$, including $n=0$. In the branch $s>0.52$, (4) is available and $0.047/(0.988\cdot0.8)<0.06$. In the remaining range $n>0$, so division by $n^2$ is valid.

I checked the [supplied certificate](../../shared/theory/certify_same_middle.py) including its strict exclusions. All root enclosures follow by integer squaring. The upper cap on $m$ is a `Fraction` even at one, so reciprocal operations stay rational. The product is largest at the two lower endpoints. The function $h+\sqrt{1-h^2}$ increases on $[0,1/\sqrt2]$ and has maximum $\sqrt2$. This justifies both the feasibility exclusion and the split rule when the sign of the bracket in $V$ is uncertain. The second cover uses a strict upper bound in (4), so equality in its lower test excludes a box. The factors of $T$ are nonnegative and $c+s$ increases throughout the domain. The lower positive part and upper denominator in (6) use the correct bounds on $L$, including $L\le1$. The two closed halves cover each parent. The [transcript](../../shared/theory/certify_same_middle.txt) reproduced exactly with 386 and 2,786 proved leaves plus 57 and 2,002 excluded leaves.

The [independent check](check.py) multiplies (6) by $m$ and sets $q=1-\rho^2$, $D=m^2$, $J=mL=q\sqrt{1-n^2}$. The equivalent inequality is
$$
 D\lambda V+
 \frac{(1-h)(gJ-\rho\lambda n)_+^2}{\sqrt{s^2D^2+n^2J^2}+sD}
 \ge q\frac{m(c+s)-\rho}{1+m}.
$$
The right fraction increases in $m$, and $n^2J^2=q^2 n^2(1-n^2)$ increases in $n$ on this domain. For (4), concavity of the bracket in $s$ permits testing both endpoints for its minimum. I used roots on a $2^{-32}$ grid with both squares checked, six initial $\lambda$ bands and relative widths for splitting that variable. The [output](check.txt) records 303 proved and 101 excluded leaves in the first cover, 2,143 proved and 1,816 excluded in the second. Both covers exhausted their stacks.

## Alternating scales and the dual test

Since $a_k$ is the least scale and $p_k<\ell$, $e_1\le a_kw_k$ permits the full-rank pivot bound (6) of the weighted note. Every ordinary angle $\theta_j$ lies in $[0,\delta]$. The trace bound uses the increasing ratio $(1-\cos\theta)/f(\theta)$. The two row norms then give $\|XA\|_*\le f(\delta)+1-\cos\delta=\sin\delta$, also valid at zero. The rotated dual frames on task 2 give signed coefficient $c_i-s_i$ in the saving. Taking absolute values preserves an upper bound for both ordinary-angle choices.

For a positive $\theta_j$, put $z=\tan(\theta_j/2)$ and write $M_i$ for matrix (1). The difference between the right and left sides of the scalar comparison after (1) is exactly
$$
 \sum_i (r_i,q_i)M_i(r_i,q_i)^\top
 +(g/2+zs)\left(1-\sum_i q_i^2\right).
$$
The sign of the last term matters if the rotation uses extra ambient dimensions. It is nonnegative because the $l_i$ are orthonormal. At $i=k$ the form equals $g(r_k-q_k)^2/2$. For the others, affinity in $z$ makes the two endpoint tests sufficient. Summing after multiplication by $y_j$ is valid because the partial isometry $\sum_j L_jK_j^\top$ has operator norm at most one and pairs with $XA$ to give $\sum_j y_j\langle K_j,AK_j\rangle$. Thus $f(p_k-\delta)\le (B-W+b_kw_k)/b_k$. Inverting gives the stated lower bound on $e_1$. Placing all other planes on task 2 and splitting $k$ attains it, including both endpoints.

In the two-plane range the diagonal bounds exceed $0.54$ and $0.146$, with product greater than $1/16$. When $s<1/2$, the correction to the second diagonal is at least $-1/(16(1+\sqrt3/2))$. The squared off-diagonal is at most $1/16$. The earlier first-interval proof needs only the scale orders and $p_1<p_2$ here. Case A covers equality. Successive chord slopes $-a_i/b_i$ are nondecreasing, so the same conditional mixture argument applies.

## Examples and boundary

The independent replay rotates the original columns with $A=I$, $G=L^\top$, then integrates a common uniform integer grid exactly. It checks all feasible plane candidates by inverting the task 1 price. For the same-order example the two losses are $41/68,201/340$ and their reversal, with task 1 gap $8/85$ above the randomized chord. For the alternating example $8/17<20/41$ violates the previous sine comparison. The checked excess budgets include all three vertices $0,4/41,314/697$ and a split on each arc.

**Overlapping candidates.** Take ordinary cosine and sine $(15,8)/17$ twice and singular lists $(1,1/5),(1,2/5)$. At $e_2=12/85$ the smaller plane can go fully to task 2, leaving $e_1=6/17$. Giving task 2 just a share $x=\arctan(13/84)$ of the larger plane uses the same budget. Then $f(x)=12/85$ and $f(p-x)=396/1445$. Task 1 pays $396/1445+(6/17)/5=498/1445$, saving $12/1445$. This demonstrates why the table compares every valid entry.

**Sufficiency boundary.** With tied unit scales and ordinary cosine and sine pairs $(15,8)/17,(8,15)/17$, choose $k=2$. Matrix (1) has determinant $-(7z/17)^2$, zero at the first endpoint and $-49/4624$ at the second. Case A still proves the price because the folds coincide. The dual test is sufficient and can miss sharp cases. A follow-up is whether an exact last-interval criterion can also handle such ties when the folds differ.

## Reproduction

Codex performed this independent AI audit using Python 3.11.15 and the standard library, without sampling. Run from the project root.

```sh
set -e -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
r=artifacts/tc-overnight/reviews/middle
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
(cd "$t" && python3.11 -B certify_same_middle.py | diff -u certify_same_middle.txt -)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
(cd "$r" && shasum -a 256 -c SHA256SUMS)
```
