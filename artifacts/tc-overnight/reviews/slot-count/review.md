# Independent review of the slot count and dictionary construction

**Verdict — supports all three parts under the stated assumptions.** I checked the [slot-count proof](../../shared/theory/routing-count.md) at `5d1b8221` and [assembly argument](../../shared/theory/routing-assembly.md) at `92d38952` against the [fixed-routing decoder](../../shared/theory/forest.md#contract). The [input manifest](inputs.sha256) identifies the full revisions, including the corrected [code](../../shared/theory/routing_count.py) at `f2a978b5` and [tests](../../shared/theory/check_routing_count.py) at `fe11f57b`. This independent model audit used checkout base `40977a9` and Python 3.11.15 with its standard library.

The result assumes integer width $k\ge1$, positive locally factored masses on each large class, stacked height $r_i\ge k$ there and freely designed real factor words. The support count characterizes a **uniform infimum above the relaxed second floor**. Its converse keeps the joint index law and allows a compatible source and encoder. Requiring an externally specified map of factor observations to indices could remove the witnesses. The generic statements concern Lebesgue measure in the full space of large-class means at fixed masses. All small-row means may then be chosen arbitrarily.

## Why the count controls the value

* Centering the two products separately works with dependent indices. A local subspace gives both best projected predictions. In the convex relaxation a fractional block has at least two interior eigenvalues by integer trace. Its symmetric perturbations have dimension at least three with at most two linear equations to preserve. Thus an extreme optimum is projective. A supporting slope yields the common price in (1). Compactness and nesting give the limit at the second floor. Neither step assumes positivity of the targets.
* Use private coordinates **before** column weighting. A common private row must annihilate every extended local kernel. On a full-rank large prediction its restricted row space is forced. If the ambient annihilator projects onto that space for every large set and onto all small coordinates, simultaneous row selection and interpolation realize the predictions. Independence outside each test set is sufficient. Dependences among extended kernels can also occur in compatible tables.
* For failure on support $J$ outside a target $T$, one equation per outside slot uses disjoint variables. Normalizing the tuple removes exactly one dimension on each nonempty chart. Each nonzero component solves for a separate column of $Z_i$, costing $k$ equations. The codimension bound is $1+|U_J\setminus T|-\sum_{i\in J}d_i$. For large $T$ include it in the count. For small $T$ remove at most $k$ slots. Under (C+) the singleton case with small $T$ needs its separate intersection check. The bounds are respectively one and two under (C) and (C+).
* For (C), nearby passing full-rank coordinates exist even when the desired coordinates have zeros or deficient rank. Starting with a slightly stricter budget absorbs the approximation error. This argument makes no promise of bounded entries or exact feasibility at the floor.
* Upon failure of (C), the global chart has $k(|U_J|-k)$ parameters and the local charts require $k\sum_{i\in J}d_i$. Rationality yields a nonzero polynomial vanishing on every global image in the chosen local charts. This step matters because a measure-zero image alone might be dense. Choose local coordinates off its zero set. Height permits full-rank stacked left factors, whose separate row blocks and local private words define deterministic products conditional on the indices. All observed masses are positive, so vanishing total error would give entrywise convergence. The chosen chart minors stay nonzero along a tail. Continuity of the row-space coordinates then contradicts the polynomial. The other classes and small rows can have zero targets.

## Uniformity in the price and both endpoints

For positive price, maximal combined rank ensures $Z$ has rank $k$. In a graph chart the $k(r-k)$ plane parameters and $(r-k)(q-k)$ free complement entries add $(r-k)q$ to the coordinate count. The equations $ZDW^\top=0$ use a nonsingular column minor of $ZD$. Both chart selection and elimination have finitely many rational alternatives, even with varying price.

Adding a **single common price** leaves at most $N-1$ parameters under (C+), giving a null projection to data. Under (C) it gives at most $N$ parameters in $N+1$ data-price coordinates. The product of the chart identities is a nonzero polynomial. Off the common zero set of its coefficients in price, only finitely many prices can be bad. This avoids taking an uncountable union of fixed-price null sets.

A repeated positive eigenvalue at fixed price costs two dimensions. Choosing the two-plane, two orthogonal rows of equal positive length, and remaining perpendicular rows uses
$$
2(r-2)+(2q-2)+(r-2)(q-2)=rq-2
$$
parameters, including $q=2$. For $r=1$ repetition is impossible. Adding price still gives a null projection. Thus generically the maximizing plane is unique at every positive price. Between the lexicographic regimes the constraint binds by positive-price optimality, so each such price fixes a single budget.

At either endpoint, at least $k$ priority slots give rank $k$ in the priority coordinates alone. With $a<k$ priority slots, all $a$ are retained and the compressed secondary matrix has rank at least $k-a$. The retained coordinates have joint rank $k$. A basis $J_0$ of $\ker Z_a^\top$ therefore gives $J_0^\top Z_b$ of rank $k-a$. The correct ambient directions are $P(P^\top P)^{-1}J_0$. The $a$ zero complement entries and $k-a$ secondary equations leave $q-k$ free entries per complement row. No variable price is used at either endpoint.

An exact check uses graph basis $p=(1,0,1,0)$, $s=(0,1,0,2)$ and orthogonal complement $q'=(-1,0,1,0)$, $t=(0,-2,0,1)$. Give priority to $u=p+s$. The remaining columns are $5p-2s,u+q',u+t$ with weights $1/6,1/3,1/2$. After compression the positive eigenvalues are $35/3,2/3,5/2$. The maximizing plane is spanned by $p,s$. Both rows of $Z_bD_bW_b^\top$ equal $(1/3,1/2)$, so only the difference vanishes. Imposing full secondary invariance would wrongly discard this solution.

## Boundary cases

In the six-bit cycle, writing $x=\tan\theta$ gives the two variable eigenvalues $1/(1-x)$ and $x/(1+x)$ for $0\le x<1$. At $x=3/4$ the larger equals the anchor eigenvalue four. The top two-plane remains unique. The incident masses $1/6$ and $1/3$ give the stated private multiplier $(1+x)/\sqrt2$. The limiting plane at $x=1$ has zero second excess. In the one-slot deficit example the three stacked first columns are orthonormal. Rank two costs at least one by acting on a unit kernel vector, and discarding the third column attains one.

For the tight crossing a leading direction $(x,1)$ near $x=0$ has price
$$
 \lambda=\frac{1+x-x^2}{3+8x-3x^2}.
$$
The excess losses are $(1+(1-x)^2)/(1+x^2)$ and $(1+3x)^2/(1+x^2)$. At $x=0$ they are $(2,1)$. Positive price forces both projected predictions, whose common restrictions have different ranks. Taking small negative $x$ approaches the value from feasible budgets with both common restrictions invertible. At $x=\pm1/10$ the common determinants have opposite signs in continuous local frames. The separating gaps, full projected ranks and positive second excess persist over the intervening interval under small perturbations. This supports the open-set claim with a moving budget.

The [signed example of an infeasible floor](../../shared/theory/signed-forest.md#infeasibility-and-an-unattained-floor) passes (C+) with one large class and one small row meeting it once. Two independent second columns force injectivity in the large class. Its zero second column must then be private zero, incompatible with the small row. This rules out dropping genericity from part 3.

### A separate three-class obstruction

Let $m=k=2$ and take $(0,1\mid2),(0,1\mid3),(0\mid2,3)$ with uniform rows and uniform conditional words in each task. Use the same **unscaled** columns $[e_1,e_2,-e_1-e_2]$ in each listed order. Distinct nonzero scalar multiples of the identity as source weights and inverse-scaled columns as private factors realize the targets with zero conditional variance. Every pair shares a basis, so every pair assembles. The union has four slots where (C) needs five.

The extended cross products of the two rows of each local matrix give a $3\times4$ matrix $K$ with Gram $I+2\mathbf1\mathbf1^\top$. An aggregate unweighted Frobenius perturbation of size $\delta$ changes $K$ by at most $2\delta+\delta^2/2$ in Frobenius norm. This follows by expanding each cross product and using the two original row norms $\sqrt2$. For $\delta<2/5$ the change is less than one, so the three rows stay independent and all local predictions retain rank two. A global private matrix would have rank two and annihilate all three extended vectors, impossible in four slots. Every mass is at least $1/6$, hence
$$
                   D_1+D_2\ge 2/75.
$$
Setting first words to zero and second words to a basis gives $(D_1,D_2)=(1,0)$. At the feasible positive budget $1/75$ the first loss is at least $1/75$ despite a zero relaxed bound.

## Construction and replays

The forced cuts have the claimed objective after subtracting the total demand. The all-source-side cut bounds the number of unit augmentations. For row selection every unsaturated restriction admits a separating linear functional. Along the row polynomial it excludes at most $h-1$ integers. Testing $1+v(h-1)$ candidates suffices, including the case $h=1$. Saturated restrictions stay saturated. This is a polynomial arithmetic bound after computing the planes. It excludes bit complexity and conditioning guarantees.

An earlier implementation at `9c17f901` consumed one-shot iterators during validation. For example `screen(iter([(0,1,2,3),(0,1,2,4)]),2)` passed a failing support and `realize(2,2,[],iter([(0,1)]))` returned zero rows. The revised implementation materializes the inputs. These failures and nested iterator cases now pass their regressions.

[Independent checks](check.py) and [expected output](check.txt) cover the following cases.

* Six slots split three per task give 10,700 families of one to three distinct large sets at width two. The count agreed with independence of the local kernels of the common rows $\mathbf1$ and $(0,1,5,29,149,907)$. The spare test agreed with independence outside each target after deleting one additional slot. There were 8,329 failures, 2,112 tight passes and 259 spare passes. Adding each possible small row to the latter gave 1,269 tight and 1,062 spare passes. These are finite checks of the count.
* For 18 local row spaces of rank two on three slots, classifying one or two common columns up to invertible change and optionally testing a small pair gave 970 fits and 326 rejections. The implementation agreed and the returned factors had the required local row spaces. The checks also cover the three-class obstruction, nonorthogonal endpoint, cycle and tight crossing.

Run from the checkout root. The default replay has no import from the subject. The optional comparison uses the same independent expected answers and checks the implementation. Both outputs matched, as did the [companion transcript](../../shared/theory/check_routing_count.txt).

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
r=artifacts/tc-overnight/reviews/slot-count
s=artifacts/tc-overnight/shared/theory
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
python3.11 -B "$r/check.py" --compare | diff -u "$r/check.txt" -
python3.11 -B "$s/check_routing_count.py" | diff -u "$s/check_routing_count.txt" -
```

## Settlement scope

Against the [project summary of Sao et al. OP4](../../../../drafts/gauge-floors-op4-notes.md), this supplies a sharp support test for a two-product vector-codebook reuse regime. Every sample pays for the three index fields and the public real books are free to design. The [GaugeFloors criterion](../../../../records/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md) still requires fixed-grid alignment and optimized stochastic rounding laws. Clipping, nearest assignments and optimization of index laws remain outside this result. The [algebraic decision fallback](../../shared/theory/source-rank.md#complete-invariant-for-freely-designed-words) assumes algebraic problem data or corresponding exact oracle access.

A useful next question is whether the finite candidate prices for a tight support can be located from small local minors before a global feasibility test.
