# Independent review of the unequal folded angle law

I found no counterexample or proof gap in the pinned revision. The lower bounds hold for the stated product-unbiased, deterministic model. Under the reducing-plane, least-singular-value and commuting-remainder hypotheses, the constructions meet them for all budgets with at most two positive folds, and on the two outer intervals for every nonempty list. Subset sums also attain the linear bound. The proof leaves the general interior problem with three or more positive folds of unequal sizes open.

## Inputs and replay

The inputs in `artifacts/tc-overnight/shared/theory/` had these SHA-256 digests.

```
fc04fbbcd81499308864126eb831aa10e0607011f692a6a079d381b10c6067f3  unequal-planes.md
36e79446dec7660ad8eff3ca22becfd3623f84504c68a502633d111e0c3db5ab  check_unequal_planes.py
30f797daedb23ccf57d2910e52e87663dc4d9fa2cede4e51e71a4b8e0e8091ba  check_unequal_planes.txt
50cdb619eedd793f5bd60b3ec9319e25dcbc32884952280cdf022e44e5799cbb  principal-angles.md
2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f  nuclear-axes.md
```

I ran the first pipeline beside the inputs and the second beside this review, with pipe failure propagation enabled. Both gave empty diffs on Python 3.11.15. The independent script uses only the standard library.

```sh
set -o pipefail
python3.11 -B check_unequal_planes.py | diff - check_unequal_planes.txt
python3.11 -B check_review.py | diff - check_review.txt
```

## Scope and outer intervals

The integer second moment bound uses the product means entry by entry, so arbitrary dependencies allowed by those means are covered. Division by $s_t$ needs nonzero products. For attainment, every nontrivial principal plane lies in $\operatorname{im} A$. On the remainder every simultaneous eigenvector with at least one positive eigenvalue also lies there. Complete those directions through $\operatorname{im} A$ before extending to its orthogonal complement. Lifting and scaling a kernel basis then gives the common deterministic partial identity. Private singular axes isolate active directions, and the operator norm cap controls their active coefficients. This works with unequal ranks and redundant input columns. Feasibility starts at $N_2$ even without sharpness. The asserted optima, including simultaneous floors for the empty list, use sharpness. Equal images alone would permit noncommuting Grams.

I checked the clipped estimate used from the earlier note. Deleting a dimension changes an interval eigenvalue count by at most one by interlacing. The matched-vector path bounds changes under rotation by the sum of ordinary angles. In the column grouping, $b>1/\sqrt3$ limits a pivot to two retained columns. For the difficult pair with $Q=1+v^2$ and $\theta<T_0$, $\tan\theta\le v$ makes the bound on $\|w\|_2$ largest at $B=1$. The Hölder bound and scalar comparison (8) have the needed direction. In particular the cubic interpolation remainder is nonnegative since $k'''>0$ on $(0,1)$, and the tangent comparison may replace $1-v^2$ by $(d/\ell)(1-v^2)$ in the subtracted term since $T_0-\theta\ge0$. Thus the reduction to two lists of angles is justified.

If $B\le f(q)$, convexity of $I$ and $I(0)=0$ give $\sum v_{2j}\le I(B)$. Every nonempty tail of the target loses exactly $I(B)$ when one smallest entry is shortened, even with ties. Empty tails stay zero. Maximizing and then minimizing over the two clip identities therefore gives the required clip dominance for task 1. Integration is valid since $f(0)=f'(\ell)=0$. In the upper interval either $E_1\ge f(q)$ suffices or the same low-budget argument with tasks exchanged gives $B\ge F-f(q)+f(q-I(E_1))$. Inverting yields the displayed upper branch. The one-fold intervals agree everywhere and at $p=q$ the two-fold middle interval is a single point. The boundary $p=\ell$ requires no inverse derivative at $d$.

## Single-task estimate

The polar quantities satisfy $Q\le1$ and $H\ge Q$ by the singular-value hypothesis. Columns with $Q\le1/2$ cost at least $dQ$. Thus fewer than $r$ columns with $Q>1/2$ would consume at least $d$. For each selected column, $\sqrt{2Q}-Q\ge d$ forces $\rho<\sqrt2$ and hence strict pivot dominance. If the polar pivot magnitude were at most the norm of its residual, the ratio $H/\|x\|_1$ could be at most $\sqrt{Q/2}$, contradicting $H/(H+\Delta)>Q/(Q+d)$. A duplicated pivot costs at least $d$ because the two squared polar entries sum to at most one. Strict column diagonal dominance now gives independence, so exactly $r$ columns are selected. The selection fails at the cutoff. The unit row $(1,1)/\sqrt2$ has excess $d$ and neither column has $Q>1/2$. Its transpose gives a tied pivot at the same cost.

Taking a maximizing column in $ZA_0=B_0$ gives $K\le(w_j-a_j)/(1-a_j)<1$. Each graph replacement fixes the other $r-1$ vectors and projects orthogonally away from them. The pivot coordinate remains untouched by the projection. In the dominant-column case the other graph columns have norm below $1/4$, so substitution changes the outside tail by at most $A/4$ in either norm. The potentially delicate comparison of normalized costs also works when $r_0<A/4$. Indeed
$$
 r_0^2-(r_0-A/4)_+^2\le Ar_0/2,\qquad
 \tfrac34(2+A^2)-(1+A)=\tfrac34(A-2/3)^2+\tfrac16 .
$$
Together with $r_0\le B<1-A$ and $U(U+V)\ge2+A^2$, these prove $T(U^2-V^2)\le(3A/4)U(U+V)$ without dividing by $A$.

For the residual vector the half-angle identity and the two bounds at $\arctan(1/2)$ give $H<1/6$. The Taylor lower bound first implies $\omega<3/16$ and then, using $g^2\ge\omega(1+\omega/3)$, gives $H\ge\omega(1-g^2/2)$. In the smaller-$\theta$ branch $51/256<1/5$ is sufficient. In the other branch $0.9(\sqrt{10}+3)/5>27/25$. The spherical path changes the polar angle and tail direction orthogonally, so its speed is bounded by $z\sqrt{1+g^2}$. The selected signed tail coordinate is outside the pivot block. All other axes have already been restored, so the new line stays perpendicular to them. For $D=0$ or a zero tail no rotation is needed. The final packing uses $I(w)\le 2w I(E/2)/E$ on $[0,E/2]$ for $E>0$, or superadditivity on the residual budget when one angle costs more than half.

A small boundary example explains why shortening matters. For $v=(\cos b\cos a,\cos b\sin a,\sin b)$, taking the unshortened first two coordinates gives
$$
 f(a)+f(b)-(\|v\|_1-1)=(1-\cos b)f(a).
$$
This is positive for $0<a,b<\ell$. For the note's rational sine and cosine values it is $(2/2501)(4/13)=8/32513$. The replay confirms that the proposed smaller rotation fits.

## The middle interval

The motion argument extends to the signed piecewise linear test function. In the variable $\arcsin\sqrt{\lambda}$ the folded test has absolute slope at most one. Continuous slopes of the same bound vanishing near the endpoints approximate it after integration, allowing the trace derivative argument through repeated eigenvalues. The extra eigenvalues for unequal ranks are zero and the limiting test vanishes there.

For $f(q)<B<f(p)$ it suffices to treat $E_1<f(p)$. The lower outer result in both orders forces $E_i>f(q)$. The split deficit $s(E,x)$ is concave in $x$, increases with $E$ on its domain and takes its maximum at $t(E)$. The coordinate-only case therefore loses at least $s(E_-,q)$ from the sum of the two inverse costs. When $q\le R$, the smaller of $q$ and $I(E_--f(q))$ is at most both $R$ and $t(E_-)$. Its split into $z_i\le\delta_i$ stays within the increasing part of each deficit and also within the common domain at $E_-$. Concavity with zero intercept gives the needed subadditivity.

If $q>R$, the clip at $q$ forces two surviving nontrivial angles. Overlapping rotations are confined to a space of dimension at most three, where two planes share at least a line and a line contributes at most one angle. In disjoint coordinate pairs, the opposite space must occupy exactly one coordinate from each pair to produce two folds. This gives precisely the two rotation sizes, even for complements. Sorting them as $\alpha_i\ge\beta$ and testing with $|x-\beta|-\beta$ when $q<\beta$ gives $p+\beta-q\le\alpha_i+R$, including $p<\beta$. If $q>\beta$ and $\beta+\delta_j-q>0$, the replacement pair $(q,\beta+\delta_j-q)$ is more unequal with unchanged total, so concavity gives the remaining inverse-cost bound.

Convexity of $I$ makes $I(E)-I(E-f(q))$ increasing. Thus the larger right side comes from deducting $f(q)$ from the smaller cost, giving $p\le I(E_+)+I(E_--f(q))$. For $E_1\ge E_2$ this implies $E_1\ge f(p-I(B-f(q)))$. For $E_2\ge E_1$ it implies $E_1\ge f(q)+f(p-I(B))$. The minimum is therefore a lower bound, and both options are feasible. At the rational example the larger cost is $6/17$ and the smaller is $1172/3485$. Their inverse costs after deducting $8/41$ from the smaller add to $p$. The clipped witness genuinely misses this condition, since $2\min(c,\beta)\ge\min(c,p)+\min(c,q)$ follows from $2\beta\ge p+q$ while both witness costs are below the optimum.

## Independent finite checks

The checks illustrate the proof. They use exact integer or rational arithmetic except for the final spherical-distance test.

* In five dimensions, fix the first rotation by a signed permutation and vary the second ordered pair, sign, one of two rotations and every remaining coordinate subset on both sides. For the compression $H$ of one projection onto the other space, $K=H(I-H)$ has one positive eigenvalue per nontrivial folded angle. All 3,584 overlapping cases had $(\operatorname{tr}K)^2=\operatorname{tr}(K^2)$, hence rank at most one. All 1,536 disjoint cases gave the predicted eigenvalues, with two positive in 384 cases.
* In six dimensions the 240 rational matrix pairs have ranks two and three, one extra singular value $3/2$ after normalization, a redundant input column per task and a spare ambient axis. The two folds use half-angle tangents $1/3,1/11$. The script varies complementary directions, allocation, a common left rotation and separate right rotations. For a candidate budget $b$ in one plane it compares to $f(p-I(b))=\sin p(1+b)+\cos p\sqrt{2-(1+b)^2}-1$ by an exact sign test. All branches passed, including 20 mixed cases in the strict middle with both costs below $f(p)$. Direct elimination verified the graph bounds on the 275 eligible individual matrices, with nonzero off-diagonal pivot components in 167 dominant columns.
* Enumerating lists of four entries including zero from 15 multiples of $2\arctan(1/40)$ gave 3,060 candidates per side. I minimized over every matching first-task list for four target lists and each eligible small second-task list. Both outer comparisons passed in all 32 cases, with 20 equalities.
* On 2,499 three- and four-coordinate vectors, direct spherical distance and cost satisfied the shortening bounds within $2\cdot10^{-13}$. The unshortened projection overspent in 1,428 cases, detected by factoring out the residual length to avoid cancellation.

The next obstruction is whether a higher excess budget permits extracting several controlled coordinate rotations and bounding their overlaps. The one-column threshold argument alone cannot give that extension.

Independent replay SHA-256 digests follow.

```
82f559318183752b74c51c7915c96a9e4f6d3abe611f973866dd598039592e5e  check_review.py
41d829fad89144c56af292ddcf320a88ceb24ebc5dd5c636ff09a8d7bca2273d  check_review.txt
```
