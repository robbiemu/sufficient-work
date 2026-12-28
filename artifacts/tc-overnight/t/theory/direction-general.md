# A centered-update test with an arbitrary validation gradient

The validation gradient may have a large component below the readout. Suppose the only information about each unseen candidate gradient is a length interval. There is a closed formula for the largest possible norm of the **difference** between the two centered body updates, conditional on which rows win. The selection constraint can make this much smaller than a sum of length bounds.

This leads to a single quartic test per proposed set. It is sufficient with any positive body dimension. It becomes necessary too when rows whose membership is fixed can move the population mean far enough, a condition checkable from the same bounds. For fixed affine dimension of the variable head gradients, polynomially many proposed sets suffice in exact arithmetic.

In a binary classifier with 64 examples, **all 601,080,390** choices of 16 out of a group of 32 are possible. The worst centered cosine has infimum $1627/1973$, even though the two selections can be disjoint. Two endpoint tests suffice and require no candidate side features. Determining the exact full selection can require all 32 relevant side features, including for an adaptive algorithm.

## What is observed

Use full gradients $(H_i,b_i)$ in disjoint Euclidean coordinates, with visible $H_i\ne0$ and
$$
 0\le L_i\le\|b_i\|\le U_i<\infty .
$$
The query is $(q,v)$, where $q\ne0$ and $\|v\|\le E$. A measured body gives $E=\|v\|$. For exact worst cases assume that either $v$ is fixed with this length or some query of length $\|v\|=E$ is possible, and that the $b_i$ can vary independently throughout these shells. Any further restrictions, including correlations between rows or labels sharing a prompt, preserve sufficiency. The [validation calculation](normalized-query.md) gives one way of obtaining these bounds from forward data. Its sharp joint test for a shared prompt uses extra information.

Put $a_i=q^\top H_i$, $n_i=\|H_i\|^2$. On $N$ candidates choose $0<k<N$ by descending score, then ascending ID. Let $S$ be the first $k$ by $a_i/\sqrt{n_i}$ and $F$ the unknown first $k$ by
$$
 (a_i+v^\top b_i)/\sqrt{n_i+\|b_i\|^2}.
$$
The omitted query normalizers are positive and common within each ranking. Take the centered updates of **full gradients** on both sets. Write $c=k/N$, $s_i=\mathbf1_{i\in S}-c$, $f_i=\mathbf1_{i\in F}-c$, so that
$$
 x=(p,\textstyle\sum_i s_i b_i),\qquad y=(r,\textstyle\sum_i f_i b_i),
 \qquad p=\sum_i s_iH_i,\quad r=\sum_i f_iH_i .
$$
These are the centered means multiplied by $k$. Assume $p\ne0$, a visible check. Our target is that both directions exist and $\cos(x,y)\ge\rho$ for a given $0<\rho<1$. All claims concern one checkpoint and exact population centering.

## How much can an exchange change the body update?

Let $K_i^+$ be the best key and $K_i^-$ the worst key, appending $-i$ to each score for lexicographic comparison. They use respectively the maximum and minimum over $L_i\le z\le U_i$ of
$$
 u_i(z)=\frac{a_i+Ez}{\sqrt{n_i+z^2}},
 \qquad l_i(z)=\frac{a_i-Ez}{\sqrt{n_i+z^2}} .
$$
Check endpoints and any stationary point inside, using derivative numerators $En_i-a_i z$ and $-En_i-a_i z$. A constant function needs one endpoint.

For a proposed $F$ put
$$
 K_-=\max_{j\notin F}K_j^-,\qquad K_+=\min_{i\in F}K_i^+,
$$
with score components $t_-,t_+$. The set is possible exactly when $K_-<K_+$. Indeed, choose a query body of length $E$ and a unit vector $e$ along it, arbitrary if $E=0$. All winners can take their best keys simultaneously along $e$ and all losers their worst along $-e$. Conversely these endpoints enclose every actual key. This also explains why the same formulas work when the validation body is known only through an upper bound.

For $T>E$ and a numerator $a$ for which the threshold is attainable on row $i$, define
$$
 R_i(T,a)=\min\left(U_i,\frac{aE+T\sqrt{a^2-(T^2-E^2)n_i}}{T^2-E^2}\right).
$$
Write $A=S\setminus F$, $B=F\setminus S$. On a possible set, the following number is the **exact supremum** of $\|\sum_i(s_i-f_i)b_i\|$.
$$
 D_F=
 \begin{cases}
 \displaystyle\sum_{i\in A}U_i+\sum_{i\in B}R_i(t_-,a_i),&t_-> E,\\[3pt]
 \displaystyle\sum_{i\in A}R_i(-t_+,-a_i)+\sum_{i\in B}U_i,&t_+<-E,\\[3pt]
 \displaystyle\sum_{i\in A\cup B}U_i,&\text{otherwise}.
 \end{cases}                                                     \tag{1}
$$

**Proof.** When $t_->E$, every winner must reach score at least $T=t_-$. This requires $a_i>0$, and squaring $a_i+Ez\ge T\sqrt{n_i+z^2}$ gives a quadratic whose larger root gives the displayed limit. Every winner can take its largest allowed length along $e$, subject to priority at equality. If equality loses to the pivot $K_-$, feasibility gives a strictly better score somewhere in the interval. Approach the length limit from that point through lengths with strictly better score. The quadratic is convex with the allowed lengths between its roots.

Every loser may take $-U_i e$. For $a_i\ge0$ this gives its worst score, and for $a_i<0$ the result is negative. Thus the maximal losing key remains $K_-$. All terms in the exchange point along $-e$ after applying their signs. This attains the triangle bound in the limit. For $t_+<-E$ negate scores, reverse priorities and exchange winning and losing roles.

In the remaining case use $U_i e$ for every winner and $-U_i e$ for every loser. If $u_i(U_i)$ falls below its maximum, then $a_i>0$ and the function has decreased toward its limit $E$, so this endpoint is strictly above $E$. Likewise a losing endpoint above its minimum is strictly below $-E$. Unchanged endpoints already respect the cut, and the changed ones preserve it because $t_-\le E$ and $t_+\ge -E$. This proves (1), including fixed lengths and $E=0$. ∎

## A quartic for the direction

Set $P=\|p\|^2$, $R=\|r\|^2$, $C=p^\top r$ and $D=D_F$. For each possible $F$ require
$$
 \begin{split}
 4C&\ge D^2,\\
 [C+z(z-D)]^2-\rho^2(P+z^2)(R+(z-D)^2)&\ge0
 \qquad\text{for every real }z .                                   \tag{2}
 \end{split}
$$
The first line keeps the sign before squaring. The polynomial has positive leading coefficient, so it suffices to check its real stationary points. For rational data the replay instead tests for roots of odd multiplicity.

**Sufficiency.** For fixed visible parts and a fixed body difference of length $\delta$, consider the margin
$$
 x^\top y-\rho\|x\|\|y\|
   =J-\tfrac12(\|p-r\|^2+\delta^2)-\rho\sqrt{J^2-K^2},
$$
where $J=(\|x\|^2+\|y\|^2)/2$ and $K=(\|x\|^2-\|y\|^2)/2$. Write the bodies as $u+d/2,u-d/2$ with $\|d\|=\delta$. Then
$$
 J=(P+R)/2+\|u\|^2+\delta^2/4,\qquad K=(P-R)/2+u^\top d.
$$
At fixed $\|u\|$ the displayed margin is smallest for smallest $|K|$. If $|(P-R)/2|\ge\|u\|\delta$, a collinear choice suffices. Otherwise shorten $u$ to length $|P-R|/(2\delta)$ and align it to make $K=0$. This can only improve the minimum since the balanced margin increases with $J$. For $\delta=0$ one axis already suffices. Thus every negative margin has a scalar witness.

For scalar bodies $z,w$ the margin is concave in $w$ with $z$ fixed. A negative value for $|w-z|\le D$ gives one at $w=z-D$ or $w=z+D$. Negating both scalars interchanges the two tests. Therefore (2) is exactly the free-center condition that the margin be nonnegative for all body pairs at distance at most $D$. It also excludes $r=0$. In that case the first line forces $D=0$ and a sufficiently small nonzero $z$ violates the second. This proves sufficiency without imposing any hypothesis on the common body center.

### When the quartic is necessary

Some rows have fixed membership under every completion. A row is compulsory when fewer than $k$ other best keys beat its worst, and impossible when at least $k$ other worst keys beat its best. These tests follow by the same simultaneous choices used for $K_\pm$.

Take a collection $I$ of compulsory rows in $S$ and impossible rows outside $S$, all with $L_i=0$. It can be empty. Its contribution to the common body center ranges over a ball of radius
$$
 B_I=\sum_{i\in I}|s_i|U_i.
$$
In particular such rows can be varied with all other bodies held fixed without changing $F$. The rows in $I$ keep their membership and the ordering of the other rows stays fixed.

For a failed test on a particular $F$, a true violation follows if
$$
 B_I\ \ge\
 \sum_{i\notin I}\frac{|s_i+f_i|}{2}U_i+
 \sqrt{\frac{\|p-r\|^2+D_F^2}{2(1-\rho)}} .                         \tag{3}
$$
Indeed take a negative scalar margin from (2). Its center has absolute value less than the square root in (3), since the margin is at least $(1-\rho)J-(\|p-r\|^2+D_F^2)/2$. Realize the exchanges of (1) along an axis, approaching the supremum if necessary. Orient the scalar witness to match the direction of the difference. The first term on the right bounds the center already contributed by all other rows. The ball from $I$ can supply the correction. A strict negative margin persists by continuity as the exchange length approaches its limit. Only one body coordinate is needed.

Thus (2) is necessary and sufficient under (3) for all tested sets. One may check (3) only upon a failure. A failed quartic without enough evidence about the center can simply lead to abstention. This distinguishes the formula for the exact exchange norm from the extra hypothesis for an exact angular test. The [zero-body validation test](normalized-direction.md) treats bounded centers exactly in its own setting.

When $P=R$, zero center minimizes the margin for fixed $D$. Equation (2) reduces to
$$
 C-D^2/4\ \ge\ \rho(P+D^2/4).                                       \tag{4}
$$
A direct zero-center realization can then establish sharpness with much smaller bounds than (3) asks for.

## How to avoid enumerating the possible sets

Before squaring, (2) asks for
$$
 p^\top r+z(z-D)-\rho\sqrt{P+z^2}\,\|(r,z-D)\|\ge0
 \quad\text{for all real }z .
$$
For each fixed $z$ this is a concave function of $(r,D)$ required to be nonnegative. Passing therefore extends to convex combinations. The same observation lets one check a line segment by its endpoints even when many sets project to interior points.

For general data, split the possible sets into at most $2N$ cases. In each case specify the permitted roles of every row, then take any $k$ winners respecting those permissions.

* Pick a pivot $j$ outside with $K_j^-=K_-$. Allow another row $i$ outside if $K_i^-<K_j^-$ and inside if $K_i^+>K_j^-$. When $t_->E$ this is the first case of (1). Otherwise impose the additional condition that each winning best score is at least $-E$, giving the last case.
* For the remaining sets pick a pivot $j$ inside with $K_j^+=K_+$ of score below $-E$. Allow another $i$ inside if $K_i^+>K_j^+$ and outside if $K_i^-<K_j^+$. This is the second case of (1).

These inequalities give exactly $K_-<K_+$ with the specified pivot and case, including equality of scores with distinct priorities. Discard infeasible counts. Within a case, $D_F$ is a sum of charges $d_i^+$ for winning and $d_i^-$ for losing, fixed by (1) and zero when the row keeps its head status. Thus $(r,D_F)$ is a constant plus a sum of exactly $m$ optional vectors
$$
 v_i=(H_i,d_i^+-d_i^-)
$$
for the required remaining count $m$.

It suffices to test the vertices of the convex hull of these sums. Each vertex uniquely maximizes a linear functional on the distinct sums. One can see this by separating the point from the compact hull of all the others using its nearest point there. A small perturbation keeps this maximum and avoids ties between distinct $v_i$. So every required vertex occurs by choosing the first $m$ vectors in some descending order of $w^\top v_i$. Identical vectors can use ID. If a failed vertex is represented by several sets, (3) for any one of them proves failure.

Here is one elementary enumeration. Work in dimension $d'$ equal to the rank of the pair differences $v_i-v_j$. Keeping independent columns of the matrix of differences suffices, since it preserves every attainable vector of pairwise comparisons. At rank zero there is only one sum. Otherwise for every independent choice of $d'$ differences and signs solve the equations
$$
 w^\top(v_i-v_j)=\pm 1
$$
in these coordinates, retaining directions with no tie on any distinct pair. This covers every strict sign pattern. Indeed scale a direction in that pattern until every prescribed signed difference is at least one. If the tight constraints do not span, move orthogonally to them toward a new tight constraint. Such a direction exists since the differences span, and the first new tight constraint increases the rank. Iterating gives an enumerated solution. No assumption of general position is needed.

For $M$ optional rows there are at most $2^{d'}\binom{\binom M2}{d'}$ systems per case, with $d'$ at most one plus the affine dimension of the optional heads. This is a polynomial bound at fixed such dimension, in exact arithmetic operations and bounded-degree polynomial tests. It can be expensive even in modest dimension. Computing the head products, finding the dimension, comparing and sorting projected rows, forming sums and checking (2) all cost work. Exact sign tests on sums of radicals may have large bit costs even if individual inputs are rational. The replay uses instances with rational values in (1).

## A sharp family with no candidate side reads

Use a binary logistic classifier with readout $w$, adapter parameters $\theta$ and features
$$
 h_i+e_0(v_i^\top\theta),\qquad
 \text{logit }(\log 2)\,w^\top[h_i+e_0(v_i^\top\theta)] .
$$
Here $e_0=(1,0,0)^\top$. Work at $w=e_0,\theta=0$. The $v_i$ are independent unread side features with certified norm limits. They may be stored fields of distinct records. The adapter is initialized at zero so the base forward uses only $h_i$. All examples have label one and positive logits.

Take $N=4m$, $k=m$ and assign increasing IDs by group. The validation example is separate.

| Group | Count | $h_i$ | Allowed $\|v_i\|$ |
|---|---:|---|---:|
| A | $m$ | $(1,0,3)$ | $[0,1]$ |
| B | $m$ | $(1,0,-3)$ | $[0,10]$ |
| C | $2m$ | $(1,-24,0)$ | $[0,2]$ |
| Validation | $1$ | $(3,1,1/18)$ | $1/3$ |

Use the negative loss gradients throughout. The multiplicative factors from cross-entropy are $(\log 2)/3$ on every candidate and $(\log 2)/9$ on validation. Dropping these positive factors preserves both orders and the centered cosine. This gives $H_i=h_i$, $b_i=v_i$, $q=(3,1,1/18)$ and $E=1/3$. The validation norm can be guaranteed by construction, or its computation must be charged. No rotation of a known validation body is needed.

A and B have squared head norm ten and numerators $19/6,17/6$, respectively. C has numerator $-21$. The head selects all A at a strict cut. The least A key has score
$$
 T=\frac{17}{6\sqrt{11}}>E
$$
at body $-e$. All C score below $E$. Each desired A or B winner can take zero body and beat $T$. Unwanted A can take $-e$ and unwanted B can take $-10e$. Hence every $m$-subset of A and B is possible.

If $j>0$ B rows enter, at least one A loses and the largest losing minimum score is $T$. The longest B radius in (1) is $17/5$, since
$$
 (17/6+17/15)/\sqrt{10+(17/5)^2}=T
$$
on the decreasing branch. Equality favors A. Thus for all $0\le j\le m$,
$$
 p=(0,12m,3m),\qquad r=(0,12m,3m-6j),\qquad D_F=22j/5 .
$$
Only $j=0,m$ need checking by convexity. At zero the updates coincide. At $m$ use (4), with $P=R=153m^2$ and $C=135m^2$. The resulting guaranteed cosine is
$$
 \frac{135-121/25}{153+121/25}=\frac{1627}{1973}>\frac{82}{100}.
$$
Using the unconditional sum of radii $11m$ in place of $22m/5$ would give only $419/733$ in this test.

For sharpness choose all A at $-e$ and all B at $ze$ with $z$ approaching $17/5$ from below. All B win. Give every C the body $(z-1)e/2$, which fits even a $6/5$ bound. This puts the common center at zero, so the guaranteed value is the exact infimum. At $z=17/5$ itself the tie goes to A. The strict priority has a visible effect on attainment.

### Why controlling the center matters

With $m=1$ keep the same heads and validation body and instead require every C body to be zero. Equation (1) and the feasible sets are unchanged. Now the infimum is **strictly larger**. For a B win, reaching the previous infimum in the closure would require $D=22/5$ and zero common center. Indeed $P=R$ gives the lower bound $(C-\delta^2/4)/(P+\delta^2/4)$ at exchange length $\delta$, strictly decreasing here, and any nonzero center increases the margin at the target. Equality in the triangle bound at $22/5$ requires antiparallel bodies of lengths $1$ and $17/5$. Their sum is nonzero and the common center with zero C bodies is one quarter of that sum. Compactness in fixed finite dimension excludes even a sequence tending to the old infimum. This is a boundary for using the free-center test as a converse.

## What the information saves

The direction diagnostic uses the head forward, the validation head and norm information, the side-feature norm limits, the counts and the scalar comparisons above. With the family promised, inspecting its visible fields and producing the head IDs takes $O(N)$ work. There are no candidate side reads. It assures a centered direction despite possible zero top-set overlap. The guarantee does not give the exact full set.

In the observation model a candidate side read reveals that row's $v_i$ and no other hidden information. Even giving away the full validation vector, an exact full top-set procedure needs **all $2m$ A and B reads on one fixed panel**. Set A bodies to $-4e/5$, B to $-e/4$ and C to zero. The scores in the next display are positive and omit the query norm. Their squares satisfy
$$
 \underbrace{289/396}_{\text{A at }-e}
 <\underbrace{121/161}_{\text{B at }-e/4}
 <49/64
 <\underbrace{841/1064}_{\text{A at }-4e/5}
 <\underbrace{289/360}_{\text{B at }0}.
$$
Every A wins on the panel. Changing any one A to $-e$ or any one B to zero changes the selection. A deterministic algorithm skipping that row would receive identical replies on the two panels. Reading A and B always suffices, since C cannot enter. This lower bound is for independent side fields, with no aggregate oracle or preliminary index encoding them.

For the separate [fixed-cutoff question](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md), take strict full cosine cutoff $63/(4\sqrt{3277})$. Since $\|(q,v)\|=\sqrt{3277}/18$, this is the unnormalized key cutoff $7/8$. The same single changes flip their individual decisions. Reject every C without reading it and evaluate all A and B exactly. This saves $2m$ of $4m$ candidate reads against inspecting every row, and is optimal on the displayed panel. A direct scorer with the same information can use this shortcut too.

For unstructured inputs charge all candidate and validation forwards, certification of the bounds and any validation reverse used, the endpoint comparisons and all vertex and polynomial work. On abstention perform exact scoring, reusing information or charging recomputation. Forming an actual update on $S$ or measuring the exact pool mean may require additional side reads. No elapsed-time, frequency, training-trajectory or floating-point claim follows. A next question is whether forward bounds on **correlated** adapter streams leave a similarly small collection of projections to check.

## Replay

Run `python3.11 -B direction_general.py` and compare [the transcript](direction_general.txt). The [standard-library replay](direction_general.py) uses rational arithmetic. It checks the sign test at multiple roots, the three pivot cases and priority, and the projected hull on small panels. It verifies the family directly, including every one-row change in the lower bound at $m=16$. Construction of the hidden gradients for those checks is separate from the diagnostic.

The [earlier pilot calculation](pilot_direction.md) uses an observed pilot and a free common center. The [zero-body case](normalized-direction.md) gives an exact small-block test that can retain center restrictions. The [direction cap](direction-cap.md) treats worst-case row probes without the present structural observations. These are different guarantees for the [LESSER §6 question](https://arxiv.org/html/2610.03702v1#S6).
