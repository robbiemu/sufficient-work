# One nonlinear check versus an exact linear measurement count

Can a cheap summary settle both signs of a training decision? For [T](../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md), the following example has **three features**, an unbounded number of classes and a fixed nonzero cutoff. A sum of squares computed once certifies every candidate in a specified region. It costs one linear scan of the head and one retained validity bit. At the same successful heads, a universally sound reader restricted to exact linear measurements must determine every remaining weight coordinate to certify **acceptances at two distinct indices** of the kind below. We give the exact count for mixed batches.

The example exploits a public prediction of the head's shape. The producer can read the entire head. A reader allowed arbitrary nonlinear preprocessing can use the same test. The comparison concerns which information survives the scan. It gives no lower bound on all calibration or training algorithms, and no prevalence estimate for learned heads.

[Linear information criterion](tc-linear-screens.md) · [Rational selector](../scripts/exact_tc_t2_template.py) · [Lean challenge](../lean/DecisionCertificates/StrictCutoff/CurveChallenge.lean) · [Proof](../lean/DecisionCertificates/StrictCutoff/Curve.lean) · [Independent controls](../artifacts/tc-decision-sprint/template/review.py)

## Head, public template and cutoff

There are $N\ge1$ ordinary classes $i=1,\ldots,N$, validation label $t$ and distinguished class $j$. At one frozen linear softmax head, take
$$
 W_t=0,\qquad W_j=(2,0,0),\qquad v=(1,0,0),\qquad
 x_s=(1,s,s^2+z),\quad 1\le s\le N,\quad |z|\le1/40 .
$$
The two special rows are checked once. Start with integer $s$ and candidate label $y=s$. The extension to a common fixed label and neighborhoods of $s$ is below. Use $p=\operatorname{softmax}(Wx_s)$, $q=\operatorname{softmax}(Wv)$. The decision concerns the actual dot product of the two head gradients. Accept if and only if
$$
 S=(x_s^\top v)(p-e_y)^\top(q-e_t) > 1/4.
$$
The feature product is exactly 1. The threshold is exactly representable in binary. Both special rows and the validation features are public in the comparison.

Let $\pi_i$ be 1 on odd indices and 0 on even ones. More generally any **fixed public** binary pattern works. An arbitrary pattern carried in a file would cost $N$ bits. The ideal ordinary rows are
$$
 W_i^*=(4-8i^2,\ 16i-3\pi_i/i,\ -8).
$$
For an actual ordinary row write its first three entries as $(a_i,b_i,c_i)$. Center its polynomial at the index $i$ to get
$$
 A_i=a_i+ib_i+i^2 c_i,\quad B_i=b_i+2ic_i,\quad C_i=c_i.
$$
A sufficient test on the head is
$$
 D=\sum_{i=1}^N
 \left[(A_i-(4-3\pi_i))^2+(B_i+3\pi_i/i)^2+(C_i+8)^2\right]\le1/16. \tag{1}
$$
This measures error in the **centered coefficients**. It permits nonzero error. The check implies the absolute value of every bracketed deviation is at most $1/4$. Checking this maximum directly is also sufficient, can pass more heads and avoids summing many rational denominators. Both tests are nonlinear in the entries.

**Reader.** If the setup check passes and the feature and label match the rule, return $\pi_s$. Otherwise request the exact score and strict comparison. No candidate head row is read on the passing path. The validity bit refers to the same immutable head, ordering and template.

## Proof including a simultaneous perturbation

Write $w_i(u)=a_i+b_i u+c_i u^2$. With $m=u-i$ the ideal polynomial is
$$
 w_i^*(u)=4-8m^2-3\pi_i u/i .
$$
For the checked head, its error is at most $(1+|m|+m^2)/4$ and $|c_i|\le33/4$. In particular $w_i(0)\le-3-7(i-1)$. The validation mass of ordinary classes is at most $e^{-3}/(1-e^{-7})<1/6$.

At $u=s$ the selected ordinary logit is within $1/4+33/160<1/2$ of $4-3\pi_s$. Each other ordinary logit, **even after an additional increase of up to 3**, satisfies
$$
 W_i x_s+3 \le 4+1/4-(30/4)(s-i)^2+33/160+3
 \le -1/32-7(|s-i|-1). \tag{2}
$$
The first inequality uses $|s-i|\le(s-i)^2$ for the linear deviation. Each side of the index $s$ therefore contributes at most $e^{-1/32}/(1-e^{-7})<1$ to the unnormalized mass. For instance use $e^{-1/32}\le32/33$ and $e^{-7}<1/128$.

For any ordinary label $y$, clearing the positive candidate denominator puts the coefficient of each candidate mass at
$$
 h_i=q_i-\mathbf1_{i=t}-q_y-1/4.
$$
Write $B=e^2$ so $7<B<9$. The validation bounds give $q_j>6/7$, $q_i<1/48$ for ordinary classes, $1/2<h_j\le3/4$, $h_t\ge-61/48$ and
$$
 -13/48\le h_i\le -11/48\quad (1\le i\le N).
$$
Let $Y$ be the mass of the selected index $s$ and $R$ the sum of other ordinary masses.

* For $\pi_s=1$, the selected logit is at most $3/2$. Hence $Y<11/2$, $R\le2$ and the cleared sum exceeds $7/2-61/48-(13/48)(11/2+2)=19/96$. The denominator $1+B+Y+R$ is below 18.
* For $\pi_s=0$, the selected logit is at least $7/2$. Then $Y>4B$ and the cleared sum is below $(3/4)B-(11/48)Y<-Y/24$. The denominator is less than $2Y$ when $R\le2$. The **sign** conclusion needs no upper bound at all on the other ordinary masses.

Here $4<e^{3/2}<11/2$ follows from $8/3<e<3$. Both cases have $|S-1/4|>1/96$. With validation and both special logits held fixed, changing the selected candidate logit by $+3$ in the first case or $-3$ in the second case **reverses the decision**, even while every other ordinary logit changes by as much as three in either direction. This property of a whole face of the perturbation cube is stronger than independent one-coordinate flips.

### Labels and neighborhoods

The argument used only that $y$ was ordinary. The same fixed $y=1$ for **every** feature works, and so does any assignment of ordinary labels. If $y=j$ the score is nonpositive because the validation residual is largest at $j$. If $y=t$ the score is at least $(1-p_t)(1-q_t)>(7/8)^2$. These two special-label shortcuts need no additional head reads on the checked family.

There is also room to vary the second coordinate. Put $x=(1,u,u^2+z)$ with $|u-s|\le\eta=1/4096$. The selected logit error from its template value at $s$ is at most
$$
 1/4+(3+1/4)\eta+(8+1/4)\eta^2+33/160<1/2 .
$$
For an ordinary peer at distance $k=|i-s|\ge1$, the shifted upper bound becomes
$$
 4+1/4+(k+\eta)/4-(31/4)(k-\eta)^2+33/160+3.
$$
At $k=1$ this is below $-1/32$ and the decrease for each unit increment exceeds 7. All mass and decision bounds still apply. These neighborhoods allow arbitrarily many distinct features and logits. The [label theorem](../lean/DecisionCertificates/StrictCutoff/Label.lean) proves the uniform gap and both special-label comparisons at the central position. The [neighborhood proof](../lean/DecisionCertificates/StrictCutoff/Jitter.lean) covers both closed endpoints and allows peer increases up to $3+3/4096$ and an error of $3/4096$ on the selected logit shift.

## Exact linear cost for a mixed batch

Consider the [linear measurement model](tc-linear-screens.md), granting **all** validation logits and both special rows for free. The unknowns are the second and third entries of the $N$ ordinary rows. Any measurement is allowed to mix them. Count the rank $k$ on these $2N$ free coordinates. Every choice of measurements must be based on public data and preceding answers, including any setup pass. The reader must be universally sound even on heads that **fail** (1). If the promise of a pass is given free, the lower bound disappears.

Select one candidate per feature index $s$, with ordinary label, within the region above. Fix requested outputs comprising $a$ acceptances and $r$ rejections at a checked head. Then the minimum rank for certifying all those outputs simultaneously before exact fallback is

| Accepted examples requested | Minimum rank |
| --- | ---: |
| $a=0$ | $r$ |
| $a=1$ | $N+r$ |
| $a\ge2$ | $2N$ |

This is sharp over real heads with real probes, and also for rational heads, features and rational probes with unbounded exact answers. No finite-word restriction is used. The affine perturbations keep the public information fixed. The comparison gives the nonlinear reader no promise about the incoming head either. It earns its validity bit by scanning.

**Upper bounds.** A rejection needs only the selected ordinary logit and the public coefficients. The $7/2$ test already forces it. One acceptance can read all $N$ ordinary logits at its feature, plus one own logit for every requested rejection. Two linearly independent accepted directions determine both free coordinates of every row. The strategy can be fixed from the template before evaluating the unknown head. On a different head test the inequalities, evaluate a determined full score exactly if necessary and defer any remaining cases. The counts are of information, separate from exponentiation or solving for the two coordinates.

**Lower bounds.** Freeze the actual measurement path. For each candidate let $d_s=(u,u^2+z)$ be the free part of its feature. These two-vectors are pairwise independent for distinct indices, since the slope $u+z/u$ differs from $s$ by less than $1/20$. All ordinary coefficients are strictly negative. To certify one acceptance the transcript must therefore determine every ordinary logit on $d_s$. Any low logit varying on its kernel could be sent high enough to reverse the decision. This holds on rational inputs as well by scaling a rational null direction. These $N$ forms are independent. Two such features force rank $2N$.

When no acceptance is requested, vary just the second entries of the $r$ selected rejecting rows. If $k<r$, a nonzero perturbation of these entries is invisible. Choose an index $s$ with largest absolute perturbation. Orient and scale the vector so the selected logit at that feature decreases by 3. This changes every other logit there by at most 3, preserves the transcript and forces acceptance by (2), a contradiction.

With one acceptance at index $b$, restrict now to the $N$-dimensional space where every row perturbation is a multiple of a fixed nonzero vector perpendicular to $d_b$. The transcript has rank $k-N$ on that space because its row span contains the $N$ independent accepted-logit forms, whose common kernel is exactly this space. If $k-N<r$, use an invisible direction supported on the rejecting rows as before. The chosen perpendicular has nonzero product with $d_s$, so one common rescaling again decreases the selected logit by 3 and changes the rest by at most 3. This proves the last necessary inequality.

The rank counts and the physical row counts differ. For instance, one read of the entire weight vector for a class supplies up to two independent unknown scalars. Even if this is charged as a single row read, any guaranteed ordinary-label acceptance forces access to **all** ordinary rows in a row-only model.

### Worked example and a limit on extrapolation

Take $N=2$, $W_1=(-15/4,13,-8)$, $W_2=(-28,32,-8)$. Only $A_1$ differs from the ideal, by $1/4$, so (1) passes at equality. At $s=1,z=-1/40$ the first logit is $29/20$. At $s=2,z=1/40$ the second is $19/5$. The two answers are accept and reject, including when $y=1$ throughout. The table requires three independent scalar forms for the mixed pair. The reader can measure both ordinary logits at the first feature and the second ordinary logit at the second. A sum of second entries cannot suffice. Adding $3$ to the first and subtracting $3$ from the second leaves the sum unchanged and reverses the first answer.

A different failure occurs if the test is simply ignored. In the ideal two-row bank decrease the second entry of row 2 by $3/2$. This shifts its own logit by $-3$ at $s=2$, changes a rejection to an acceptance and breaks the quadratic test. The reader must defer.

Only **one** selected example per index was used in the table. Different examples at one index need not have different slopes. For $s=1$, both $u=1,z=0$ and $u=1+1/4096,z=u(1-u)$ give slope 1. In contrast, several different $z$ values at a single rejected index and fixed $u$ do not automatically cost just one linear form. Changes along each coordinate separately can reverse outputs without giving a collision in the measurement kernel. If both outputs are the sign of a sum, one sum suffices even though each positive coordinate move at zero reverses its sign test. The [Lean fixture](../lean/DecisionCertificates/StrictCutoff/LinearFixture.lean) checks this distinction.

There is a sharp [repeated-feature extension](tc-repeated-features.md). On $r$ rejected indices more than $r$ distinct slopes require at least $r+1$ scalar linear measurements. That many suffice in smaller neighborhoods even with arbitrarily many distinct slopes. The same note gives a finite-height bound when the exact responses or normalized measurement coefficients have controlled size.

## Savings and price of the test

Let $M$ ordinary candidates arrive after preprocessing, in any order. The test uses $O(N)$ operations and one scan of $3(N+2)$ rational entries. Within the setup domain it keeps one bit plus dimensions and the public rule. The template for parity is computed by index. A candidate takes a constant number of exact operations to check the position, feature offsets and label. No normalizer, exponentials or input-specific table of answers is required on a pass.

If $F$ candidates need fallback, request exactly $F$ full scores. For a matched factorized baseline that evaluates the validation logits once and each indexed candidate in full, this saves $M-F$ exact scores and $(M-F)(N+2)$ candidate row products. A lazy reader also avoids the validation product if $F=0$. Otherwise charge the full validation pass once per batch containing a fallback and all $F(N+2)$ fallback candidate dots, each of width three. The original head must be available for fallback. Construction is paid even when the test fails. In particular this does not imply a speedup for a short batch, a failed test, a baseline sharing known validation rows or an algorithm exploiting the same template.

On a full pass $O(N+M)$ arithmetic replaces $O(NM)$ pairwise head-row work under this convention. The scalar cost model does not grant unit-cost arbitrary precision. The maximum test uses only a constant number of rational operations on each row. With $b$ input bits per rational, its intermediate lengths are $O(b+\log N)$ per row. Directly adding the squared deviations with unrelated denominators can cost $O(N(b+\log N))$ bits for a running rational. The [selector](../scripts/exact_tc_t2_template.py) exposes both modes. For finite rational inputs, a fallback returns its exact exponential-sum representation and uses the [strict comparator](../scripts/exact_tc_t2_fallback.py) with equality detection and outward refinement. No uniform finite precision is claimed.

Run `python3.11 -B scripts/exact_tc_t2_template.py`. On the [16-index example](../artifacts/tc-decision-sprint/t-template.json) the setup reads 54 entries. With three distinct positions per index, all 48 labels set to 1, the guard returns 24 acceptances and 24 rejections, replacing 864 candidate row products. Two additional examples just outside the feature windows require 36 candidate products and 18 validation rows. A dense evaluation of these 50 candidates takes 900 candidate products and 18 validation rows. A [separate check](../artifacts/tc-decision-sprint/template/selector_check.py) verifies both setup rules, 6,395 early flags, 1,600 fallback scores, 155 validation passes, and ties with neighbors $2^{-120}$ away. The counters record algorithmic work. The extra control comparisons are separate.

This positional hypothesis is substantial. In particular the known assignment of indices to weight rows and the public binary pattern carry structure. Giving a separate nonlinear preprocessor the same scan lets it reproduce the bit, while treating the entire head as free advice trivializes the problem. The conditional statement answers T's specified cost-and-decision question in this model. The [pinned head tests](tc-mean-screen.md) use a different summary.

## Formal boundary

The [scalar challenge](../lean/DecisionCertificates/StrictCutoff/TemplateChallenge.lean) and [proof](../lean/DecisionCertificates/StrictCutoff/Template.lean) derive strict comparisons of the normalized gradient score from mass bounds and then from separate, distinct distance indices on each side. They require the [three exponential laws](../lean/DecisionCertificates/StrictCutoff/MassAlgebra.lean). The [curve proof](../lean/DecisionCertificates/StrictCutoff/Curve.lean) reduces (1) to elementwise bounds, proves the tail estimates and derives the exact comparison in both the original and perturbed cases. `Curve.checked` uses a correct fallback only when needed. The position and class-list hypotheses specify what constitutes a valid input. $H=1$ is supplied directly.

The [adaptive linear challenge](../lean/DecisionCertificates/StrictCutoff/LinearChallenge.lean) and [proof](../lean/DecisionCertificates/StrictCutoff/Linear.lean) prove the existence of a unit maximum-norm kernel vector over the rationals and constancy of an adaptive transcript on its kernel. [`Panel.necessary`](../lean/DecisionCertificates/StrictCutoff/CurveLinear.lean) connects those statements to the computed strict comparisons. It works on **rational perturbations of the selected second coordinates**, one per selected label, with an explicit lift into the ordered field and step $3/s$. The proof assumes the decision producer is universally sound at every perturbation. It concludes that claiming $n$ selected labels requires at least $n$ scalar observations. In applying this to an arbitrary batch reader, set unselected indices to have no key, use the usual rational embedding and restrict the transcript and outputs to the chosen labels. Existence of the real exponential, the full mixed-rank profile, complexity and the code-to-math correspondence are outside these Lean theorems.

The [two-row Lean instance](../lean/DecisionCertificates/StrictCutoff/CurvePair.lean) constructs the rational lift into the ordered field and proves the general step identity. `Pair.exact_two_of_exp` instantiates the setup boundary example at $y=s$. With only the two second entries variable, two probes suffice and one fails for the full pair of outputs. With the third entries free too, the written profile instead requires three. The high and target indices are interchanged relative to Python, which is just a permutation of classes. [Independent interval checks](../artifacts/tc-decision-sprint/template/independent_pair.txt) also cover the endpoint offsets. `Label.solve` and `Label.of_fit` handle arbitrary ordinary labels and both special labels, using the sum test and coordinatewise test respectively. `Label.checked` connects the flag to fallback. `Panel.necessary_fixed` handles a single ordinary label throughout the measurement experiment.

The [jittered challenge](../lean/DecisionCertificates/StrictCutoff/JitterChallenge.lean) keeps the special rows, layout and $z$ range as hypotheses. `Jitter.checked` covers fallback under that layout. For inputs outside this domain the Python selector bypasses the rule and requests a full score. [`Panel.necessary_near`](../lean/DecisionCertificates/StrictCutoff/JitterLinear.lean) still uses rational steps $3/s$, even for $u$ in the larger ordered field. The actual change scales by $u/s$ within $1/4096$ of 1, which is why the extra allowance above is useful. [`Pair.exact_two_near`](../lean/DecisionCertificates/StrictCutoff/JitterPair.lean) instantiates the two-coordinate example with $y=1$ fixed, independent feature variation in both windows and abstention allowed off the original path.

An [independent rational audit](../artifacts/tc-decision-sprint/template/review.txt) checked 151 small heads, 2,415 central examples, the same number of simultaneous flip perturbations and 78 transcript collisions. Its [separate exponential bounds](../artifacts/tc-decision-sprint/template/review.py) use rational powers and outward integer rounding. The [all-label check](../artifacts/tc-decision-sprint/template/all_labels.py) repeats the comparison at both jitter boundaries. These controls test implications of the inequalities. They do not establish generalization to checkpoints.
