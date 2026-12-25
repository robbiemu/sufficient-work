# What if the pooled reader knows the norm and logit bounds?

The [fixed-set result](tc-fixed-probes.md) allowed arbitrary finite real replacements for the unobserved head rows. A reader of the [guarded kernel](tc-strict-product.md) can also know the maximum row norm. On the two known panels, even granting the exact maximum row and restricting every logit to $[-128,128]$ **leaves all 8,384 disputed decisions ambiguous**. This is a finite construction for an enlarged class of heads allowing rational weights. It concerns the information before any further complete products.

Fix the pooled IDs and their complete weight rows, the additional maximum-norm row, all features and labels, the exact validation logits at the four selected features and the represented cutoffs. The same head supplies every logit in each completion. A different pair of heads can witness each disputed decision. The IDs and cutoffs are fixed advice. We do not ask a rounded selection or cutoff-generation algorithm to reproduce its choices on a replacement head. The measured head is BF16-exact. The alternative heads need not be representable in BF16 or pass the original input guards.

## A sufficient bounded completion at one candidate

Work over the reals, with rational features and original head. Grant the complete rows in an observed set, including one row of maximum norm, the validation features and exact logits, the candidate features, and the maximum norm $M$. Assume the original candidate logits have absolute value at most 128. Check the original logits separately. The [geometry code](../scripts/tc_t2_geometry.py) bounds all replacements, including their logits at every other candidate. It neither computes the original candidate logits nor tests any cutoff.

Write $V$ for the four-row validation matrix, $P=V^\top(VV^\top)^{-1}V$, $r_i=(I-P)x_i$, $C_{ij}=r_i^\top r_j$, and $\ell_i=\|Px_i\|$. Suppose $V$ has full row rank, $C_{ii}>0$, $\|Pw_k\|\le 1/10$ for every row, and $M>4/5$. For a fixed candidate $i$, seek $L_i\in\{0,\ldots,100\}$ such that, with $s_i=10L_i+\ell_i$,

$$
1+\frac{s_i^2}{C_{ii}}<64,\qquad
\ell_j+\frac{s_i|C_{ij}|}{C_{ii}}\le1280\quad\text{for every }j.
$$

For each unobserved row $k$ independently choose $|a_k|\le L_i$ and set

$$
w'_k=Pw_k+\frac{a_k-\langle Pw_k,x_i\rangle}{C_{ii}}r_i.
$$

Since $Vr_i=0$, $VP=V$ and $\langle r_i,x_i\rangle=C_{ii}$, this preserves every validation logit and realizes $a_k$ at $i$. Orthogonality, Cauchy–Schwarz and $|a_k-\langle Pw_k,x_i\rangle|\le s_i/10$ give
$100\|w'_k\|^2\le 1+s_i^2/C_{ii}<64$.
Likewise $10|\langle w'_k,x_j\rangle|\le\ell_j+s_i|C_{ij}|/C_{ii}\le1280$.
Every changed row has norm below $4/5$. The unchanged maximum row preserves $M$ exactly. The construction is rational for rational targets, including both endpoints. Arbitrary real targets require allowing real rows.

The choices are simultaneous across hidden rows at a **single** candidate. The assertion concerns a separate completion for each candidate. Additional observed full products, elementwise weight restrictions such as BF16, or other advice depending on the hidden weights may rule out these completions. In particular this construction alone gives no rank lower bound after adaptive queries. An equality at the exact logit cap can fail the outward sufficient test. The returned levels need not be optimal.

### Numerical check and charges

Assume the input validation and [strict FP64 dot contract](tc-strict-product.md). In the wide C++ dot both binary32 arguments widen exactly, so products are exact in binary64 and the same lane-depth, magnitude and lattice bounds apply when placing $X$ in the weight slot. This step uses no BF16 packing, masses or library products. Use the computed maximum row norm with the factor-two dot radii of the strict replay. As the norm relative error is below $2^{-42}$, multiplying by $1\pm 2^{-40}$ and widening outwards encloses each true norm. Discard a maximum candidate only when its upper endpoint falls strictly below some lower endpoint. Compare the remaining squared norms as exact fractions, breaking exact ties by smallest index, and require $M^2>16/25$.

Form $VV^\top$ exactly and invert by rational elimination with positive pivot checks. Check both floating neighbors of each converted inverse entry against the exact fraction. Enclose $WV^\top$, $XV^\top$, $XX^\top$ by the guarded dots. For rows $a,b$, enclose $(Va)^\top(VV^\top)^{-1}(Vb)$ with four-corner interval products, summing outwards. The diagonal bounds $\|Pa\|^2$ and subtracting the cross term from $x_i^\top x_j$ bounds $C_{ij}$. Require the upper bound on $100\max_k\|Pw_k\|^2$ to be at most 1 and positive lower bounds on $C_{ii}$. Use upper bounds for lengths and absolute cross terms and lower bounds for denominators. Widen each floating endpoint after every elementary operation, including square root, by one adjacent number in the safe direction. All scaled constants are exact integers. Seven bisection steps on the monotone tests and one final check return a certified level or fail, including when zero cannot be certified.

For $c$ classes and $n$ candidates, charge $c$ head norm rows plus the exact rechecks, $4c$ validation row dots, 16 exact validation Gram dots, $4n$ candidate–validation and $n^2$ candidate–candidate dots, $2n$ candidate norms and eight validation norms. Also charge the small inverse, five length-four interval dots per head or candidate row, one per ordered candidate pair and eight tests per pair. Inputs are already validated. These are diagnostic counts for this call. They do not include the surrounding validation, original logit checks, visible-row reads or score computations. The [small control](../scripts/test_tc_t2_geometry.py) uses independent exact Gram–Schmidt. For $x_1=100e_4$ and $x_2=250e_4$ orthogonal to validation, a target of 52 at the first candidate forces 130 at the second. The test certifies 51. With $x_2=200e_4$, 64 reaches 128 exactly and the guard returns 63.

## Turning levels into two finite scores

The [witness pass](../scripts/audit_tc_t2_bounded.py) checks the original logits by a separate dense pass. At each candidate the observed class logits come from the original weights. Both labels are in the observed bank. Sort the remaining IDs by approximate validation probability $q_k$ and split near $r_y+\tau/H$ where $r=q-e_t$ and $H=x^\top v$. Use 1 in place of $H$ for this choice if the computed magnitude is below $2^{-64}$. Set the first group to $-L_i$, the rest to $+L_i$, then exchange the assignments. This is an inexpensive way of choosing the two targets for each hidden class. The proof uses no assumption on rounding the split, optimality or even correctness of the ordering. The resulting finite scores themselves must have enclosures strictly on opposite sides of the cutoff.

For each target, the two common hidden masses can be evaluated using the same anchor and positive kernel as the observed logits. Multiply each by its group size for the candidate denominator and for the off-label numerator. For the alignment, multiply it by the sum of the group's corresponding off-target validation probabilities. A prefix sum in each order gives the two nonnegative sums without subtracting one cumulative total from another. Set the observed candidate-label mass to zero **after** accumulating the observed denominator. With $p^0,q^0$ the respective distributions zeroed at their labels, and $P_x,Q_v$ the two sums off those labels, compute the positive parts
$$
(p^0)^\top q^0+\mathbf{1}_{y=t}P_xQ_v,\qquad p^0_t Q_v+q^0_y P_x .
$$
Their difference, multiplied by $H$, is the score. In particular the validation distribution remains normalized over the **whole** head.

Under the [same arithmetic assumptions](tc-strict-product.md#positive-masses), each positive part has at most twice each of the two logit radii in log error. Four mass approximations, four long positive reductions and 40 further roundings contribute at most $4\cdot2^{-38}+4\cdot2^{-35}+80\cdot2^{-53}<1.4\cdot10^{-10}$ in addition. This counts the validation normalization, observed or prefix sums, candidate denominator and a spare reduction on any term path. Zero terms remain exact. The code uses $(F_x F_v)^2(1+2^{-32})$, including over $10^{-9}$ of log slack after rounding. Subtract the two intervals outwards and use four corners with the feature interval. The original and assigned levels meet the polynomial kernel's range check. This is a written argument conditional on arithmetic and code correspondence.

## Matched decisions, different information

The [plan](../artifacts/tc-decision-sprint/bounded-plan.md) followed exploratory norm estimates on known panels. Each has 1,152 candidate features, four validation features and two cutoffs. In each bank row 77,741 is newly visible, making 2,125 observed IDs for code and 2,105 for prose. The preserved $M^2$ is $2930062833594489/4503599627370496$. The projected weight norms are at most 0.097748. The original absolute logits are bounded by 31.458 and 28.809. Across **all** candidates the replacement absolute logits are at most 127.996 and 127.999 and changed row norms at most 0.794598 and 0.799705 respectively.

| Panel | Cutoff | Certified levels | Candidates with an ambiguous flag | Ambiguous flags out of 4,608 |
| --- | --- | ---: | ---: | ---: |
| Code | Zero | 77–100 | 1,117 | 4,016 |
| Code | Positive | 77–100 | 96 | 131 |
| Prose | Zero | 51–100 | 1,114 | 3,698 |
| Prose | Positive | 51–100 | 379 | 539 |

For example, candidate 32 and query 0 on code give scores in $[125.08802,125.08803]$ and $[0.0045534,0.0045535]$ against the represented cutoff $0.8438020944595337$ at level 97. These completions are also allowed by the earlier less restrictive pooled model. Thus the new ambiguous pairs form a subset of the old ones. The counts match in each cell and the old test classified every pair, so the sets agree. The [code](../artifacts/tc-decision-sprint/t-bounded-code.json) and [prose](../artifacts/tc-decision-sprint/t-bounded-prose.json) receipts save candidate mask hashes, pair counts, levels and one example per cutoff. Equality of pair sets uses the subset argument. There is no stored full pair mask.

Outside the geometry ledger charge another full norm scan, $(1152+4)c$ original logit products, $4c$ new validation products, $1152$ times the observed bank size for candidate products and $1152\cdot4$ feature products. Also include the radius norms, ID selection, sorting, gathering, positive reductions and scalar tests. The diagnostic is expensive and gives no speedup claim.

## A boundary of the test

Take $W_0=W_1=0$, $W_2=(7/8)e_{15}$, visible IDs 0 and 2, and validation features $e_0,\ldots,e_3$. For candidates $e_0+4e_4,e_0+Re_4$, use the first candidate and validation feature, equal labels 0 and cutoff $5/8$. With hidden logit $a$ the score is $(1+e^a)/(2+e^a)$, accepting just when $e^a>2/3$. The second logit must be $Ra/4$ by the exact validation observations. For $R=256$, $a=\pm1$ witnesses ambiguity. At $R=512$ the outward integer-level check stops at zero even though $\pm1$ still works on the boundary. At $R=2048$ one must have $|a|\le1/4$, hence $e^a\ge1+a\ge3/4$ and acceptance is forced. Failure of this sufficient construction alone cannot decide which case applies.

The [independent review and replay](../artifacts/tc-decision-sprint/t-bounded-review.md) includes 190 small replacement rows, 912 high-precision score checks and the offline ledger audit. The first open issue is whether the same exact observations admit BF16-only opposite decisions. A second is how much ambiguity survives **after** additional products under a norm budget. The unrestricted adaptive rank formula does not follow from this witness test.
