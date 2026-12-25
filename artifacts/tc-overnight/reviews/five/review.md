# Independent review of the five-bit boundary

**Verdict.** I support the prescribed-field theorem and the eleven-draw loss law, including (3) and (4), in [the five-bit section](../../shared/theory/vector-closure.md#a-sharp-five-bit-boundary-for-joint-encoding). The [input manifest](inputs.sha256) identifies the exact revision on base `40977a9`. I found no counterexample or replay failure. This is a Codex proof review with an independent Python check.

The [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) is broader. This result addresses attainment for a finite source, two vector tasks, a shared square width-two matrix and [free public real books](../../shared/theory/source-rank.md). It gives a sharp cap law for one distribution. General positive distortion and other quantization models remain open.

## What the rate boundary measures

Along a subsequence, each positive-probability draw admits a fixed index triple whose two predictions converge to the targets. Choose a used triple minimizing the sum of errors, then use finiteness. Within a row, joint encoding allows repeated occurrences of one label to share a slot. The distinct, nonzero, pairwise independent labels and the two disjoint tasks then give a basis in every occupied row. On each edge with two common slots the ratio of prediction matrices converges to an invertible map. Products along a spanning tree agree with the actual relative maps at every sufficiently late step. Thus all repeated slots within a component agree in root coordinates in the limit, including those outside the tree edges.

With at most two occupied rows, or one private field of size one, at most one common slot needs alignment across components. The only other field sizes costing at most four bits are $(3,2,2)$ and $(4,2,2)$. Rows using at least three of the four private slots form one component. Every smaller occupied row needs just one pair of labels and can reuse any fitted independent cross-task pair. This last reassignment uses joint access. Separate four-bit encoders are outside this implication. The [three-bit example](../../shared/theory/positive-vectors.md) has parallel first labels $(1,1)$ and $(2,2)$, so independence only within each draw would be too weak.

For $(4,2,4)$ the source transform gives positive entries, the four matrices are invertible, and each index is a function of its own input in the two approaching constructions. The first construction has losses $(791220\,\epsilon^2/11,0)$. In the adjusted construction the first error vanishes and every main second residual is proportional to $\epsilon$. The adjustment retains positivity for sufficiently small $\epsilon$ by continuity. Reallocation to $(8,1,4)$ is a genuine boundary case. Two rows cover six draws with first word $17e_1$, and five additional joint rows suffice for the rest. This proves sharpness over prescribed splits. The example allows perfect joint reconstruction when the split is free.

## Why the assignment is forced

The [independent probe](check.py) enumerates images of a basis and tests the resulting linear map against all 15 labels. Exactly six nonidentity maps match three or more labels. Four match three, and the two between groups 1 and 3 match four. This recovers the stated 450 triple classes and excludes any nontrivial symmetry of a triple.

I enumerated exact covers of the eleven draws by at most four admissible row subsets. Each pair of rows must admit a single map matching at least the unavoidable overlaps in both tasks whenever their sum is at least three. Of 4,567 covers, only the four original groups pass. Pairwise consistency is only a necessary test here, which suffices to exclude the other covers. This also checks the counting proof independently of its mixed-row case split.

Groups 1 and 2 must use different first slots. If they share just two second slots their union includes the exceptional second slot. Across both exceptional first orders and all 36 ordered pair choices, the absolute limiting second coordinate of each candidate for that slot is at most $1419/790<7$. The same exclusion applies to groups 3 and 2. Hence the three main rows use the same three second words in forced order. If errors were $o(A^{-2})$ in norm, row 1 would send $v_2-rv_1$ to $o(A^{-2})$. Inverting a predicted basis costs $O(A)$ and applying row 4 costs another $O(A)$. The result would vanish, contradicting the independent exceptional first targets.

## Independent derivation of the lower bound

For bounded scaled losses the two anchors defining $D$ make $U_iD=M_i+O(A^{-2})$ in the main rows. Their inverses are uniformly bounded, which justifies all three expansions. For $H=U_4D$ the entry cap gives $H=O(A^2)$. Bounded $U_4v_1$ then forces $He_1=O(1)$. Since $Hc_1=U_4w_1$ and $(c_1)_2=37$, the leading coefficient of $\|He_2\|_\infty$ is at most $2/37$ on the $A^2$ scale. The two exceptional orders require $|e_2^\top(z_2-rz_1)|$ to be at least $162393/17$ or $821733/17$, respectively.

There is a direct check of the two Cauchy–Schwarz constants. For $l=a_i$, let $\lambda=(-r,1)$ and $g_i=M_i S_l^{-1}e_2$. Pair the first and second main residuals
$$
 P_{ij}=M_i(z_l+\gamma_l K_i e),\qquad Q_{ij}=M_i(K_i c_j+y_j)
$$
with
$$
 \alpha_{ij}=\lambda_l g_i/3,\qquad
 \beta_{ij}=-\gamma_l\lambda_l(q_0^\top c_j)g_i/\kappa.
$$
Then
$$
 \sum_{ij}\big(\alpha_{ij}^\top P_{ij}+\beta_{ij}^\top Q_{ij}\big)
 =e_2^\top(z_2-rz_1).
$$
Indeed $\sum_j c_j(q_0^\top c_j)=\kappa e$ cancels the $K_i$ terms, and $\sum_l\gamma_l\lambda_l=0$ cancels every $y_j$. The probe checks all 22 coordinate directions, even allowing the two anchor shifts to vary. Eleven times the sums of squared coefficient norms are $10433797/971040=a_*^2$ and $2440803453/104195840=b_*^2$. The main residual sums of squares are bounded by $11d_t$, giving (4).

For stochastic encoders, take a convergent subsequence of the finite assignment weights. Every positive limiting weight bounds its assignment's scaled losses, so all such pairs can converge on a common subsequence. Those limiting weights sum to one. Concavity of each square root preserves (4) on their average. The full limiting pair dominates that average coordinatewise even if a vanishing weight multiplies an unbounded cost. Coalescing repeated labels also only lowers deterministic costs. This joint converse therefore includes separate encoders.

## Matching the bound

The construction has $\det[x_1\ x_2]=17R/L^2+O(L^{-4})$ uniformly on the compact split interval. This controls inversion at both endpoints. The leading exceptional entry bound is $L$, and the $O(1)$ remainder fits in the $\sqrt A$ slack. The dual directions above reproduce the stated $p_l,u_l$. I checked the actual predictions and entry caps for three caps and five budgets per cap, plus the sum minimizer at each cap. The factor $(L/A)^2$ in the choice of $t$ is needed for the finite budget. At $\tau=R^2/b_*^2$ the scaled first loss tends to zero. That limit alone gives no finite-cap equality at the cutoff. The sharp constants allow signed entries, while the positive construction establishes the exponent.

## Reproduction

Both replays matched the saved stdout with Python 3.11.15 and its standard library. Run from the project root after placing this bundle at `artifacts/tc-overnight/reviews/five`. The [probe transcript](check.txt) records the finite checks. The asymptotic and mixture arguments above are mathematical.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/five
theory=artifacts/tc-overnight/shared/theory
(cd "$review" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$theory/check_vector_closure.py" | diff -u "$theory/check_vector_closure.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```
