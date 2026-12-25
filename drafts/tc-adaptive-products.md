# How far can adaptive products go with bounded head rows?

On the positive-cutoff code and prose requests, respectively, **82 to 96** and **323 to 379** additional complete head products are necessary at the lower end and sufficient at the upper end in the information model below. This goes beyond [witnesses before additional reads](tc-bounded-head.md). It gives a lower bound even when each new direction can depend on all previous replies. On a small example the norm constraint cuts the exact optimum from two to one, so the [unrestricted rank formula](tc-fixed-probes.md) cannot simply be reused.

## Information and cost

Grant the selected pooled IDs, their full rows, the maximum-norm row and its index, all candidate and validation features, labels, represented cutoffs and four exact validation products. A deterministic procedure must return the strict flags on **every** compatible head with that maximum norm and all supplied feature logits of magnitude at most 128. It can buy exact full products $Wz$ and compute freely on the results. Count how many products it needs on the actual head. Allow real rows and directions, or rational rows and rational directions for these rational inputs. Mixing arbitrary real probes with rational-only rows can encode a whole vector in one scalar.

Treat the ID set and cutoffs as fixed advice. The alternative heads need not reproduce a rounded ID-selection protocol, empirical quantiles, hardware rounding, a minimum nonzero coordinate size or BF16 weights. The reader has no other weight-dependent advice. Thus these are bounds for a specific information model. They do not impose a runtime or a lower bound on the [measured FP32 implementation](tc-mean-screen.md).

## A necessary distance on the actual transcript

Let $U$ be the span of the four validation features and all further directions seen on a successful run. For each hidden class $k$, choose a signed integer $b_k$ with $|b_k|\le10$ and put $b_k=0$ on every revealed row. For each nonzero step require
$$
\|w_k\|+|b_k|/32\le4/5,\qquad
\max_j\|x_j\|\ |b_k|/32\le96.
$$
Require the original maximum norm to exceed $4/5$ and the absolute original candidate logits to be at most 32. These stronger conditions construct the examples. The alternatives have the original maximum norm and the looser cap of 128.

At one candidate $x_i$ suppose adding $b_kR/32$ to its class logits gives the opposite strict answer to subtracting those shifts for some $R>0$. Then
$$
\operatorname{dist}(x_i,U)<R.
$$
Otherwise $d=x_i-P_Ux_i$ has norm at least $R$. For each of the two signs set
$$
 w'_k=w_k\pm\frac{b_kR}{32\|d\|^2}d.
$$
The perturbation has norm at most $|b_k|/32$ and dot product $\pm b_kR/32$ at $x_i$. Every row stays within the norm budget, the maximum is preserved and every supplied candidate logit changes by at most 96. The perturbation vanishes on $U$, preserving validation and every observation. By induction each replacement leads to the same adaptive choices and the same output. This contradicts the opposite flags. Equality of the distance and $R$ also permits both replacements. Projection onto a rational span by an independent basis and its inverse Gram uses rational operations only.

Use one pair of completions per disputed flag. They need not coexist. Each candidate's smallest positive witnessed radius across the queries gives a necessary constraint. A zero entry in the receipt means no witness was found by that test.

### Why a norm bound can change the answer

Take $W_0=W_1=0$, $W_2=(7/8)e_{15}$, visible rows 0 and 2, validation features $e_0,\ldots,e_3$, labels 0 and cutoff $5/8$. At the first query and $x=e_0+2e_4$, acceptance means $e^a>2/3$ for hidden logit $a$. At $R=2$ the two shifts $\pm5/8$ give opposite answers. The distance from the validation span is exactly 2.

Now take $x_\pm=e_0+2e_4\pm e_5/8$. Both still have witnesses at radius 2. At least one product is necessary. Request $We_4$. The actual zero reply implies $|a|\le7/64$ at either candidate, so $e^a\ge1+a>2/3$. The other three queries have zero feature product. If the reply were nonzero the reader could request $We_5$ and score both. Therefore **one** product on this head suffices even though the incremental rank is **two**. This example and the equality boundary are independently [checked](../artifacts/tc-decision-sprint/t-adaptive-checks.py).

## Computing the constraints

The [plan](../artifacts/tc-decision-sprint/adaptive-plan.md) uses the known panels. The [witness pass](../scripts/audit_tc_t2_adaptive.py) chooses the largest admissible step magnitude per hidden row and signs by an approximate coefficient split. Its success depends on directly checking the shifted scores, regardless of the split accuracy. For each query and each represented cutoff it accumulates two nonnegative sums per signed step, off-label candidate mass and its product with the zeroed validation probability. At $R=1,\ldots,256$ multiply each group by its shifted exponential. The original masses and the shift table each use one common anchor per row. Reversing the table exchanges signs. Both label steps are zero. Restore the saved candidate-label term only to the denominator and use the [same two positive parts](tc-bounded-head.md#turning-levels-into-two-finite-scores).

Assume the [strict arithmetic contract](tc-strict-product.md) and ordinary positive binary64 accumulation for weighted `bincount`. Beyond twice each original logit radius the error in each positive part in log scale is at most $6\cdot2^{-38}+4\cdot2^{-35}+160\cdot2^{-53}<1.4\cdot10^{-10}$. This includes both mass kernels in the candidate numerator and denominator, validation normalization, long reductions and 80 further roundings. The five slack factors supply over $10^{-9}$. Require strict separation after outward subtraction and multiplication. The two earlier validation range checks remain in force. See the [independent review](../artifacts/tc-decision-sprint/t-adaptive-review.md) for arithmetic, 24,576 high-precision score checks, 312 rational replacements and the exact source links.

For one panel this diagnostic scans the norms, computes all $(1152+4)151936$ head dots plus 4,608 feature products, then classifies $9216\cdot151936$ terms. It uses two 21-bin sums per pair and 256 levels in two orientations. The expensive full pass is for a lower bound. No reader speedup follows from running it.

## Dimension certificate

For any subset of witnessed candidates with radii $r_i$, a successful transcript implies a rank-at-most-$\dim U$ approximation to their feature matrix with squared Frobenius error **strictly less** than $\sum r_i^2$. The rows of the approximation are the projections onto $U$. A rank that cannot achieve this aggregate error is impossible even if the observations were chosen adaptively.

The [integer checker](../scripts/tc_t2_rank_bound.py) rounds a scaled feature matrix and postmultiplies by an integer approximation to an eigenbasis on the narrower side. This basis can even be singular. Integer Gram matrices bound its operator norm, the rounding errors, diagonal energy and off-diagonal cost. For a rank-$k$ projector on $p$ coordinates, the off-diagonal squared norm is at most $k-k^2/p$. Hence Cauchy–Schwarz bounds the possible energy beyond the largest $k$ diagonal entries. The [complete derivation](../artifacts/tc-decision-sprint/rank-proof.md) gives the integer comparison and equality cases. The eigensolver only proposes a basis. [Tests](../scripts/test_tc_t2_rank_bound.py) include 168 exact controls repeated with a singular proposal. Fractional input radii are rejected before integer conversion. For $3I_5$ truncating $1.5$ to 1 could otherwise rule out a feasible four-dimensional subspace.

The [driver](../scripts/audit_tc_t2_distances.py) tests all witnessed candidates and eight prespecified radius caps. Each bound is a necessary condition, so take their maximum. Subtract four for the validation directions. The unrestricted upper strategy of requesting a basis of the disputed features modulo the validation span is still available. The caps below give the first maximum in each row. Counts of additional products are per complete request.

| Panel and cutoff | Disputed candidates | Best radius cap | Rows used | Dimension at least | Additional products | Unrestricted upper strategy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Code, zero | 1,117 | 24 | 817 | 486 | 482 | 892 |
| Prose, zero | 1,114 | 32 | 1,033 | 541 | 537 | 892 |
| Code, positive | 96 | 48 | 96 | 86 | 82 | 96 |
| Prose, positive | 379 | 32 | 377 | 327 | 323 | 379 |

All 8,384 previously ambiguous flags received a positive radius. Both panels used steps at most nine and kept another 12 hidden rows unchanged. On code, query 0 and candidate 32 at radius 32 give scores above 0.90450 and below 0.004554 at cutoff 0.8438020944595337. This forces distance below 32 on every successful transcript. A certificate may strengthen when **discarding** weak rows, since a large individual distance budget can subsidize other rows in the relaxed aggregate problem.

[Code radii](../artifacts/tc-decision-sprint/t-adaptive-code.json) · [Prose radii](../artifacts/tc-decision-sprint/t-adaptive-prose.json) · [Code integer bounds](../artifacts/tc-decision-sprint/t-distances-code.json) · [Prose integer bounds](../artifacts/tc-decision-sprint/t-distances-prose.json) · [Scalar replay](../artifacts/tc-decision-sprint/t-distance-receipts.txt)

The next question is whether the observation budget changes again with BF16-only hidden weights and a precisely specified finite-precision reader. The perturbation argument does not preserve that alphabet. The current result also leaves the gap between the bounded lower and upper counts open.
