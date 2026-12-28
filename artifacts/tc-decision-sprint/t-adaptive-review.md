# Independent review of the adaptive distance bound

A separate context in the same author group reviewed [the diagnostic](../../scripts/audit_tc_t2_adaptive.py) at SHA-256 prefix `ceb1eefa45c6`, the [plan](adaptive-plan.md), the [fixed-set model](../../drafts/tc-fixed-probes.md), the [bounded construction](../../drafts/tc-bounded-head.md) and the [arithmetic assumptions](../../drafts/tc-strict-product.md). I support the **necessary distance condition** for exact adaptive products on the original head under the assumptions below. I checked the code and receipts and ran local small cases. The raw wide traces were not independently replayed. This review does not certify the subsequent spectral calculation or establish a selection time advantage under [T2](../../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md).

## What a transcript rules out

Fix the candidate and validation features, labels, represented cutoffs, pooled IDs and their exact rows, the maximum row and norm, and the four exact validation products. The chargeable observations are whole exact head products at directions chosen deterministically from these inputs and earlier replies. The selector must return every requested strict flag correctly on **every admissible head**. Replacements may have arbitrary real rows with real probes, or rational rows with rational features, weights and probes. Require a logit cap of 128 in magnitude at the candidate and validation features. The tighter original logit check and movement budgets apply only to the witness construction. Pool selection, cutoff generation and kernel input validation are not rerun on replacements.

Require $M>4/5$ and every original candidate logit to have magnitude at most 32. For each signed step $b_k$ with $0<|b_k|\le10$, require $\|w_k\|+|b_k|/32\le4/5$ and $\max_j\|x_j\|\,|b_k|/32\le96$. The movement check uses the strict norm inflation and outward operations, including comparison with $4/5$ by multiplying by 5 and comparing with 4. The maximum check reuses the earlier exact norm comparison among all possible maximizing rows.

Freeze the successful transcript on the original head. Let $U$ span the validation features and all directions on that transcript. Set $d=x_i-P_Ux_i$. Suppose $\|d\|\ge R>0$ and let $b_k$ be the signed integer step in the first assignment, zero on every visible row. For $\epsilon\in\{-1,1\}$ take
$$
 w'_k=w_k+\epsilon\frac{b_k R}{32\|d\|^2}d.
$$
Since $d^\top x_i=\|d\|^2$, this realizes the desired shift $\epsilon b_kR/32$ simultaneously for all classes at candidate $i$. It preserves every product on $U$. Induction on the transcript preserves the next direction, reply and stopping decision. In the rational case, select a basis of the observed directions and invert its Gram matrix. The projector is rational even when the supplied list is dependent. No square root is needed to form a row.

The displacement norm is at most $|b_k|/32$, **including at equality**. Each moved row therefore has norm at most $4/5$, strictly below the preserved maximum. Its change at any other candidate is at most $\max_j\|x_j\|\,|b_k|/32\le96$. Together with 32 this suffices for the cap. Validation logits stay unchanged and were range-checked in the [earlier pass](../../scripts/audit_tc_t2_bounded.py) by `check_original` on the stacked candidate and validation features.

Strictly opposite answers now contradict identical transcripts, proving $\|d\|<R$. Take the smallest positive radius across the requested flags for each candidate. Different flags can use different pairs of heads. A zero in the stored array means the search found no witness. A positive radius alone does not assert feasibility on an arbitrary transcript with a smaller residual. Extra advice depending on hidden weights, BF16-only replacements, or unrestricted real probes on a rational-only domain would need new arguments.

## Grouping and arithmetic

The approximate split chooses signs. Its accuracy is irrelevant after checking the resulting two scores. The shift table uses the same anchor $10R/32$ in both orientations, including for zero steps. Its reversal exchanges the two assignments. The original candidate masses have a second common anchor. In exact arithmetic, their product is proportional to the desired shifted mass with one common factor. The candidate label's mass is set aside before both grouped sums and restored only in the denominator. Both labels have step zero. The group sums weighted by the zeroed validation probabilities give the off-label dot product. The equal-label correction uses the product of the two off-label masses. The two terms to subtract use the off-label candidate mass at the target and the off-target validation probability at the candidate label. This agrees with direct expansion of the signed alignment for either sign of the feature product.

Under the strict arithmetic contract, assume also that the weighted `bincount` accumulations are ordinary binary64 positive sums. A positive component after division costs at most $2r_x+2r_v$ in log uncertainty from the original logits. Count **six** polynomial errors, two for each of the candidate numerator and denominator and two for the validation ratio. Four long reductions cover the two candidate grouped accumulations and both validation sums. Even allowing 80 more roundings for the two length-21 sums and scalar operations, the extra log error is at most
$$
6\cdot2^{-38}+4\cdot2^{-35}+160\cdot2^{-53}<1.4\cdot10^{-10}.
$$
The five slack factors in $(F_xF_v)^2(1+2^{-32})$ give more than $10^{-9}$ after rounding. Both mass kernels stay inside their domains. The candidate logit span is at most 64, the shift span at most 160 and the validation kernel checks 256. Even allowing two factors of the class count in denominators, the smallest positive terms remain normal. Zero factors are exact. Outward subtraction and all four endpoint products handle cancellation and either sign. The test demands a strict gap on both sides. It can miss a witness with equality on the rejecting side.

## A strict boundary and a drop from two products to one

Use three rows $W_0=W_1=0$, $W_2=(7/8)e_{15}$. Reveal rows 0 and 2. Take validation features $e_0,\ldots,e_3$, labels 0, and cutoff $5/8$. At the first query and a candidate with feature product 1, the score with hidden logit $a$ is $(1+e^a)/(2+e^a)$, so acceptance requires $e^a>2/3$. The other three feature products below are zero.

For $x=e_0+2e_4$ the first witnessed radius is 2, exactly the distance from the validation span. Step 10 with opposite signs gives $a=\pm5/8$ and opposite decisions. At radius 1 the negative shift gives $e^{-5/16}\ge1-5/16>2/3$. This checks the strict distance inequality at its boundary.

Instead request just the pair $x_{\pm}=e_0+2e_4\pm e_5/8$. Both have first witnessed radius 2. Each has squared distance $4+1/64$ from the validation span, so a zero-product transcript fails. Probe $e_4$. The actual zero reply leaves $|a|\le(7/8)/8=7/64$ on both candidates, giving $e^a\ge1-7/64>2/3$. If the reply is nonzero, a second probe at $e_5$ suffices to score both. Thus one additional product on this head is optimal, although the unrestricted incremental rank is two. The example distinguishes the bounded problem from its unrestricted counterpart.

## Saved checks

The [small checks](t-adaptive-checks.py) and [output](t-adaptive-checks.txt) cover the examples, all 5,376 table entries and 24,576 score intervals against a direct signed calculation with 130-digit decimal arithmetic. There are 312 rational replacement checks with a later probe depending on an earlier reply and a redundant final probe. Decimal comparisons are numerical controls. The enclosure argument above depends on the arithmetic assumptions. The local self-test agrees with the [saved self-test](t-adaptive-test.json) on 826 boxes, 25 random hits and the single-row radius 2.

The [receipt checker](t-adaptive-receipts.py) and [output](t-adaptive-receipts.txt) link the [code](t-adaptive-code.json) and [prose](t-adaptive-prose.json) receipts at prefixes `60e16bce584d` and `b3e7c90c739f` to their earlier checks, source digests, input pins, cutoff words and ledgers. The largest assigned step on either panel is 9. Both panels leave 12 hidden rows fixed in addition to the observed rows. All 18,432 pair-cut slots have valid integer radii, 8,384 positive. The candidate masks match the prior sharp masks. The earlier receipts did not save full pair masks. Pair-set equality follows by inclusion and equal counts because every new strict witness is an admissible unrestricted completion.

| Panel and cutoff | Positive pair radii | Candidates | Range of candidate minima | Sum of squared minima |
| --- | ---: | ---: | ---: | ---: |
| Code, zero | 4,016 | 1,117 | 1–91 | 508,573 |
| Code, positive | 131 | 96 | 1–33 | 16,586 |
| Prose, zero | 3,698 | 1,114 | 1–55 | 439,335 |
| Prose, positive | 539 | 379 | 1–35 | 44,016 |

Run from the repository root with a locally built strict library in `LIB`.

```sh
D=artifacts/tc-decision-sprint
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/audit_tc_t2_adaptive.py --lib "$LIB" --self-test
python3 -B "$D/t-adaptive-checks.py" "$LIB"
python3 -B "$D/t-adaptive-receipts.py"
```
