# Independent review of bounded witness pairs

A separate context in the same author group checked [the witness code](../../scripts/audit_tc_t2_bounded.py) at SHA-256 prefix `2666517da1a6` and [the geometry code](../../scripts/tc_t2_geometry.py) at `b10d5e300c32` against the [plan](bounded-plan.md). The [code](t-bounded-code.json) and [prose](t-bounded-prose.json) receipts have prefixes `349d1b1a7319` and `80bc3ba8c598`. The conclusion applies to exact observations before additional queries. I checked both implementations, small constructions and the saved numerical receipts. I did not independently replay the raw wide traces.

## Observations and coverage

Fix the earlier pooled IDs, the exact rows at those IDs and at the maximum-norm row, the maximum norm, all 1,152 candidate features, the four selected validation features and their exact logits, labels and represented cutoffs. Treat the pool and cutoff words as given. There is no requirement that a rounded selection procedure or an empirical threshold-generation procedure run on a replacement head give the same results. The original head passes the input restrictions of the guarded calculation. Replacement heads can be rational and need not satisfy the BF16 alphabet or the kernel's minimum nonzero coordinate size. The bound of 128 is on logits at the supplied features.

Every bounded witness is also a completion for the earlier [unrestricted fixed-set test](../../drafts/tc-fixed-probes.md), even though one more row is visible here. The earlier calculation classified all pairs. Thus agreement of the pair counts implies equality of the pair sets by inclusion. The [receipt check](t-bounded-receipts.txt) confirms the earlier counts and candidate masks. The receipts contain one example per panel and cutoff, with no full pair mask.

| Panel and cutoff | Ambiguous candidate rows | Ambiguous flags | Level range |
| --- | ---: | ---: | ---: |
| Code, zero | 1,117 | 4,016 | 77–100 |
| Code, positive | 96 | 131 | 77–100 |
| Prose, zero | 1,114 | 3,698 | 51–100 |
| Prose, positive | 379 | 539 | 51–100 |

The heads witnessing two disputed flags may be different. There is no adaptive rank lower bound here. Additional observations can constrain the replacements. No timings or matched-cost advantage follow for [T2](../../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md).

## Geometry and arithmetic

Let $P$ project onto the span of the four validation features. Write $d_i=(I-P)x_i$ and $D_i=\|d_i\|^2$. The exact inverse of the validation Gram matrix defines a rational projection. For one candidate and each hidden row $w$ use
$$
w'=Pw+\frac{s-\langle Pw,x_i\rangle}{D_i}d_i,\qquad s\in\{-L_i,L_i\}.
$$
This leaves validation logits unchanged and gives exactly $s$ at $x_i$. For $B_k\ge\|Px_k\|$ and $\|Pw\|\le1/10$, write $A_i=10L_i+B_i$. Orthogonality and Cauchy–Schwarz give
$$
100\|w'\|^2\le 1+A_i^2/D_i,\qquad
10|\langle w',x_k\rangle|\le B_k+A_i|\langle d_i,x_k\rangle|/D_i.
$$
The code uses lower bounds for $D_i$, upper bounds for the numerators and all candidate pairs, and checks the returned levels again. Its tests below 64 and at most 1,280 respectively suffice. The preserved maximum exceeds $4/5$. The original-logit test covers the unchanged rows and validation features. In the wide kernel the two binary32 operands of the feature products widen exactly. This argument for putting features in the weight slot needs no BF16 rounding.

For each assignment, the computation groups the candidate masses with the same hidden logit. A stable sort and approximate split select the assignment. Its soundness is independent of exact sorting or exact coefficient signs. Both labels are visible. The two positive components of the alignment use the complete validation distribution with the target entry zeroed, its separate off-target mass and the correct candidate normalizer. Prefix and reversed-prefix sums add positive terms directly. No small tail is obtained by subtracting two large cumulative sums.

Under the [strict arithmetic assumptions](../../drafts/tc-strict-product.md), each positive component after division costs at most two candidate and two validation logit-radius errors in log scale, plus four polynomial errors and at most four long reductions on a term's path. These are the validation normalization, one prefix or seen sum, the candidate denominator and allowance for another positive reduction. Even allowing 40 additional binary64 roundings, $4\cdot2^{-38}+4\cdot2^{-35}+80\cdot2^{-53}<1.4\cdot10^{-10}$ beyond the radii. The five slack factors supply over $10^{-9}$ after factor rounding. Zeros are exact. Outward subtraction and four-corner multiplication cover cancellation and either sign of the feature product. A crossing must be strict in both directions.

The ledgers count head-row products and geometry work. Outside geometry there is also one feature product per candidate and query, the radius norm evaluations, gathering, sorting, the cumulative sums and score calculations. This offline diagnostic checks the original logits with a full pass.

## Small boundary and replay

Take $W_0=W_1=0$, $W_2=(7/8)e_{15}$, observed rows 0 and 2, validation features $e_0,\ldots,e_3$, equal labels 0 and candidates $e_0+4e_4$ and $e_0+Re_4$. At the first candidate and first validation feature the score is $(1+e^a)/(2+e^a)$ for hidden logit $a$. At cutoff $5/8$ acceptance requires $e^a>2/3$. The second candidate has hidden logit $Ra/4$ because the exact validation constraints force the first four hidden weights to be zero.

For $R=256$ the audit certifies $a=\pm1$, giving scores about 0.578 and 0.788. At $R=512$ the certified level is zero, yet $a=\pm1$ remains feasible at the range boundary by taking $W_1=(a/4)e_4$. At $R=2048$ every admissible head has $|a|\le1/4$, so $e^a\ge1+a\ge3/4$ forces acceptance. Failure to exhibit two heads alone proves neither possibility.

The [small replay](t-bounded-checks.txt) uses independent rational Gram–Schmidt and tests 190 replacement rows at all candidate and validation features. It covers exact and rounded ties for the maximum norm, a limit across the 128-row tile boundary, eight rejected inputs and 912 direct 130-digit decimal score comparisons, including zero, negative and positive feature products. Decimal comparisons are cross-checks. The interval argument supplies the enclosures.

Run from the repository root with a locally built strict library in `LIB`.

```sh
D=artifacts/tc-decision-sprint
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/audit_tc_t2_bounded.py --lib "$LIB" --self-test
python3 -B "$D/t-bounded-checks.py" "$LIB"
python3 -B "$D/t-bounded-receipts.py"
```
