# Internal T cross-check, 23 Dec 2026

**Verdict.** Supports the conditional answer to T (b5b93d2d-6e5b-4679-92be-417d295592cf) for the stated score, cutoff, public template and information model. These four notes alone do not cover T2's reused-normalizer comparison or T2d's comparison across precisions. No editorial resolution follows from an internal second context.

I reviewed tc-template 353a0b0b, tc-repeated-features cb5b1caf, tc-mean-screen 86769adb and tc-fixed-probes 37adf10f. I then checked tc-template a77b015d. These prefixes identify the revisions reviewed. See the [handoff manifest](../SHA256SUMS) for the final files, including subsequent links.

## Small mathematical checks

* At most 1/4 per centered error gives the two geometric tails and the strict 1/96 gap for ordinary labels. The sum and max guards differ on heads with several 1/4 deviations. Fixed validation and the negative ordinary coefficients force N independent forms for one acceptance. Two independent accepted slopes span both free coordinates in every row. The maximal-coordinate collision on the remaining rejecting rows proves r and N+r in the other cases. Hence the written profile holds with one candidate per index. Charging a scan of 3(N+2) entries, the rational selector replaces M−F full scores and (M−F)(N+2) candidate products and still needs a validation pass in batches with fallback. The parity rule is public. No trained-head prevalence or time advantage follows.
* I flagged an ambiguous opening in 353a0b0b. Distinct examples can have the same slope at one index. With N=1 and row (−4,13,−8), both (u,z)=(1,0) and (4097/4096,−4097/16777216) accept, and b+c determines both. Revision a77b015d explicitly says distinct indices and includes this boundary. For an opposite example, rows (−4,16,−8) and (−4,136,−128) have identical b+c. Both reject at (1,0), but only the latter accepts at (1,1/40).
* Repeated slopes use the invertible second-coordinate block on R. Rank r would force the compensator F and make every requested slope a root of the monic det(F+wI), since invertibility permits lowering all requested rows by 3 together. In the smaller intervals the L ratios have the same sign, with nonzero denominator and p_i ≤ 8η/|i−s| for peers. The weighted logit lower bound is 4−73/160−80/4096 > 7/2. The r+1 upper bound counts forms and uses the narrower intervals.
* The finite-height recentering is valid. Pairwise grid differences annihilate the frozen prefix. Recenter after choosing each largest equal-response set so the next probe remains on the ideal path. Only rank-increasing probes shrink the set, with ≤1+MPN(N+2) responses on each translated grid for bounded normalized coefficients. This latter count need only hold there. An accepted nonzero integral change has size ≥1 before scaling and reaches logit ≥4 after orientation and scaling by 8N². Otherwise the surviving rejection columns share one multiplier at a maximal coordinate. The displayed numerator and denominator budgets cover both rescalings and the translated grids. This needs exact linear responses. Arbitrary precision packing or rounded responses require different assumptions.

## Formal scope

Label.of_mass and Label.Separated actually prove S_t > 7/8 and S_j ≤ 0. Label.of_fit and Jitter.of_fit allow the coordinate test. Jitter.solve uses the sum test and tolerates peer increases ≤3+3/4096 and selected shift error ≤3/4096. Jitter.checked assumes Layout even on fallback and imports the fallback answer's correctness. Malformed Python types and out-of-range labels raise, distinct from a valid rational miss. Panel.necessary_near allows a fixed ordinary label and field-valued u but counts rational scalar observations on rational second-coordinate perturbations only. Pair.exact_two_near uses fixed label 1, offsets −1/40 and +1/40 and independent u windows at budget equality, permitting abstention elsewhere. The three-probe result with both third entries free and both extension arguments remain written proofs. I inspected source statements and proof structure, without rebuilding Lean or auditing axioms.

## Measurement and fixed-probe checks

The timed driver charges max norm, four full FP64 validations, preparation and compaction, conditional probes, all shared rereads and repairs. The warm-up checks nonpending decisions and each timed run compares its final flags against the common reference and its ledger against the warm-up. No residual exact repairs on these positive panels. The full validation residual stays intact when restricting the candidate distribution in the extrema audit. The weighted geometric-mean lower bound and the cheaper timed omitted-denominator bound are different. The computed floored mean still needs the stated radius.

| Panel | FP32 rows dense / probes / pool / mean | FP64 repeats per method | Pooled products | Dense / pool with checks | Mean extra ms |
| --- | --- | ---: | ---: | ---: | ---: |
| Code | 1152 / 226 / 100 / 100 | 0 | 18,248,192 | 7.2864 | 52.8774 |
| Prose | 1152 / 462 / 385 / 384 | 6 | 62,438,528 | 2.6190 | 35.2701 |

For a proper fixed bank the nonconstant attainable range is open. Strict straddling is necessary and sufficient. Outside the observed span a single orthogonal perturbation direction per hidden row can realize any prescribed missing logits at one candidate. This proves the incremental dimension count with arbitrary real row completions and only further full products. The timed policy also has the head norm and a BF16 domain. The lower bound cannot be imposed on it. Positive pooled / enlarged counts are 96 / 92 and 379 / 350. At zero both banks require 892 additional directions on each panel. I checked mask, witness and cost consistency, including archived determinant reports. I did not replay the raw traces or recompute the large minors, rerun CPU timings, verify compiled code or test production hardware.

## Reproduction from repository root

All commands below passed. The first two outputs match the archived files byte for byte. The extra small.py controls use the repository's rational score_bounds for flags and separate Fraction calculations for the constructions. They cover 963 smaller-interval endpoint or midpoint cases and 6,600 nonzero grid differences for N=1..3, M=1 across all omitted/accepted/rejected index assignments. The existing supplement checks 740 repeated queries and 36 adaptive finite collisions. See [extra checks](small.txt) and [supplement](supplement.txt).

~~~sh
D=artifacts/tc-decision-sprint
R=$D/template
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
timeout 10 python3.11 -B scripts/exact_tc_t2_template.py
timeout 10 python3.11 -B "$D/template/supplement.py"
timeout 10 python3.11 -B "$R/small.py"
for item in mean floor extrema; do timeout 10 python3.11 -B "$D/t-$item-receipts.py"; done
for side in code prose; do timeout 10 python3.11 -B "$D/t-span-receipts.py" "$D/t-span-$side.json" "$D/t-extrema-$side.json"; done
timeout 10 python3.11 -B scripts/audit_tc_t2_span.py --self-test
~~~
