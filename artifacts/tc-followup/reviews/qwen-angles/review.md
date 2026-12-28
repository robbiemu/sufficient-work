# Qwen update angles on the archived selections

**Reproduced on the [numerical receipts](../../span/qwen-rays.json.gz).** All 2,040 centered cosines are defined. Of these, 310 fall below 0.8, compared with 258 without centering. The [span and residual test](../../span/README.md) approves 789 with zero misses and minimum cosine 0.9172894183. Another 941 meet the target among 1,251 abstentions. Each subject contributes its distinct top-16 set pairs once, irrespective of ray length. These observations share data.

## Which lists were evaluated

The [selection replay](archive.py) verifies 2,183 membership runs on 104 rays using the archived binary64 keys. It checks lower-ID priority at each knot and both adjacent limits. Affine score differences then cover the open intervals. Fresh keys with identical normalization change a set at **1,058 of 2,075** distinct interior membership knots indexed by subject, ray and coordinate. All 208 endpoint occurrences agree, counting each center four times. The [angle replay](check.py) keeps the archived lists throughout.

Integer elimination on the eight archived membership indicators recovers both means for 66 pairs. Their threshold decisions agree with the fresh measurements. They include 54 span approvals, leaving **735 approvals beyond those mean comparisons**. Independently rounded 72-bit fits and outward root bounds reproduce all three span-screen decisions. The five-flag digest agrees with the [earlier replay](../../span/replay.json).

The full reference sums 52 groups in sequence, including both tied-embedding cross terms. The readout proxy need not be an orthogonal projection. All [312 controls](../../selection/results/qwen-checked.json) agree within the acquisition cutoff. All 26 panels satisfy the [planned](../../plans/coverage.md) comparisons at 1/1024. Normalized discrepancies stay below 2.45e-15 for squared norms, dots and query Grams across both metrics, 6.53e-14 for mean Grams and 2.38e-15 for centered anchors. Both numerical paths can share errors relative to ideal gradients.

## Repetitions and the conditional prediction

The [integer check](moments.py) proves positive definiteness on distinct rows of both metrics. At each positive pivot it floors the Schur complement and subtracts its dimension times the identity. This lower matrix suffices because the symmetric rounding error has absolute row sums below that dimension. Expanding equal rows recovers the original table. The exact partitions agree with the [crop and label receipt](../../span/qwen-classes.json).

Each update retains all 64 coefficients. The depth check counts repeated queries and omits the tied cross term. Projection uses each distinct full query once. On subject 11, candidate 8 equals query row 67, leaving 63 active rows and 62 residual classes since 2 and 18 coincide. On subject 14, query rows 64 and 65 coincide. Three query classes leave 14 active rows in one residual class. Summing their coefficients recovers all 11 actual angles with zero modeled variance. Zero tolerance on the old observations is inconsistent here. They force candidate 2 to equal query row 66, yet their dots with row 64 differ by 2⁻⁴⁰.

| Rows modeled | Pairs | Releases at 64 | Misses | Releases at 1,024 | Misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 regular panels | 1,958 | 1,304 | 0 | 1,436 | 1 |
| Two repeated panels, per row | 82 | 76 | 0 | 77 | 0 |
| Same two, by class | 82 | 76 | 0 | 77 | 0 |
| All, either convention | 2,040 | 1,380 | 0 | 1,513 | 1 |

The [prediction](../../selection/results/orientation-qwen.json) replay uses exact cofactors for projection, expanding the squared Frobenius norm without self-pairs for variance [(13)](../../probes/orientation.md). The 5% comparison reduces to the sign of an integer plus an integer times a square root.

On subject 23, high school psychology, query weights (83, 36, 36, 36)/191 give the same strict lists under both sets of keys. The overlap is 11. The modeled cosine is 0.821940, raw cosine 0.819745 and centered cosine **0.789666**. The modeled failure bound drops from 0.431458 at dimension 64 to 0.045283 at 1,024. The span test abstains.

One miss is compatible with a summed bound of 2.353. The model requires independent centered residual directions with limited second-moment overlap **conditional on all selection information**. Identical active inputs force inner product one where the per-row model predicts mean zero. Grouping removes that contradiction. The assumptions remain unverified on the 24 regular panels, including subject 23. Their mean squared and signed residual alignments are 0.048411 and 0.008715. The [exploratory model checks](../../probes/orientation-test.md) give respective tail bounds 0.010402 and 0.006378 at 1,024.

For LESSER this tests centered update alignment given both lists and full candidate-query observations. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) also asks for certified cutoff decisions and saved exact evaluations. Neither follows from these angles. A follow-up could test a predeclared conditional model on fresh panels with selection information and acquisition costs fixed in advance.

## Replay

Internal Codex review using Python 3.11.15 and its standard library. The [inputs](inputs.sha256) pin the numerical receipts, acquisition code, plans and four result files. This checks the saved arrays, fingerprints, controls and both query-depth choices. It does not rerun tokenization, model acquisition, timers or the pilot experiment. No external review is implied. [Transcript](check.txt)

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/qwen-angles
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
~~~
