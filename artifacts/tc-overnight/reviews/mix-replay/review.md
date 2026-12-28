# Independent replay of the length-mixture diagnostic

**Reproduced on 24 December 2026 UTC.** The [report](../../reports/mixture.json) matches all 57 [receipts](../../t/mixtures/). Its headline counts hold for the logged, rounded Gram matrices. An independent Codex agent ran this review against base `40977a9` plus the [pinned inputs](inputs.sha256). The report digest begins `2b8502c5` and the [driver](../../t/night_mixture.py) digest begins `18e83a37`.

| Stage | Tasks | Same continuous weak order | Same grid order | Recall ≥ 12/16 | Kendall ≥ 0.5 | Same direction | Opposite | Undefined |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 5 | 2 | 2 | 3 | 3 | 4 | 1 | 0 |
| Audit | 26 | 11 | 11 | 17 | 20 | 22 | 3 | 1 |
| Final | 26 | 12 | 12 | 20 | 22 | 22 | 4 | 0 |
| All | 57 | 25 | 25 | 40 | 45 | 48 | 8 | 1 |

The four final direction reversals were [US foreign policy](../../t/mixtures/mixture-37.json), [moral scenarios](../../t/mixtures/mixture-45.json), [high school macroeconomics](../../t/mixtures/mixture-46.json) and [international law](../../t/mixtures/mixture-53.json). Every order acceptance and every direction acceptance agreed with the corresponding explicit selection check.

## Checks on the decisions

* The [plan](../../plans/selection-supplement.md) defines 65 weights on two fixed four-example batches. The [independent replay](check.py) imports only the Python standard library. It verifies draw order, receipt and [primary panel](../../t/panels/) hashes, driver and helper digests, model metadata, input fingerprints and endpoint IDs sorted by original length then position. All 114 query norms agree exactly with the primary panels. For 228 query–batch inner products the largest absolute difference from the exact average of the four primary dots is below $4.55 \times 10^{-12}$. Each difference is at most $2^{-52}$ times the corresponding mean absolute dot.
* The driver computes both Gram matrices, records the precheck before ranking, times both complete orders and asserts that the orders match the evaluation. Treating the logged binary64 entries as exact rationals, I checked symmetry and strict positive definiteness of every Gram. For each map I compared all 2,080 grid pairs by signed squared cosine. Counting how many candidates outrank each index gives all 65 ranks. There were no grid ties. Each recorded gate, order, selected set, overlap, inversion count, centered offset and direction agrees with this reconstruction.
* Project the query onto the two endpoint gradients. Write the projection coefficients as $u,v$ in that basis, up to a common positive factor. The derivative sign is the sign of $(1-t)v-tu$. On 14 tasks both scores increase strictly and on 11 both decrease strictly. This proves agreement for every weight including all ties on these 25 tasks. Each remaining task has a strict reversal already on the grid. For example, in [abstract algebra](../../t/mixtures/mixture-00.json) the head prefers index 2 over 0 and the full score prefers 0 over 2. Equality of the two counts here requires no inference from finite agreement to continuous agreement. See the [prior theory review](../mixture/review.md) for that distinction and the general proof.

## What direction measures

For full endpoint gradients $A,B$, subtracting the population mean from either selected mean gives $(\bar t-1/2)(B-A)$. Only the sign of this scalar matters for a defined cosine. The full update uses full gradients even for a selection made by the head.

* In [professional medicine](../../t/mixtures/mixture-28.json) the head selects indices 0–15 and the full score selects 19–34. Their offsets are $-49/128$ and $-11/128$. The two sets are disjoint and the centered cosine is $+1$. Eight positive directions miss the recall target, including two disjoint selections. Only 34 of the 57 sets coincide exactly.
* In moral scenarios the head selects 49–64 and the full score selects 0–15. The offsets $+49/128$ and $-49/128$ give cosine $-1$.
* In [high school biology](../../t/mixtures/mixture-06.json) the full selection consists of 0–7 and 57–64. Its mean index is exactly 32. This zero centered update explains the undefined result. A fallback to full scoring still leaves that direction undefined.

## Matched costs and possible bias

All schedules pay for the same query and both batches in full, including the full Gram reduction. The completed receipts contain 513 full examples. Their task times sum to 673.061562 s with another 23.632941 s across six setups. The requested range starting at position 44 ended after 45 and the next group resumed at 46. Each completed task occurs once. The [running ledger](../../plans/ledger.md) at 05:33–05:43 separately reserves nine examples for possible interrupted work, giving a conservative charge of 522. The receipt sum excludes unfinished work.

| Schedule reconstructed from recorded stages | Seconds excluding setup |
| --- | ---: |
| Common encoding, probes, full Gram and full checks | 671.923632 |
| Direct full order | 671.993290 |
| Direct full order plus the entire head Gram and release interval | 672.811421 |
| Order precheck and selected order, including 32 full fallbacks | 672.816393 |
| Direction precheck and selected order, including 9 full fallbacks | 672.817116 |

The [reporting code](../../t/mix_report.py) charges both prechecks together and one order per conditional schedule. The live driver always computed the full order first, then the head order, then evaluation. Memory release was timed together with the head Gram. Assigning the entire interval to direct scoring is a sensitivity check. These logs cannot isolate release cost or establish a timing difference between standalone policies. Both policies can exploit the same two-endpoint reuse. The full policy could also use the direct sign test for a direction-only request.

## Scope

This supplies a preselection diagnostic in the narrow setting of the [LESSER question described in the training plan](../../plans/training.md). It requires full endpoint probes. Length refers to original prompts. The 64-token cap truncated 226 of 228 long and 26 of 228 short examples, including all eight examples on six tasks. The supplement followed two development panels. The pooled figures describe this fixed bank with one query per subject. No generalization bound, effect of length alone, optimizer trajectory or savings for independent examples follows. The [project T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) on individual cutoff decisions and saved exact evaluations remains outside this result.

I checked the numerical decisions from receipts and read the acquisition code. I did not run a model, regenerate tokens or gradients, independently reconstruct endpoint–endpoint dots from raw factors, verify timing externally or review the external literature. The evidence cannot certify orders for derivatives before rounding.

## Replay

I used CPython 3.11.15. Both byte comparisons passed. Run from the project root with assertions enabled.

```sh
set -e
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/mix-replay
(cd "$review" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$review/inputs.sha256"
(cd artifacts/tc-overnight && python3.11 -B t/mix_report.py | cmp - reports/mixture.json)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```

The [transcript](check.txt) lists individual failures, boundary examples and accounting totals.
