# Independent review of the T label and tie analysis

**Reproduced on the saved evidence.** The [report](../../reports/explanation.json) agrees with a separate computation from the [57 panel results](../../t/panels/) and [token classes](../../t/token-classes.json). The explanation is retrospective. It supplies no pre-scoring guarantee of the full top set or savings in exact evaluations. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) and [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) remain open on this evidence.

## Quotas and overlap

The [plan](../../plans/training.md) requires at least 12 common candidates in two sets of 16. For a class of size `n` supplying `h` head and `f` full winners, at most `n - h` full winners can avoid the head set. The class contributes at least `max(0, h + f - n)` common rows. Fill the full slots with head losers first to attain that minimum, or winners first to attain the maximum. This argument permits arbitrary permutations within each class. The shuffle averages have that same scope. Such permutations may violate model constraints, including shared score ties.

Both orders took as many query-label matches as possible on every final panel. In [college_computer_science](../../t/panels/final-13.json), both select 16 of 20 matches, forcing 12 common rows. The observed overlap is 15. The label-only order takes matching labels first, with row index breaking ties. All comparisons use the same full order.

| Final panels | Count | Head passes | Label-only passes |
| --- | ---: | ---: | ---: |
| Observed match quotas force at least 12 | 18 | 18 | 18 |
| Remaining panels | 8 | 7 | 1 |
| All 65 capped prompts distinct | 23 | 23 | 18 |
| Distinct and outside the forced group | 6 | 6 | 1 |

The last two rows are overlapping retrospective subsets. Only three panels have exact set equality forced by the match quotas. Before seeing the full quota, the same 20 matches and head set also allow a full order choosing 16 of the 44 nonmatches in this combinatorial model. [College chemistry](../../t/panels/final-08.json) illustrates a second limit. Both rankings place all 26 matches first. Overall Kendall τ is 0.869048 and top-16 overlap is only 11. Its sole duplicate prompt pair has different labels and no score tie. Their head and full ranks are (53, 53) and (12, 9).

## Truncation and ties

In each final panel the receipt distinguishes 65 stripped question-and-choice tuples and 65 corresponding tuples of uncapped token sequences. The 64-token limit shortened 1,026 of 1,690 inputs. Only college chemistry, formal logic and moral scenarios have repeated capped prompts. In [moral scenarios](../../t/panels/final-14.json) all 65 map to one capped sequence. The four candidate label counts 14, 15, 16 and 19 give 487 same-label pairs. Both methods tie all 487. Formal logic contributes the one other shared tie. No final tie crosses the selection boundary.

Across 52,416 final candidate pairs, 4,677 of 51,928 strict pairs disagree. Exactly one candidate matches the query label in 19,691 pairs, with two disagreements. When both match, discarding the 120 ties leaves 1,037 disagreements among 3,359 strict pairs. The pair-weighted statistic is `1 - 2 × 1037 / 3359 = 0.382554`. The equal-panel mean is 0.344533 over 25 defined panels. Moral scenarios contributes zero strict pairs in that group. These restricted summaries differ from the planned complete order with ties broken by row index.

## Evidence and replay

A Codex subagent used Python 3.11.15 at project base `40977a9`. The [input manifest](inputs.sha256) pins the evidence. The [independent check](check.py) verifies the panel hashes, reconstructs how the encoder assigns up to 47 content tokens and 17 marker tokens per prompt from the recorded lengths, fills both quota extremes, averages over eligible occupants of each slot and pair, and recounts inversions using rank positions. Inspection of the [receipt generator](../../t/night_duplicates.py) and [encoder](../../t/night_data.py) confirms the row selection and cap logic. This check takes the reported equivalence classes and measured scores as inputs. It did not regenerate token IDs from raw data, run a model or measure timing.

From the project root with assertions enabled, the [original replay](../../t/explanation.py) matched byte for byte and the [small test](../../t/test_explanation.py) passed 3,645 checks over 7,560 labeled permutations. The independent replay matches [check.txt](check.txt).

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=artifacts/tc-overnight
review="$base/reviews/explanation"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$review/inputs.sha256"
(cd "$base" && python3.11 -B t/explanation.py | cmp - reports/explanation.json)
(cd "$base" && python3.11 -B t/test_explanation.py | cmp - t/test_explanation.txt)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```
