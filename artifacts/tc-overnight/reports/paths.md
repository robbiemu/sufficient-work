# Certifying a range of validation requests before selection

A user may decide how much weight to give one of four validation examples. On each held-out subject, use a single random order of the 64 candidates to probe a prefix, then license an entire nested range of possible requests. With optional stopping the rule licensed every point on **all four rays** on 10 of 26 subjects. It avoided just 52 full candidate evaluations there. The [larger family of all mixtures](simplex.md) is harder.

[Plan](../plans/query-paths.md) · [Additional stopping rule](../plans/optional-radius.md) · [Fixed results](paths.json) · [Optional results](radius.json) · [Independent replay](../reviews/paths/review.md)

## Before scoring the remaining candidates

Use the [frozen four-query score contract](four.md). With $u$ uniform on four queries, consider every $(1-t)u+t e_j$ for $0\le t\le r$ and all $j$. Each prefix candidate supplies four head and four full coefficients. Require that the keys would be the same on full acquisition, with the same ID ties. The pool, the nested family, and the two score maps must be fixed independently of the uniform [permutation](../plans/query-draws.json). Such rays arise when varying emphasis on one constituency in a small fixed validation batch. No distributional model of gradients is needed.

Kendall $\tau\ge1/2$ permits at most 504 disagreements on 64 IDs. For $m=32,36,\ldots,60$ and $c=\binom m2$, require the entire family to have at most
$$
 h_m=\max\{\lfloor48c/496\rfloor,\ c-1512,\ \lfloor183c/1540\rfloor\ \text{if } m\ge56\}
$$
pilot disagreements. Check the query normalizers and the count at every pair crossing **and between** crossings. An isolated tie can be the only failure. On the first pass complete only the remaining head keys. On abstention reuse the full probes and complete the full order. The direct comparator has the same four query gradients and 64 full candidates.

The [optional proof](../t/theory/optional-radius.md) and [independent check](../reviews/optional/review.md) bound the probability of **any** false assurance over the counts and nested ranges for one subject by 0.049999943. At fixed 32 the bound is 0.04974234. A bad family contains an inversion graph with at least 505 edges. Nested images in the finite graph space have a smallest bad member, so one graph suffices. Convex hinge expectations on a smaller uniform subset bound the chance of ever crossing the permitted counts, by conditioning on the last crossing. This argument permits adaptive stopping and keeping earlier passes. It gives neither a posterior risk conditional on passing nor a simultaneous guarantee across subjects or different families. Independence is a design assumption. Saved permutations establish their contents.

## Held-out results

Each count is out of 26. All passes were correct on the saved full comparisons. In particular the zero-approval cell supplies no conditional error estimate. All policies charge 104 full query examples. Head counts below exclude those already obtained inside the full pass.

| Radius | Actually good | 32 pass / refuse | 32 full / head | Optional pass / refuse | Optional full / head | Reached prefix sweeps | Sweep seconds |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 26 | 15 / 11 | 1,184 / 480 | 23 / 3 | 1,084 / 580 | 86 | 2.257 |
| 1/4 | 24 | 3 / 23 | 1,568 / 96 | 17 / 9 | 1,420 / 244 | 164 | 4.490 |
| 1 | 23 | 0 / 26 | 1,664 / 0 | 10 / 16 | 1,612 / 52 | 205 | 5.992 |

The average licensed length increased from 0.10106 at 32 probes to 0.56827 across the eight stops. The true mean length was 0.91423. No interval overran its true endpoint. Seven nonempty best intervals were open. In computer_security the count changes 504, 505, 505 across the first failing tie. In virology the counts are 504, 504, 505. The tie belongs to the passing side only in the latter case. Conversely professional_law never exceeds 328, yet even its center was refused.

The full diagnostic scanned 208 prefixes and 607,984 pair crossings, taking 6.159 s plus 11.056 s for verification. The draw took 0.001625 s. [Clock receipts](radius-clock.json) cover the score analysis. Add the [model and comparison dependencies](four.md) once to reproduce this work. The full-probe counts simulate deploying a partial policy. The reports validate against the complete table and show no live deployment time for stopping early.

## When the update transfers for free after an audit

A different [precheck](../t/theory/selection-cell.md) uses the full table and the two center selections, including their measured update comparison. For each winner and outsider require the winner's affine gap to stay nonnegative at every vertex of the contracted simplex, strictly positive whenever the outsider has tie priority. These checks are necessary and sufficient to keep each set unchanged for the whole region. Thus both selected **full** updates and their centering pool are unchanged. This guarantee applies to the entire simplex region, beyond the four rays.

| Radius | Both memberships preserved | Recall and centered direction each authorized | Full membership alone preserved |
|---|---:|---:|---:|
| 0 or 1/4096 | 26 | 25 | 26 |
| 1/1024 | 21 | 21 | 24 |
| 1/256 | 19 | 19 | 22 |
| 1/64 | 12 | 12 | 15 |
| 1/16 | 4 | 4 | 4 |
| 1/4 or 1 | 0 | 0 | 0 |

The [cell calculation](cells.json) scans 39,936 pairs in four coordinates and solves 780 small norm systems. It checks 1,664 named vertex orders plus the endpoint and outside witnesses. For future requests compare $1-4\min_i w_i$ with the stored endpoint and its tie flag. The common packet costs 3,790 logical bits plus 3,328 mask bits for sets. Keeping only the full answer can use 3,757 plus 1,664 bits. Charge 64 cached row scores per refusal and any new audit of directions. That full-only alternative has strictly larger certified radius on ten subjects. A membership change ends this proof. It need not harm direction, motivating the [edit calculation](directions.md).
