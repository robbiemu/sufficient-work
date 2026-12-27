# Attainable orders on the 130 paid requests

The [submitted replay](../../span/rerank.py) reproduced the [saved file](../../span/order-range.json) byte for byte. My [independent check](check.py) agrees on the full order counts and both inversion extrema overall and per top-16 mask. It confirms every possible mask and its overlap with the archived readout selection. The [inputs](inputs.sha256) pin both revisions and the [service](../../plans/rerank.md) and [order](../../plans/order-range.md) contracts.

| Service | Proposals | Attainable masks | Kendall ≥ 1/2 | ≥ 12 hits | Exact top set |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full box | 1,167 | 1,141 | 127 | 125 | 39 |
| With recorded identities | 181 | 155 | 130 | 125 | 41 |

The last three columns count guarantees among 130 requests each. The largest proposal counts before the precedence filter were 969 and 35. The checker rebuilds the binary64 readout keys and sums them exactly. It retains lower-ID priority at equality. Thus Kendall uses all 2,016 pairs and permits 504 inversions.

## Why each order is attainable

On [these inputs](../../span/rays.json), the allowed query mixtures have positive squared length throughout the box. Compare full scores by $v|v|/n$, with $v$ the sum of active dots and $n$ the candidate squared length. Checking four endpoint combinations with outward root bounds encloses each score.

For an independent witness, spend half the allowed query diagonal perturbation on each distinct query and expand [identical queries](../../span/qwen-classes.json) together. Positive leading minors certify the reduced Gram. A candidate equal to a query uses its exact Gram row. For other classes perturb dots and squared length, halving the move until the bordered determinant is nonnegative. The Schur complement then permits that row. Convexity and continuity give every score in the resulting inner interval $[l_i,h_i]$. Choose one vector per class. Its query projection is fixed by the chosen row, and a common orthogonal axis suffices for every residual. Candidate cross terms are free.

Classes whose outer intervals overlap have disjoint ID ranges here, so even equal scores keep each class consecutive. On subject 11 Q3, ID 23 cannot split the tie between 2 and 18. A hypothetical three-way tie with ID 10 would allow that split. The checker also handles a top-16 cut inside a class.

For each class order allowed by outer intervals, $h_i>l_j$ for every earlier $i$ and later $j$, checked pairwise. Take $\delta$ equal to the smallest such gap divided by 64. Assign $s_i=\max_{j\ge i}(l_j+(j-i)\delta)$ in order positions. These scores strictly decrease and stay within the inner intervals. This constructs a completion for each order separately.

## Counting and limits

The checker propagates prefix counts and inversion extremes by placed IDs and selected winners. Appending a class charges a fixed number of inversions for that state. Freely sortable blocks before all remaining rows contribute factorials on each side of the cut. Subject 14 Q3 gives $19!16!15!14!$ full orders across $\binom{19}{16}=969$ masks, then one order with identities.

On subject 6 Q1 the readout places 58, 62, 13 in that relative order. For $v|v|/n$ the lower bound for 58 exceeds 18.7 and the upper bound for 13 falls below it. Within this triple either neighbor can swap with 62. Reversing both would put 13 before 58. The pair bound of 211 falls to an attainable 210. Each service improves the pair bound on 34 requests.

This internal Codex review covers orders under the stated PSD model. It leaves direction, measured comparisons, acquisition costs and the cutoff and savings requirements of [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open. A shared completion across several requests could further restrict the joint outcomes.

## Replay

From the repository root with Python 3.11.15 and its standard library, compare the [transcript](check.txt) and both manifests.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/order-attainment"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/span/rerank.py" --compare "$x/span/order-range.json" | cmp - "$x/span/order-range.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
