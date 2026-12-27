# One key direction per head across all layers

**Supported on the stored comparison.** The readout plus one fixed key projection per head and layer reached Kendall and recall on all 32 first-query requests. Readout alone reached Kendall on three. The [plan](../../plans/depth-lines.md) held back the projection test. Earlier studies had already used these panels and pilot priorities. The two models share 16 panels, four [additional tasks](../../plans/fresh.md) and indices 1–3 of each [transfer task](../../plans/transfer.md). These are paired observations.

| First query | Tested | Kendall ≥ .5 | ≥12 hits | Centered ≥ .8 | Exact set | Releases | Full candidate rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Readout | 32 | 3 | 1 | 1 | 0 | 0 | 2,048 |
| Readout plus last two layers' lines | 32 | 22 | 17 | 16 | 4 | 12 | 1,664 |
| Readout plus all lines | 32 | 32 | 32 | 29 | 13 | 30 | 1,088 |
| Readout plus fixed first coordinates | 32 | 17 | 11 | 8 | 0 | 1 | 2,016 |
| Full minus all key lines | 32 | 5 | 1 | 2 | 0 | 0 | 2,048 |
| Query-selected proper suffix | 20 | 20 | 19 | 17 | 6 | 17 | 1,504 |

Success counts use provisional orders before fallback. Each proxy ranks by cosine using its own norms. Both top-16 sets are evaluated with full gradients. Each pilot tested one rule separately. All 16 first queries at 70M and 14 at 160M released the all-layer order. Seventeen releases changed membership. With four validation gradients averaged before normalization the same proxy had 32 Kendall and recall successes, 30 centered successes, 12 exact sets and 30 releases with two direction misses. [Counts and exceptions](check.txt)

## A release that changes direction

On `160-common1`, 46 of 496 sampled pairs and 187 of 2,016 overall disagreed. The proxy replaced IDs 3, 16 and 47 by 11, 29 and 54. Subtracting the same 64-row mean preserved the distance 137.588 between the selected means. Their norms fell from 274.681 and 229.199 to 195.765 and 176.109, taking cosine from .866082 to **.731056**. This was the only centered miss among the 30 first-query releases. The other two misses, `160-common2` and `160-quartz1`, refused at 74 and 60 sampled inversions. The latter retained .928889 of query energy despite centered cosine .616448.

## Projection and accounting

The [basis](../../selection/key_lines.py) uses the leading left singular line of the **query** map on the 48 nonrotary outputs. For query weight $W$, bias $b$ and layer normalization parameters $\gamma,\beta$, the matrix is $[W\operatorname{diag}(\gamma)(I-\mathbf{1}\mathbf{1}^\top/D), W\beta+b]$. The minimum recorded relative eigenvalue gaps were .116331 at 70M and .005719 at 160M. Signs cancel in the Gram. The directions depend on model weights alone. The [collector](../../selection/depth_lines.py) contracts the **key** output cotangent at each token with that unit vector, then sums those scalars times the corresponding affine input augmented by one. The bias and all cross-position terms remain. Projected query derivatives enter the gauge calculation only.

For depth $L$, heads $H$ and width $D$, storing the directions takes $48LH$ numbers. Each gradient adds $LH(D+1)$ coordinates to the entire untied readout, respectively 24,624 plus 25,755,648 and 110,736 plus 38,633,472. With 59 padded positions, direct key contraction uses $59LH(48+D+1)$ product terms including the constant, then a norm and query dot. Basis construction, readout, forward computation and reverse propagation through every block are extra. The measured collector also computes controls, checks and all-pairs Grams. Its per-panel collection fields sum to 94.224 and 297.790 seconds, excluding original full references, model and basis setup, and reporting. There is no timed execution of this selection policy here.

Each pilot buys the full query and both scores on 32 full probes. Approval leaves 32 proxy rows. Refusal completes full scoring. The 30 approvals therefore replace 960 full scores with proxy scores. The all-layer proxy retained median centered candidate energy fractions .957422 and .922838. For the first query these medians were .947433 and .867555. The separate depth rule chooses the shortest proper suffix whose key lines plus readout capture at least 90% of full query energy. Twelve 160M requests went directly to full. Of 20 attempts, three refused. Full-row charges include all 32 requests. The acquisition used full depth throughout. Checking the true centered updates afterward consumes the full reference. A useful timing question is whether shorter reverse passes can outweigh the extra 416 full scores on the suffix route.

## Metric changes and limits

For each fixed line, dividing the query output component by 16 and multiplying the key component by 16 preserves attention dots, including across positions. Both affine biases transform. The line lies outside rotary coordinates. Gradients transform inversely, leaving the other blocks unchanged. Thus the changed Gram is $G + 255Q - (255/256)K$ for the selected layers' query and key line Grams. Comparing readout with reselected winners in that metric gave 17 Kendall and 13 centered passes for all layers, 10 and 9 for the last two. Comparing changed rankings with the original in the intact metric gave 6 and 19 Kendall passes respectively. Both changes replaced at least one winner in every first-query panel. These are algebraic counterfactuals without pilots or checkpoint execution.

The [hinge bound](../../../tc-overnight/t/theory/pilot_kendall.md) for a fixed bad order uses at least 505 population inversions. Passing at 48 contributes at least 13 at radius 61. The [saved numerator](../../../tc-overnight/t/theory/uniform32.txt) gives risk below .05 with an independent uniform 32-subset and invariant order restrictions. Previously observed draws cannot establish fresh independence. This bound covers Kendall alone, individually, before conditioning on release. All 32 primary proxy rankings already passed Kendall. These results address the [LESSER diagnostic](../../plans/heldout.md) for an augmented gradient summary. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) requires deterministic individual cutoff certificates and savings.

## Internal replay

The [checker](check.py) independently rebuilt the [report](../../selection/results/depth-report.json.gz) decisions and reran the [reporting functions](../../selection/depth_report.py) one panel at a time. Ranking by signed squared cosine using exact integers for stored binary64 entries reproduced the inversion counts, ordered top 16, depth choices and direction decisions. It checked all 576 comparisons, floats within $2\times10^{-12}$ absolute or relative tolerance, receipt links, code hashes and Gram residuals. All 24 transfer panels also passed residual checks against [separate final-two-layer key acquisitions](../../selection/keys.py). Residual positivity alone cannot identify a projection. The collection code asserts equality of every scalar loss and checks equivalent contractions on head zero for rows 0 and 67. This internal AI review did not rerun models, reconstruct activations, verify acquisition chronology or establish exact real-gradient accuracy.

From the repository root with Python 3.11.15 and NumPy 2.3.5 available, check the [input hashes](inputs.sha256) and reproduce the transcript.

~~~sh
set -e
set -o pipefail
r=artifacts/tc-followup/reviews/depth-lines
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
