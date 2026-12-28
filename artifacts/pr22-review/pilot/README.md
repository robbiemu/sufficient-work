# Exact pilot releases and the key-line ablation

This new replay follows the exact-counting proposal and ablation request in the
[second review of PR #22](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490).
It reconstructs the scores from the stored group and projection Grams at
[revision 3b75e7ed](https://github.com/robbiemu/sufficient-work/tree/3b75e7eddf18744b05c7fc6ce57867da94e1b33e).
The replay uses frozen gradients and timing receipts. It ran no new model,
training, or policy timing.

## Eight fresh first-query requests

For each request, the saved query at row 64 chooses the shallowest proper
suffix reaching 90% of its squared gradient norm. A nonempty suffix adds
final normalization and complete trailing blocks to the readout. Full and
proxy keys use their own cosine denominators and the increasing-ID tie
rule. All eight proxies have positive score norms and meet the population
Kendall target. The replay matches the stored depths, sample discordances,
top-16 orders, returned rankings and candidate keys in both timing
repetitions. [Policy](../../tc-followup/plans/query-policy.md) ·
[Frozen measurements](../../tc-followup/reports/measurements.md)

Each numerator counts approvals among
$N=\binom{64}{32}=1{,}832{,}624{,}140{,}942{,}590{,}534$ uniform
subsets of the fixed panel. The registered cutoff is inclusive at 48.
The comparison at 51 is retrospective. [Cutoff 51 review](../../tc-followup/reviews/risk51/review.md)

| Pythia | Task | Population inversions | Saved pilot inversions | Approvals at 48 | Approvals at 51 |
| --- | --- | ---: | ---: | ---: | ---: |
| 70M | BoolQ | 8 | 3 | $N$ | $N$ |
| 70M | GSM8K | 201 | 51 | 867,318,319,812,185,463 | 1,117,168,083,635,790,639 |
| 70M | SQuAD | 25 | 1 | $N$ | $N$ |
| 70M | MRPC | 31 | 8 | $N$ | $N$ |
| 160M | BoolQ | 92 | 24 | 1,832,254,364,981,211,585 | 1,832,541,587,457,010,172 |
| 160M | GSM8K | 77 | 17 | 1,832,622,919,928,225,187 | 1,832,624,076,474,938,884 |
| 160M | SQuAD | 68 | 8 | $N-251$ | $N$ |
| 160M | MRPC | 25 | 6 | $N$ | $N$ |

An approval pays for 32 full and 32 proxy-only candidate evaluations. A
refusal reuses the pilot and pays for 64 full candidates. A full query is
charged separately on every request. Linearity of expectation gives the
totals below even when the uniform draws are paired across model sizes.
The counts give expected evaluations on these fixed orders. They carry
no wall-clock estimate.

| Cutoff | Saved-draw approvals | Saved-draw full candidate evaluations | Expected approvals | Expected full candidate evaluations |
| ---: | ---: | ---: | ---: | ---: |
| 48 | 7 | 288 | 7.473063354 | 272.861973 |
| 51 | 8 | 256 | 7.609555140 | 268.494236 |

On 70M GSM8K, the proxy has Kendall $0.800595$ and 14 shared winners.
The two full-gradient updates have cosine $0.915893$ before subtracting
the panel mean and $0.765907$ after centering. The ranking pilot releases
this proxy with probability $0.473265794$ at 48 and $0.609600222$ at 51.
The saved draw refused at 48, so it returned the full ranking. A release at 51
correctly authorizes the ranking even though the centered update misses
$0.8$. The probabilities are conditional on the eight fixed pairs of
orders and uniform sampling. [Fresh evidence](../../tc-followup/reviews/fresh/review.md)

## Paired key-line ablation

The replay rebuilds the following cosine rankings from the intact Gram
and each stored layer's key-line and control Grams. The control adds
the first nonrotary key coordinate per head and layer to the readout.
Centered updates use the intact gradient inner products. Each model
contributes the first query of the same 16 previously used panels.
The collector traversed every block. [Ablation plan](../../tc-followup/plans/depth-lines.md) ·
[Saved projection evidence](../../tc-followup/reviews/depth-lines/review.md)

| Representation | Kendall $\ge 0.5$ out of 32 | Centered cosine $\ge 0.8$ out of 32 |
| --- | ---: | ---: |
| Readout | 3 | 1 |
| Readout plus fixed control coordinates | 17 | 8 |
| Readout plus all weight-defined key lines | 32 | 29 |
| Full gradient minus all weight-defined key lines | 5 | 2 |

The all-line proxy released 30 orders at 48. One released centered update
missed the target. On `160-common1`, the sample had 46 inversions, the
population had 187, and the two sets shared 13 members. Its raw and
centered cosines were $0.866082$ and $0.731056$.

## Replay

The inversion graph has one edge for each discordant pair. While scanning
vertices, the state keeps selected past vertices that touch a future
vertex. Including the next vertex adds one to the selected size and
charges its edges to those past vertices. Each edge is charged when the
second endpoint is included. For example, on three IDs with a single
discordant pair, exactly one of the three two-ID samples charges an edge.
The code packs the counts by size and edge total into integers with
enough bits per coefficient to prevent carries. It checks two scan
orders from opposite ends of the two rankings, brute-force counts for
all five-row permutations and sample sizes, and each full histogram's
total and first two factorial moments. The moment checks count edge
endpoints directly, separating pairs with three and four distinct IDs.

Use Python 3.11 or later with assertions enabled. The standard-library
replay ran in one process on Python 3.11.15 with roughly 115 MiB peak
resident memory. [Deterministic transcript](check.txt)

```sh
shasum -a 256 -c --quiet artifacts/tc-followup/reviews/fresh/inputs.sha256
shasum -a 256 -c --quiet artifacts/tc-followup/reviews/depth-lines/inputs.sha256
python3 -B artifacts/pr22-review/pilot/check.py | cmp - artifacts/pr22-review/pilot/check.txt
```
