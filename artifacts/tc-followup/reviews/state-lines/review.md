# One key direction per head across Pythia checkpoints

**Supported on the stored panels.** At the final 70M checkpoint, one direction per head in each of the last two layers retained 99.69% of those layers' raw key-gradient energy for letter loss and 99.70% for text loss. The corresponding shares of the entire gradient were 91.50% and 89.79%. At 160M the same construction retained 99.73% of the local key energy and 18.14% of the whole. The proxy with readout failed the Kendall target on all four 160M transfer panels for both query definitions.

## Matched comparisons

Each entry is the median of **four panel ratios**, in percent. The first four numeric columns divide by key energy in the last two layers. The final column divides by whole-model energy. All use raw candidate gradients except the centered column. SVD denotes the alternative leading singular line in the [plan](../../plans/key-lines.md). The offset line was the primary hypothesis. The control uses the first nonrotary coordinate.

| Model, step and loss | SVD | SVD centered | Offset | Control | SVD / whole |
| --- | ---: | ---: | ---: | ---: | ---: |
| 70M 64k letter | 64.32 | 70.92 | 58.73 | 2.82 | 8.41 |
| 70M 80k letter | 99.59 | 99.58 | 97.88 | 0.28 | 96.33 |
| 70M 96k letter | 99.40 | 99.40 | 97.72 | 1.28 | 76.33 |
| 70M 143k letter | 99.69 | 99.69 | 97.98 | 1.83 | 91.50 |
| 70M 143k text | 99.70 | 99.69 | 98.11 | 1.97 | 89.79 |
| 70M response | 99.63 | 99.63 | 96.08 | 2.25 | 76.20 |
| 160M response | 99.73 | 99.73 | 98.25 | 2.68 | 18.14 |

The [original five states](../../plans/trajectory.md) cover panel indices 2 and 3 of four corpora at two losses. The [six later additions](../../plans/late.md) use index 2 only. These give 80 and 48 tables. All 16 final tables duplicate the original primary losses and Grams exactly. The line comparison uses index 2 across all eleven states, then index zero of four [response tasks](../../plans/transfer.md) at each model size, giving 88 plus 8 tables. Each has 64 candidates and four queries. The median whole share rose between 64k and 80k and fell at 96k. These observations on one run leave the transition time and cause open.

## What the line measures

In [key_lines.py](../../selection/key_lines.py), write $C=I-\mathbf1\mathbf1^\top/d$, $Z=W\operatorname{diag}(\gamma)C$ and $u=W\beta+b$ on the 48 nonrotary query outputs. Row centering implements $C$. The principal eigenline of $ZZ^\top+uu^\top$ is the leading left singular line of $[Z,u]$. This describes the parameter map. Its inputs need no empirical covariance estimate. All stored leading gaps were positive. At initialization the zero-offset fallback coincides with the control.

Extend a unit line vector $e$ by zeros on the 16 rotary outputs. With affine input $x_t$ and key cotangent $a_t$, the projected gradient is represented by $\sum_t(e^\top a_t)[x_t^\top,1]$. Taking its Gram **after** summing positions keeps cross terms and bias. Heads occupy disjoint output rows. One line per head therefore retains 16 vectors of length 513 at 70M or 24 of length 769 at 160M, in addition to the readout for scoring. The [suffix backward pass](../../selection/keys.py) remains necessary. For a candidate Gram $G$, raw energy is $\operatorname{tr}G/64$ and centering subtracts $\mathbf1^\top G\mathbf1/64^2$. The separate observed query fraction pools attention queries across unpadded positions of all 68 examples.

Fix $P=ee^\top$ at the original checkpoint. Transform the query affine outputs by $A=I-P+P/16$ and keys by $A^{-1}$, including both biases. These symmetric maps commute with rotary encoding, so every attention logit is preserved. A common nonrotary key shift adds a constant to each query's allowed logits and cancels under softmax. Under the fixed coordinate change the projected gradients scale inversely. The [reporter](../../selection/line_report.py) correctly uses

$$G'=G+255G_{Q,P}+(1/256-1)G_{K,P}.$$

It reselects the reference and compares updates in $G'$. At 143k, rescaling on the SVD lines took readout-only Kendall successes from one to four for first-query letter loss and from zero to one for first-query text loss. These are real-arithmetic predictions from measured Grams. The separate omission control deletes **offset** key projections. It cannot establish necessity of the SVD lines.

## Ranking and pilot limits

Each proxy normalizes its own gradients. The query is the first validation gradient or the average of four before normalization. Both chosen top-16 updates use the intact metric except in the rescaled comparison. With readout, both the SVD and offset proxies passed all four final 70M original pilots in each loss and query stratum, with three exact sets per stratum. On the 70M response panels the SVD proxy met the Kendall target on four, releasing two first-query orders and four average-query orders.

In the [136k ARC Challenge text panel](../../selection/lines/step136000-challenge2-text.json.gz), the average-query pilot saw 22 inversions in 496 pairs and passed the cutoff of 48. There were 63 inversions in 2,016 pairs overall, so $\tau=1-63/1008=0.9375$. Fourteen winners agreed. The raw update cosine was 0.8344. With coefficients $4\mathbf1_S-\mathbf1$ it fell to **0.6799**, below 0.8, even though the lines retained 92.81% of centered whole energy before adding the readout.

The pilot concerns $\tau\ge 0.5$ for one fixed proxy with uniform sampling and invariant restrictions of the two orders. Reusing the archived priorities across exploratory methods gives no joint or post-selection assurance. A release counts 32 full candidate rows and requires scoring 32 more provisional rows. A refusal uses 64 full rows. Query work is additional. Even the omission proxy can require essentially the whole backward pass. The recorded state acquisition components sum to 1,459.942 seconds. Line capture and checking sum to 378.234 and 24.619 seconds. They exclude setup and receipt writing. No prospective line policy was timed.

For the local [LESSER diagnostic](../../plans/heldout.md), these panels distinguish compression of a key block from predicting the full ranking or centered direction. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires deterministic cutoff decisions and quantified savings. A follow-up is whether earlier layers recover the missing 160M energy and ranking on other panels.

## Verification

This internal Codex review pins the [inputs](inputs.sha256), including the [state](../../selection/results/states.json.gz) and [line](../../selection/results/lines-report.json.gz) reports. The [checker](check.py) independently converts the Gram entries used in decisions to integer multiples of $2^{-384}$ and verifies integrality. Signed squared score comparisons, inversion counts, selected sets and centered direction thresholds use integer arithmetic. It checks both [state controls](../../selection/state_report.py), five gates, all ten line comparisons, aggregate denominators, and positive semidefinite remainders within $10^{-10}$ times the containing attention trace. Sixteen earlier per-head key tables also agree. [Detailed results](check.txt)

Rerunning both reporters changed floating cosine, median and parameter summaries. Every discrete field matched and each difference divided by $\max(1,|\text{stored}|)$ was below $10^{-12}$. This replay starts at the stored contractions. It cannot independently recover the actual eigenvectors or projected derivatives from the tables, establish draw chronology or certify exact real gradients. No weights, raw examples or new model runs were used.

Run from the repository root with Python 3.11.15 and NumPy 2.3.5.

~~~sh
set -e
set -o pipefail
r=artifacts/tc-followup/reviews/state-lines
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
