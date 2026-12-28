# Three bits about each candidate before the next query

On the 64 original Pythia-70M panels, three bits for the chosen suffix let a deterministic pilot certify the centered direction on every first query, **17 before any full candidate probe**. All 64 directions actually passed. On the 32 paired panels the same test certified 28 and refused four failures. Counting only full rows hides a cost. On those paired first queries, recomputing a complete backward pass after the chosen suffix would visit **more** transformer blocks than direct scoring.

[Sharp cutoff theorem](theorem.md) · [Full record plan](../plans/angle-bits.md) · [Continuous counts](counts.txt) · [All decisions](outcomes.json) · [Earlier test](../gate/README.md) · [Cohorts and original timings](../reports/measurements.md)

## Which information is available?

Use [the same 64-candidate problem](../gate/safety.md), with nonzero visible blocks and a hidden space of dimension at least one. The direction target is centered cosine at least .8 with both updates defined. Kendall at least .5, 12 hits and equality of 16-element sets are separate targets. Score with a fixed orthogonal projection. Give the full validation gradient to the pilot before probing. A refusal finishes at 64, reusing earlier probes. We count early approval only before probe 64.

On an earlier evaluation of the same candidate at the same checkpoint, retain the index of the angle of its full gradient from its visible projection, in $2^b$ equal cells from zero to $\pi/2$. At $b=3$ one fixed projection costs 192 bits for the 64 rows. A suffix can depend on the future query. For 6 or 12 possible proper depths, keeping one field per depth costs 144 or 288 **bytes** per panel. This excludes keys, integrity information, packing and access. Compute all block energies on acquisition. Building nested norms then takes one running sum per row, plus the bin searches. Avoid credit for any projection that was chosen only after seeing the answer.

The [encoder](encoder.py) uses half-angle identities, directed integer square roots in units $2^{-192}$ and binary search. The boundary at 45 degrees goes in the higher angle cell. An unresolved boundary raises an error in this study. A service should fall back or widen a record in that case. For a projected squared norm $d$, a cell ending at $\beta<\pi/2$ gives hidden squared norm at most $d\tan^2\beta$. Leave the last cell unbounded. For score keys maximize the signed projection term plus the residual term over the cell as in [the theorem](theorem.md#how-to-use-the-record). An unproved derivative sign permits the unrestricted maximum. Use outward integer ticks as in the [gate proof](../gate/safety.md). For the bounded displacement test relax the lower common radius to zero in finite bins. If a tail cell remains unpaid use only the unbounded common-displacement test, refusing any case with an unbounded missing switch. The individual symbol for the chosen depth is the only extra information used. Other suffix fields could give additional constraints.

The [independent theorem audit](../reviews/angle-theorem/review.md) treats unrestricted queries for a single projection, prior to any other replies. At the query-selected suffix, the normalized hidden query has length at most $\sqrt{.1}$. The upper guarantee still holds. The unrestricted lower bound can use queries outside this subclass.

## Results with three bits

Both models use the shallowest proper suffix providing at least 90% of validation gradient energy, including the readout, or complete in full if that would require every block. The candidate depth is chosen by the full query. The paired key-line comparison takes a different projection, fixed before selection and requiring a full reverse traversal. The primary panels use two losses on 32 prompt panels from four sources. Eight transfer cases (index zero, two checkpoints) were outside the earlier direction experiment. The 32 paired cases reuse indices 1–3 of those four transfer sources plus four other tasks at the two checkpoints. The predictive results of other tests on these data were known. This is a retrospective study and the two query choices share examples.

| Projection and query | Panels | Good direction | Early direction | By probe 32 | Before set on same path | Full rows paid | Pair decoder | Joint rank and direction paid |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary suffix, first | 64 | 64 | 64 | 59 | 60 | 973 | 1,018 | 1,668 |
| Primary suffix, mean | 64 | 64 | 64 | 62 | 64 | 1,022 | 1,023 | 1,737 |
| Extra suffix, first | 8 | 8 | 8 | 5 | 8 | 271 | 294 | 337 |
| Extra suffix, mean | 8 | 8 | 8 | 5 | 8 | 238 | 268 | 329 |
| Paired suffix, first | 32 | 28 | 28 | 15 | 28 | 1,176 | 1,211 | 1,405 |
| Paired suffix, mean | 32 | 31 | 31 | 24 | 29 | 896 | 976 | 1,216 |
| Paired key lines, first | 32 | 29 | 29 | 11 | 28 | 1,357 | 1,391 | 1,534 |
| Paired key lines, mean | 32 | 30 | 30 | 17 | 28 | 1,096 | 1,186 | 1,382 |

The [pair decoder](../set-price/README.md) has the same fields and purchases, with its own order. It returns the actual full set, a different deliverable. On the primary first queries, direction beat the pair decoder in 36 of 64 cases. None of the 272 projection and query combinations at **any** of the seven widths issued a wrong assurance. The [replay](replay_words.py) verifies each against the saved numerical reference. Distinct outcomes and errors are not independent samples. All 272 proxy rankings met Kendall. Failed first-query suffix directions were `70-math`, `70-common1`, `160-common1` and `160-quartz1`. The last three still had respectively 11, 13 and 13 hits. The one failed suffix mean was `160-quartz2`.

### Full rows saved after refusals, direction only

| First queries | Total | No field | 1 bit | 2 bits | 3 bits | 4 bits | 6 bits | Exact lengths |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary suffix | 4,096 | 1,537 | 2,191 | 2,787 | 3,123 | 3,215 | 3,340 | 3,383 |
| Extra suffix | 512 | 0 | 67 | 186 | 241 | 261 | 291 | 295 |
| Paired suffix | 2,048 | 117 | 370 | 704 | 872 | 940 | 1,000 | 1,019 |
| Paired key lines | 2,048 | 85 | 266 | 617 | 691 | 791 | 851 | 862 |

The last column uses the actual lengths and the lower radius of the common sum. At `challenge5-text` the fourth bit changed the order and cost two extra probes, 30 instead of 28. The grid figures in [counts](counts.txt) group each continuous stop up to the next planned checkpoint. This is a **delayed report** with the earlier proof retained. It continues to check intermediate prefixes. It makes no assumption that a floating proposal would succeed again if attempted only at checkpoints.

## Cost of obtaining the information

Three-bit direction decisions on first queries, counted in logical transformer block traversals. A partial row at depth $d$ costs $d$ visits. A full row costs the model depth $L$. A restart after partial scoring pays $d+L$ for that row. Resuming a saved reverse computation would pay $L$ in total. The key lines proxy takes $L$ either way before full acquisition. Its resume column assumes that the remaining gradients are available without a new traversal. Both comparisons exclude forward passes, the readout, other parameters, gradients of selected updates, activation storage and query costs. Blocks have unequal costs across models. These are counts, with no runtime conclusion.

| First queries | Direct | Partial on all | Subsequent full | Total restarting | Total resuming |
|---|---:|---:|---:|---:|---:|
| Primary suffix | 24,576 | 8,960 | 5,838 | 14,798 | 12,727 |
| Extra suffix | 4,608 | 2,496 | 2,466 | 4,962 | 3,737 |
| Paired suffix | 18,432 | 9,152 | 11,148 | 20,300 | 14,813 |
| Paired key lines | 18,432 | 18,432 | 13,296 | 31,728 | 18,432 |

Charge one full validation row or the four used in the mean. The full reference pays that too. If the records themselves come from an extra acquisition, add all 64 full rows per panel once. On the two primary requests per panel, that gives $4,096+1,995$ full candidates against 8,192 without caching. Reusing the actual later probes across the two requests would change 1,995 to 1,540 distinct full rows. A direct service that can keep every gradient pays just 4,096 once. On the paired suffix, $2,048+2,072$ already exceeds 4,096 without probe reuse. Where the query bank is known in advance the baseline can also store just its full-score ingredients. The angular records address unknown future queries under limited retained space.

## Replay

From the repository root, Python 3.11.15. NumPy 2.3.5 proposes positive-definiteness witnesses only. The [split check](data.py) verified 190 blocks from the additional panels by integer congruence. The earlier [component checks](../reviews/panel-measurements/review.md) apply to the paired ones. All rank and update decisions agree with prior records. One split verification took 5.23 seconds and a full gate simulation on these summaries took 19.88. The first replay attempt stopped because the comparison included an unrelated hindsight diagnostic absent in the new record. Excluding that single field reproduced every original 0-bit and exact-length decision, schedule and counter.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/angle-bits
shasum -a 256 -c "$d/inputs.sha256"
cd "$d"
shasum -a 256 -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3.11 -B data.py | cmp - split.txt
python3.11 -B replay_words.py | cmp - outcomes.json
python3.11 -B results.py | cmp - counts.txt
~~~
