# Can we keep just one candidate live?

**Yes, at a cost.** In the supplied order a single pass acquired the correct 16 winners on all 104 first queries. It used 43,502 of 47,616 candidate block visits. That is 6,573 more than the continued [priority search](../exact-set/README.md). The saving disappears here when a fixed chunk of 16 stays live to the maximum required depth in that chunk.

[Plan](../plans/ordered-stream.md) · [Policies](reader.py) · [Reference and costs](replay.py) · [Per-request comparison](prices.csv) · [Complete summaries](counts.txt)

## What the reader sees

Use the same exact cosine keys, fixed priority and independent-tail model as in [the price proof](../exact-set/README.md). The positive remaining query energy precheck passed at every proper depth on every request. The lower-ID tie rule holds throughout. Get the query first. For each candidate in supplied order start one forward pass and the head, then only continue or stop. Maintain a heap of the best $k$ completed scores. A row can be discarded once the greatest possible key at its prefix falls below the current kth key. When the heap has fewer than $k$ rows, complete the current row.

The current boundary never decreases. By induction the heap contains the true winners among all earlier candidates, since none discarded could beat its boundary even at discard time. This proves exact recovery. At an incomplete row in the sequential model, stopping earlier without retaining it for later can be unsafe. It is possible for all later rows to score below the row's upper limit. Our rule does not assume that other rows have even had their heads read. It stores one activation tape, the query, the $k$ best keys and IDs and two scalar accumulators for the current dot and squared length. It may compute and later drop candidates that the priority search could have excluded earlier.

**Uniform random order, exactly.** For each row $i$ and proper depth $h$, let $m_{ih}$ count true keys greater than the row's upper key there, including the ID and open-end tags. The row itself cannot be among them. The expected visits over a uniform order are
$$
  \sum_{i,h}\min\{1,k/(m_{ih}+1)\}.
$$
The next step is needed just when fewer than $k$ of those rows have appeared. Upper keys only decrease with depth, so this also ensures no earlier stop. The row's position among those $m_{ih}+1$ rows is uniform. Restrict the sum to the last proper depth for expected full evaluations. The calculation uses the full reference after the experiment. A real reader only needs its permutation and current heap.

For example at one step, take query $(1,1)$, $n-1$ rows $(-1,-1)$ and one $(1,1)$, with the first coordinate visible. At $k=1$ a priority decoder spends one purchase. The stream needs to reach the positive row because the earlier negative heads can still win. It then stops on every remaining negative head. It pays $n$ with that winner last and $(n+1)/2$ on average. This rules out the priority search's worst-case guarantee for this fixed streaming order.

## Cost of parallelism

A chunk of $b$ rows can share the boundary from before the chunk. Every early exit remains valid. The heap updates with all fully scored rows before the next chunk. Immediate removal charges each row its own depth. A fixed chunk with idle or unremoved lanes instead pays $b$ times its greatest depth. Count the last partial chunk by its actual size. These are logical costs. Compacting a batch or transferring activations may itself be expensive.

With the option of suspending all candidates, take the largest $k$ **current upper keys** in each round and advance every unfinished member once. When all $k$ are known, stop. Every current top-$k$ upper key is at least the true kth key. All advanced outsiders therefore still need this step for the upper certificate. The procedure costs precisely $P_+$, as in the priority proof. Group the round's updates by current depth for a possible implementation. The first queries needed 3,663 rounds and 5,869 such groups in total. The peak of six counts distinct depths advanced in one round. It does not bound live tapes or occupied hardware.

## Replays

These are separate policies on the same first queries, with all 104 actual sets recovered by each. Every method has at least 6,656 candidate forward passes and heads plus 104 full queries, costing 744 common query blocks. The table counts candidate blocks and full candidate scores. A direct or one-tape stream has one candidate forward per row.

| Method | Visits | Full scores | Saved visits on | Visits if each chunk stays dense |
|---|---:|---:|---:|---:|
| Direct | 47,616 | 6,656 | 0 | 47,616 |
| ID stream | 43,502 | 5,175 | 77 | 43,502 |
| Reverse stream | 43,328 | 5,135 | 77 | 43,328 |
| Uniform mean | 43,387.459 | 5,154.814 | — | 43,387.459 |
| ID chunks of 4 | 43,868 | 5,287 | 76 | 46,988 |
| ID chunks of 8 | 44,193 | 5,391 | 75 | 47,424 |
| ID chunks of 16 | 44,763 | 5,576 | 74 | 47,616 |
| By head upper key | 41,081 | 4,470 | 77 | 41,081 |
| Top 16 by upper key each round | 36,929 | 3,212 | 77 | — |

Full counts for the chunks are logical completions with immediate removal. At width 16 all 6,656 candidate slots execute through the last block under the dense charge. The head-ordered stream requires all heads in advance. Keeping no tapes at that point costs 13,312 candidate forwards including repeats. ID traversal used 33,079 prefix comparisons in addition to heap maintenance and exact comparisons. It cost 21,067/24,576 candidate blocks on the primary 64, 4,520/4,608 on the extra eight and 17,915/18,432 on the paired 32. A [follow-up plan](../plans/dense-selection.md) tests keeping one group intact under a different order of probing.

A different two-stage policy first advances every candidate to the same depth. It finishes candidates in descending order of their upper keys there, stopping once all remaining keys are below the completed boundary. A full-depth first stage just scores directly.

| Screen | Resume | One restart on each survivor | Restart wins / losses | Candidate forwards with restart |
|---|---:|---:|---:|---:|
| Head only | 47,616 | 47,616 | 0 / 0 | 13,312 |
| First 90% query energy | 41,493 | 58,150 | 37 / 67 | 11,658 |
| First 15/16 query energy | 40,307 | 58,308 | 45 / 59 | 11,280 |

At the four-query mean, ID order used 41,720 of 47,616 visits. Across all 15 overlapping subsets it used 638,566 of 714,240. Each subset is a separate retrospective request. The query column here and in the price census counts one full query **batch** per request. Counting individual validation examples with no reuse instead gives 2,976 common blocks for means or 23,808 across the 15 subsets. Neither convention affects candidate prices. These are arithmetic replays on retained component Grams. Model precision, time and training utility require separate checks.

## Reproduction

From the repository root, Python 3.11 with assertions. The [controls](controls.py) enumerate every arrival order for 768 small panels. The replay supplies the current upper key at a purchased depth. It can cache calculations between methods to verify their decisions. Every method pays for its own inputs in the comparisons.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/stream
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
~~~
