# What does a direction check cost on top of exact selection?

**88 additional candidate block visits on 104 first queries.** At the proxy depth chosen by 90% of validation gradient energy, finding the full winners took 36,939 visits. Finding them and certifying whether the proxy winners preserve a centered update cosine of at least $4/5$ took 37,027. All 104 final charges can be proved minimal from what was read. The test rejected four updates. Only 65 of the 100 passing selections recovered exactly the same set.

This is a retrospective accounting on archived untied Pythia gradients. It complements the [prospective study](../reports/measurements.md) and the [sharp probe limit](../papers/selection.md) in a different oracle. The full query is paid. Every additional observation follows the backward order and there is no advance candidate record.

[Exact joint price and proof](theorem.md) · [Plan](../plans/ordered-direction.md) · [Code](replay.py) · [Adversarial tests](controls.py) · [Counts](counts.txt) · [All receipts](prices.csv)

## What the algorithm does

Compute the proxy set. Run the [upper search for exact winners](../exact-set/README.md). A proxy-only candidate that is still partly hidden could make the updates point in opposite directions. Finish each such candidate. The remaining unknown rows contribute equally to the two centered sums. Minimize the direction margin over their possible common displacement. A single quartic suffices. If the certificate fails, move every least-read row forward one block. Continue to a proof or to full scoring. We call this the yes procedure. The no procedure attempts the opposite verdict first. Both always decide. If the returned direction is bad a user can select the true winners, already available.

The [theorem](theorem.md) shows how to price **every** transcript required to return both outputs. It gives a sharp deterministic worst-case factor of $4/3$ with exact resumption under the stated assumptions. A reader asked only for a direction verdict could be cheaper. The replay checks all 1,560 requests for a positive 17th key by separate full reference, so the favorable side of the membership theorem always applies. On those requests the cheaper of the two procedures equals the pointwise minimum. We report both fixed procedures. The minimum column is a hindsight benchmark.

## Counts

The readout proxy pays the readout on every row, with depth zero. The deeper proxy pays the shortest whole prefix with at least 90% of query energy for **every** candidate. Either can then buy further blocks. Columns count candidate block visits except for sample, pass, exact and save counts. Set means just membership with that same compulsory prefix. Save counts requests using fewer visits than direct under the yes procedure. Restart buys the common prefix once, then restarts from the top at every next depth including forced completions, with no reuse of intermediate work. This is one conservative implementation.

| Proxy and requests | Count | Pass | Exact | Save | Direct | Set | Yes | No | Minimum | Restart yes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Readout, first | 104 | 8 | 0 | 8 | 47,616 | 36,929 | 46,499 | 45,930 | 44,813 | 206,248 |
| Deeper, first | 104 | 100 | 65 | 76 | 47,616 | 36,939 | 37,027 | 47,616 | 37,027 | 121,844 |
| Readout, mean | 104 | 2 | 0 | 2 | 47,616 | 34,112 | 47,315 | 44,523 | 44,222 | 211,366 |
| Deeper, mean | 104 | 103 | 59 | 92 | 47,616 | 34,194 | 34,218 | 47,616 | 34,218 | 109,047 |
| Readout, all | 1,560 | 53 | 0 | 53 | 714,240 | 532,750 | 706,934 | 677,231 | 669,925 | 3,153,953 |
| Deeper, all | 1,560 | 1,519 | 813 | 1,265 | 714,240 | 533,604 | 536,376 | 714,142 | 536,278 | 1,792,889 |

The first validation query is primary here. The mean uses all four. All 15 overlapping subsets include both and are priced as separate requests. Add respectively 744, 744 and 11,160 full query block batches to every method, comprising 744, 2,976 and 23,808 individual query block visits. Also add one forward and readout per example, including each of 64 candidates per request. Restart can require further readouts, storage or recomputation of activations. Direct scoring and both procedures use the same bank, precision and tie rule. The [independent bank checks](../reviews/ordered-census/review.md) cover all 1,800 component matrices. No panel required the zero-visible-update fallback.

Of the 104 deeper first queries, 64 of 64 primary and eight of eight extra passed. In the paired group 28 of 32 passed. Twenty-eight of 104 used all candidate blocks including all four failures. The other 76 include **23 with different winner sets**. Among the 88 added visits, 23 finished proxy-only rows and 65 advanced common outsiders. Overall 3,258 of 6,656 candidate rows reached full depth. The common prefix accounts for 20,608 of 37,027 visits. The yes procedure ran 78 quartic tests. At the readout it ran 235 and finished 6,328 rows. The [counts](counts.txt) break out cohorts, opposite attempts and self-checks. For all overlapping deeper requests the 98 visits above the hindsight price came from eight bad directions. No incorrect verdict occurred in either procedure.

**Two first requests.** On `openbook0-letter` the deeper proxy retains 13 winners. Membership costs 164 visits. Eleven more visits suffice to finish the disagreements and prove a good direction at 175 of 384. On `70-math` the proxy retains 14. Even after the disagreements are complete at 319 visits, the unobserved common sum admits both verdicts. The answer is no and all 384 visits are necessary. A larger overlap alone cannot certify direction.

## Costs outside the count

Each block price includes access to its gradient coordinates. Computing the query energy, candidate dots and squared lengths, ranking and managing the search still take time. The reader must keep enough paid coordinates or sufficient sums to form the two prefix updates after learning $F$, the fixed hidden combination and the relevant Gram entries. Retaining the paid vectors suffices. Forming these by direct summation costs a pass over the relevant coordinates per test, followed by fixed-degree integer arithmetic with precision depending on the data. The replay uses a precomputed Gram bank to simulate these operations. The full reference and both policy replays are verification work. No wall-time or memory saving follows from these counts. Producing an actual centered update generally still needs all rows. A conventional update using only the full winners can reuse their gradients if retained.

## Replay

From the repository root with Python 3.11 and assertions enabled. The two input lists pin the logic and source panels. The simulation uses exact integer units for the archived component Grams. The report also compares all reference sets and readout membership costs against the earlier scan and all 128 overlapping verdicts and hits against the [gate study](../gate/README.md).

~~~sh
set -eo pipefail
x=artifacts/tc-followup
d="$x/ordered-direction"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
~~~

The live question is whether a reader can certify the update without first determining the winner set, and how much of either saving survives on an executable backward schedule.
