# T evidence for repeated validation requests

**After one preprocessing pass, at most seven exact affine scores determine all 64 strict decisions for any mixture on the line.** This saves at least 57 of 64 exact evaluations every time a prepared bank is used. All 104 predeclared paths had the required form. The seven probes concern a new request after acquisition of a fixed bank. Acquiring the gradients for the first time remains a separate cost.

[Settlement criterion](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) · [Mathematical statement](../t/theory/cut-order.md) · [Lean challenge and proofs](../t/cutorder/README.md) · [Lean review](../reviews/cut-lean/review.md) · [Measurement review](../reviews/cut-data/review.md)

## The check before use

Freeze the model, candidates, loss definitions, validation endpoints, metric and priority. For each candidate the required bit must have the form $[a_i+b_i t>0]$. For a fixed metric, a candidate gradient paired with the gradient of a weighted sum of two validation losses has this form after subtracting any fixed cutoff. Positive normalizers preserve the zero-cut decision. A production example is changing the weight of one constituency against a fixed validation average between updates of the model. Verify the affine contract and acquire the endpoint features before indexing.

Complement the decreasing rows, arrange all switches by their crossing time with the decreasing ones first at a shared root, and account for constant bits at the ends. The resulting outcomes form a prefix. An exact comparison at its middle eliminates half the possible prefix lengths. Undo the complements and put the bits back in candidate order. For $n$ rows there are at most $n+1$ possible prefix lengths and the sequential cap is $\lceil\log_2(n+1)\rceil$. Preparation takes a scan and a sort. At 64 rows the simple ID and orientation fields take $64(6+1)=448$ bits. Charge inspection of requested rows and output materialization as well. A sound interval method can supply each comparison, with exact fallback on an ambiguous reply. The interval theorem alone supplies no floating-point error bound.

For $1-2t,2t-1,0$ at $t=1/2$, **all three raw decisions are false**. The decreasing switch has just changed, the increasing one has yet to change. Reversing the switch priority can destroy the prefix on the tie. As a different boundary, testing a nonzero cosine threshold can give two crossings in one row. For candidate $(1,0)$ and validation $(1,4t-2)$ the cosine exceeds $3/4$ at the center and fails at both ends. The one-switch proof does not cover it. A changed checkpoint likewise requires new evidence.

[The code proof](../t/cutorder/CutOrder/Proof.lean) checks the sequential upper bound and recovery from correct replies on the visited path. [The separate proof](../t/theory/cut-order.md) gives a matching worst-case lower bound for finite-bit summaries on unrestricted real inputs, including a round tradeoff. In one parallel round the worst-case cap is all $n$. The lower bound leaves room for storing every transition on a finite numerical alphabet, which the experiment exploits.

## Measured decisions

The [index plan](../plans/cut-order.md) used the four rays from a uniform mixture toward one of four queries on each of the 26 final subjects. The comparison is strict positivity of the saved full-model score, using [exact combinations of the stored coefficients](../t/theory/query-paths.md). Compare the direct rule, one transition check per row, endpoint certificates with exact scoring on uncertain rows, sorted probes, and an explicit numerical threshold and output-mask cache. Every implementation returned the whole bitset by ID.

All five agree over **31,440 distinct path/parameter pairs**, including 26,728 grid requests, every crossing and intervening cells. Six interior crossing locations have multiple rows, up to 19. On subject 12 ray 1 only ID 26 changes, going from positive to false at $2039436215560443/16563537567119971$. The grid alone would miss every exact zero.

| Strategy | Exact source rows on one grid pass | Setup plus one query, ms | Setup plus 257 queries, ms | Estimated break-even count |
|---|---:|---:|---:|---:|
| Direct | 1,710,592 | 1.756 | 329.882 | — |
| Per-row transitions | 0 | 13.768 | 293.344 | 65 |
| Endpoint test and fallback | 617,314 | 7.383 | 123.318 | 9 |
| Sorted probes | 160,540 | 81.057 | 237.285 | 120 |
| Numerical thresholds with masks | 0 | 21.296 | 51.404 | 19 |

Times sum three rotated rounds of the 104 paths per method, each starting with setup. The single call at one half precedes each grid and is excluded from that grid total. Direct won **every** single-use comparison. Break-even assumes subsequent requests have the measured pooled grid cost. The common conversion to affine banks took 3.444 ms once. Reading files and cross-method digests are outside the method clocks. See [timings](path-time.json) and [independent reconstruction](../reviews/cut-data/review.md).

Sorted search saved 1,550,052 source evaluations on the grid. Sorted metadata used 46,592 logical bits plus 6,656 cached orientation bits across all paths. The endpoint index used 21,068 bits. The numerical cache used 160,384 mask bits and 269,319 threshold bits and made 117,494 online threshold comparisons. Zero exact source probes still requires paid cache access and arithmetic. These figures exclude framing, Python object overhead and the common source table.

The underlying full-gradient and four-query work cost thousands of seconds and required [retention of the paid factors](four.md). A direct scorer can reuse the exact same acquired features. The savings in this comparison are conditional on repeated requests in that regime. They certify cutoff decisions under T. The [ranking and direction study](selection.md) addresses different observables and risk guarantees.
