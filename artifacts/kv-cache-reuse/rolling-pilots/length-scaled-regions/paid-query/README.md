# Paid attention queries on a growing BF16 cache

**[K](../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) has a constructive upper bound in the stated access model.** For finite BF16 vectors of width 128, a checked append-only index returns FP32 attention with worst-case sublinear paid query work and at most **3.6% of original attention-weighted value RMS** in Euclidean error. The guarantee holds for every head simultaneously on the same current inputs. There is no query failure event. The theorem is asymptotic and the construction has enormous dimension-dependent constants.

Fixed BF16 precision already permits a simpler asymptotic answer: keep an exact count and signed value sum for every distinct key, then scan those aggregates. The key alphabet has a fixed ceiling. There are also direct fixed-dimensional attention predecessors using weighted halfspace aggregates, and a simple zero guard converts sufficiently fine additive accuracy into this RMS and FP32 target. The deposit supplies explicit, checked bit and access accounting; it does not establish a first qualitative sublinear upper bound. The native controls below do not establish useful geometric pruning at measured lengths. [Prior work and the additive-to-RMS conversion](related-work.md) · [Dictionary control](dictionary.md) · [Growing key precision](precision.md)

The [complete precision extension](precision.md) permits arbitrary integer keys and queries on the fixed lattice while retaining BF16 values. It pays for the growing key-width header and maximum search. Query work is \(O(n^{1-1/500000}\operatorname{poly}(b+\log(n+1)))\), becoming \(o(n)\) uniformly under any fixed polylogarithmic precision schedule. The [fresh review](review/revision/precision.md) checks the complete output guarantee and its trusted-prefix premise.

This round has two distinct results.

| | Deterministic index | Native shared marks |
| --- | --- | --- |
| What the writer publishes | Exact counts and signed value sums over a checked partition of key space | Projected bounds, packed strings and an optional lossless short-prefix stream |
| What limits the error | Score-bin width, a tiny omitted tail and rounding to the actual FP32 words | Paid reference and preassigned thresholds with an output check and dense recovery |
| Query guarantee | At most 3.6% RMS, deterministic | At most 5% RMS with at most 5% failure per four-head call under fresh independent bits |
| Growth | Worst-case \(O(n^{1-1/500000}\operatorname{polylog}(n+1))\) for every supported input | Expected \(O(\sqrt n\operatorname{polylog}(n+1))\) under the [paid ratio and publication hypotheses](../dyadic/proof.md) |
| At 64K | Both native interiors paid for all rows and additional metadata | Skipped whole sealed regions at both PG-19 interiors and beat matched split |

[Paper (PDF)](../../../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) · [Proof](proof.md) · [What the index buys](index.md) · [Independent criterion review](review/criterion/README.md) · [Practical experiment](short.md) · [Reproduce](reproduce.md)

## Why the index changes the question

A reader can account for an unopened page by buying a sufficient statistic. The [range tree](range_tree.py) gets an exact count and a signed sum of original values on one side of a dot-product threshold. The [head](bucket.py) finds its own maximum and differences successive replies. It can weight an entire score bin without reading the individual rows. Every neglected term is included in the deterministic error inequality. A checker can reproduce the result on the same checked publication.

At one varying key coordinate the four-head synthetic reader bought 354,944 B versus 2,097,152 B for a raw scan. That fixture has only 128 distinct keys among 4,096 rows; the [dictionary controls](dictionary.md) separate repeated-key aggregation and exact encoding from geometric traversal. At the two original 64K interiors the same binning with raw leaves cost 192,640 and 193,024 B **more** than raw dense. The packed example and the [full charge model](index.md#what-the-reference-actually-pays) show why a worst-case asymptotic upper bound and a practical byte win require different evidence.

## What changed at measured lengths

The [previous reader](../dyadic/README.md) lost every 16K p95 comparison. The short path now buys the whole first string stream and omits phase and node loads. A reversible layout saves another 55,296–56,064 B per query after paying for its directory. The longer path still uses paid regional proposals and deferred random bits. On the **primary** 16K windows the source-inclusive p95 comparison becomes

| History | Reader, B | Matched split, B | Saved, B |
| --- | ---: | ---: | ---: |
| PG-19 | 1,613,056 | 1,675,904 | 62,848 |
| RULER | 1,689,088 | 1,761,920 | 72,832 |
| Nested | 1,779,840 | 1,854,720 | 74,880 |

All nine measured windows beat the specified, uncompressed split implementation at p95. Counting the fused writers, original index, new companion, norm lines, random sources, and all dense exits, the six separate histories save **391,342,848 B** across 2,304 calls. The separately carried nested trajectory saves **187,596,928 B** across 1,152 calls. These are backing-line counts with query-local staging. Most of the 16K p95 margin comes from the new lossless layout; the [equally packed split control](split-packing.md) now has a generated four-arm replay and an authenticated native driver. Its native comparison remains unmeasured until the original capture archives are available. The existing native totals are comparisons with the original split layout. The policy was developed on the original trials. [Two additional seed schedules](short.md#two-more-schedules) test sensitivity on the same 16K inputs. They stay outside the primary totals.

The deterministic index does not recover a shared sample. Its result leaves [Li's specific missed-hit question](https://arxiv.org/html/2610.24991v1#A1.SS9) separate. The measured short path does not skip whole regions before first strings. Neither branch certifies small [ordinary missed mass](../dyadic/ordinary.md) from its output bound or establishes a serving-speed advantage.

## First check

From the repository root, without numerical dependencies or model archives, run

~~~sh
python3 -B artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/verify.py --report-only
~~~

The [reproduction guide](reproduce.md) covers numerical checks, native inputs and full replays. The [paper build](paper-note.md) gives the draft's checksums. The work is a research submission for maintainer consideration. The map's editorial status is independent of the proof reviews. The [review of the corrected proof](review/criterion/README.md#a-correction-and-its-regression) identifies the prior revision checked in the [geometry](review/geometry/README.md) and [FP32](review/numerics/README.md) audits. The [tree](review/tree/README.md), [short controller](review/short/README.md) and [companion](review/layout/README.md) have separate replay checks.

The [review-response checks](review/revision/README.md) record the three fresh audits and the new fixtures. The [result record](../../../../../records/408e11ab-7f49-4e41-9231-f887385228c1.md) and [independent review record](../../../../../records/0cddda7c-274d-41d4-9746-732bcf8ac9ed.md) preserve their scope and revisions.
