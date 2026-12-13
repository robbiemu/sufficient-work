# Charging one call of lookahead

Copying the preceding call’s first-prefix lines before the next query wasted **25,521,408 B** on the six separate histories and **17,314,688 B** on the nested trajectory. P95 K/V stayed below matched split at 32K and 64K and above it at 16K. Launching reads earlier always increased or preserved total traffic under cold staging. The experiment cannot establish a latency benefit.

The [lookahead idea](https://arxiv.org/html/2612.07395v1#S3.SS3) motivated a post hoc control on the [same paid reader](README.md). This tests a simple adjacent-demand prediction. It has no learned predictor, asynchronous kernel, device overlap or measured timing.

## What happens before the next query

For each measured 384-call window the first query starts cold. After each query except the last, issue new backing reads for every first-prefix line **demanded** by that query. This duplicates those transfers even though the previous query just staged them. The next query may use them without another backing read. It has no access to their row strings until the original controller requests an address. A speculatively fetched line that goes unused cannot trigger another prefetch by itself. No lookahead crosses the known window end or a text gap.

[Staging](prefetch.py) copies the bytes from the old store before the next append, query or mark draw. Page width stays 128 throughout each measured window. On a seal the writer only appends new strings, so an old line remains valid. A policy crossing a page rebuild would need invalidation and would still owe the wasted transfers. New lines are always fetched on demand. The reader retains its ordinary physical line buffers for the second prefix and original K and V.

Write \(D_t\) for the first-prefix lines demanded on call \(t\). The prediction \(P_t\) is \(D_{t-1}\), or empty at the start. Let \(C_t\) be the original joint K/V bill. When charged to the target call,

\[
 C_t^{\rm target} = C_t + 128|P_t\setminus D_t| .
\]

When charged to the call launching each transfer,

\[
 C_t^{\rm launch}=C_t-128|P_t\cap D_t|+128|P_{t+1}| ,
\]

where \(P_{t+1}\) is empty at the last call. Summation gives the same total on every window. Nearest-rank p95 need not agree. For example, if \(D_0=\{0,1\}\) and \(D_1=\{1,2\}\), the two first-prefix charges are 256 and 384 B by target, 512 and 128 B by launch. Both pay for the unused second copy of line zero. The actual control fetches into additional workspace. It charges each speculative payload but excludes local buffer copies and address lookup from backing traffic.

## Measured effect

The table reports unused bytes over each full window, followed by p95 joint K/V by target, by launch and for matched split. Wins use target attribution. Any skip counts sparse calls retaining at least one fully untouched region after all speculative transfers. The identical 128 B norm is excluded on both sides. Dense exits are included.

| Window | Unused total | By target | By launch | Split | Wins | Any skip |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 117,248 | 1,716,608 | 1,716,608 | 1,675,904 | 310 | 21 |
| PG-19 32K | 531,712 | 2,271,488 | 2,305,152 | 2,545,920 | 380 | 16 |
| PG-19 64K | 11,643,392 | 3,746,688 | 3,809,536 | 4,069,888 | 383 | 343 |
| RULER 16K | 56,448 | 1,791,616 | 1,791,616 | 1,761,920 | 304 | 17 |
| RULER 32K | 44,800 | 2,271,488 | 2,301,952 | 2,531,584 | 382 | 5 |
| RULER 64K | 13,127,808 | 3,465,984 | 3,500,032 | 3,830,272 | 382 | 375 |
| Nested 16K | 39,168 | 1,881,856 | 1,922,176 | 1,854,720 | 248 | 11 |
| Nested 32K | 629,120 | 2,136,448 | 2,147,712 | 2,384,640 | 383 | 27 |
| Nested 64K | 16,646,400 | 3,436,160 | 3,473,408 | 3,722,496 | 384 | 382 |

Target attribution preserved all 2,141 and 1,015 original joint wins. Launch attribution left 2,133 and 1,011 wins. Counting every touched line reduced whole-region skips from 214,865 to 131,231 on the separate histories and 174,405 to 115,706 on the nested trajectory. The greatest per-query waste was 420,096 B and 300,800 B respectively. At peak, the prefetched payload alone was 2,088,960 B and 2,088,576 B. These are additional staging requirements before the next call. No inference about peak device memory follows.

## How much overlap is inevitable?

Prior demand already covers much of the pool. Let \(N\) be the number of old sealed first-prefix lines, \(A=|P_t|\), and \(B\) the number of currently demanded lines **in that old pool**. At the same prediction size the number of unused transfers lies between \(\max(0,A-B)\) and \(\min(A,N-B)\). For a uniform size-\(A\) subset of the old pool, each demanded old line is selected with probability \(A/N\), so expected unused bytes equal \(128A(1-B/N)\). This diagnostic grants the same prediction count, including its correlation with the previous call. It is computed with exact rational arithmetic and rounded to whole bytes only after summation.

| Panel | Predicted B | Minimum waste | Actual waste | Uniform expectation | Maximum waste |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six separate | 2,714,898,176 | 19,244,928 | 25,521,408 | 60,335,102 | 68,011,392 |
| Nested | 1,336,547,328 | 11,940,736 | 17,314,688 | 47,902,037 | 54,512,768 |

On the six histories the actual useful fraction was 99.06%, but even the least favorable placement would have used 97.49% at these counts. On the nested trajectory the two numbers were 98.70% and 95.92%. Prior demand predicts more overlap than the uniform comparator. A high useful fraction alone would have been weak evidence.

The [auditor](aggregate_prefetch.py) unpacks each first-prefix mask, reconstructs the ordered little-endian 64-bit IDs and checks the original [paired line digest](evidence/source/summary.json). It joins the complete stage, address and output hashes with the frozen call, then recomputes both bills and whole skips. Both prefix streams are aligned within each four- or eight-row region. Region zero is already touched by the original sink. Dense exits leave zero whole skips.

Keeping both writers, norms and all dense recoveries, the fused savings become 399,093,248 B and 193,765,760 B. The run uses the original eager draw schedule. Charging that source only to this reader makes both totals lose. Adding the separately paired deferred-source bill to the same physical ledger would leave 266,055,424 B and 120,478,336 B of savings. This last combination is an arithmetic sensitivity. The experiment does not run a combined prefetch and deferred-source kernel.

[Per-call evidence](evidence/prefetch/summary.json) · [Independent review and boundary examples](review/prefetch/review.md) · [Commands](reproduce.md#complete-walks-and-separate-diagnostics)
