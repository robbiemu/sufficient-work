# Independent review of one-call prefix prefetch

**Reproduced the post hoc byte comparison.** On six separate SmolLM3 histories at layer 17, KV group 0, the predictor staged 2,714,898,176 B. Of those, 2,689,376,768 B met demand and **25,521,408 B increased K/V traffic**. Calls with a wholly untouched sealed region fell from 873 to 777 out of 2,304. The three nested windows form one separate trajectory. There, calls with a whole region skipped fell from 457 to 420 out of 1,152. [Input revisions and results](receipt.json) · [Ledger](check.py) · [Gathers on the issuing path](observed.json)

## How much overlap is unavoidable?

Suppose the preceding call had $N$ sealed first-prefix lines and demanded $A$ of them. The current call requests $B$ of the old lines and may also need newly sealed lines. The number of unused predictions lies between $\max(0,A-B)$ and $\min(A,N-B)$. A uniformly random subset of $A$ old lines has mean waste $A(N-B)/N$ by symmetry. Each window starts empty. I summed exact expectations before rounding to bytes. This comparison holds demand fixed and omits the cost of sampling the hypothetical subsets.

| History | Staged B | Minimum unused B | Measured unused B | Uniform mean B | Maximum unused B |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 195,953,536 | 100,608 | 117,248 | 151,507 | 153,600 |
| PG-19 32K | 396,267,264 | 457,856 | 531,712 | 630,091 | 641,536 |
| PG-19 64K | 770,021,376 | 8,844,160 | 11,643,392 | 25,685,175 | 28,317,696 |
| RULER 16K | 196,002,816 | 49,664 | 56,448 | 68,537 | 69,248 |
| RULER 32K | 396,784,256 | 12,160 | 44,800 | 71,511 | 73,472 |
| RULER 64K | 759,868,928 | 9,780,480 | 13,127,808 | 33,728,281 | 38,755,840 |
| Six separate | 2,714,898,176 | 19,244,928 | 25,521,408 | 60,335,102 | 68,011,392 |
| Nested 16K | 196,050,048 | 25,600 | 39,168 | 49,594 | 50,048 |
| Nested 32K | 395,769,984 | 403,840 | 629,120 | 962,699 | 1,043,840 |
| Nested 64K | 744,727,296 | 11,511,296 | 16,646,400 | 46,889,743 | 53,418,880 |
| Nested total | 1,336,547,328 | 11,940,736 | 17,314,688 | 47,902,037 | 54,512,768 |

On the six separate histories even the least favorable alignment would reuse 97.49% of staged bytes. The previous demand achieved 99.06% against a uniform expectation of 97.78%. The gain was 1.28 percentage points, or approximately 34,813,694 B less waste than uniform prefetch. Waiting for demand still had the lowest traffic.

## Causal and physical checks

[The predictor](../../prefetch.py) copies exactly the lines of first-prefix data demanded by the just-finished call, before the next append, query or draw. No transfer crosses a known 384-call horizon. [The writer](../../dyadic_index.py) appends full 128-row pages and leaves the earlier first-prefix payload in place throughout each window. No claim extends to page repacking. The [inner buffer](../../bounds.py) exposes only requested lines to the [controller](../../issue.py).

Let $S$ be the previous demand set and $D$ the current one. The target pays 128 bytes per line in their union. Relative to the original K/V bill this adds exactly 128 bytes for each line of $S$ outside $D$. Charging at launch instead prices current misses and one new copy of $D$ unless this is the final call. Totals agreed within every window. For PG-19 64K, nearest-rank p95 was 3,746,688 B by target and 3,809,536 B by launch. Both omit the common 128 B norm.

Each line maps four rows to one aligned width-4 or width-8 region. A region with no first-prefix transfer also has no second-prefix transfer. On sparse runs its sealed native rows remain unread except for the sink in region zero. I excluded that region and counted zero whole skips on dense exits. Prefix demand on an unsuccessful sparse attempt still counts, even if the final output comes from a dense scan.

I decoded the [3,456 line masks](../../evidence/prefetch/) into sets, hashed each ascending list of little-endian uint64 addresses and matched the [paired code_1_lines digest](../../evidence/source/). I checked all six demand-address hashes and the attempt hashes against those paired records. The output hashes, eager bit counts and issue decisions matched the [original walks](../../evidence/walk/). At 26 detailed checkpoints I also hashed the original FP32 payloads and attempt records. All 14 dense exits had complete K and V address ranges. The comparison includes sunk work. Including the published fused writer bills and norm lines brings the six histories to 5,231,167,872 B against 5,630,261,120 B for matched split. These totals omit random-source charges. The predictor used eager bits. The [deferred source](../../deferred.md) charge is a paired sensitivity.

## Boundary checks and reproduction

[The CPU instrumentation](observe.py) traced 11 distinct backing lines over a seal with repeated requests. Ten reached the demand buffer. In a separate three-call example, a grid-range exit at 4,160 rows consumed no prefixes but paid all 657 staged lines (84,096 B) and both dense reads. The next call started empty. All three logs and output byte sequences matched the ordinary reader. The standard-library fixture also enumerates all 496 two-line choices from 32 old lines with one old demand and one new demand, obtaining 248 B mean waste.

From the repository root use the [pinned CPU environment](../../reproduce.md). Only the second check needs NumPy. Set `P` to the reader directory, `Y` to the interpreter and `OUT` to writable scratch.

~~~sh
rtk proxy timeout -k 5 90 python3 -B "$P/review/prefetch/check.py" > "$OUT/prefetch-check.json"
rtk proxy timeout -k 5 10 cmp "$OUT/prefetch-check.json" "$P/review/prefetch/receipt.json"
rtk proxy timeout -k 5 50 env PYTHONPATH="$P" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$Y" -BP "$P/review/prefetch/observe.py" > "$OUT/prefetch-gathers.json"
rtk proxy timeout -k 5 10 cmp "$OUT/prefetch-gathers.json" "$P/review/prefetch/observed.json"
~~~

This audit covers the deposited traffic and synthetic gathers. Raw capture replay, staging memory, cross-call retention, service time and [ordinary missed mass](../../ordinary.md) lie outside its scope.
