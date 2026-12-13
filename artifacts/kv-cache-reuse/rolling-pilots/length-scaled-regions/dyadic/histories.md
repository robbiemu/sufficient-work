# What the full walks measure

Each query row summarizes one decode window. The six published histories each have 384 queries. Their prompts and cache states differ by nominal length. The nested trajectory carries its writer through 1,152 measured queries and every intervening append. A dense exit retains every purchased line. We use nearest-rank p95 within each history, including exits, without adding separate component percentiles.

## Protocol

The [original capture protocol](../../../rolling-generalization/capture/README.md) fixes SmolLM3-3B revision `a07cc9a04f16550a088caea529712d1d335b0ac1`. Query position \(p\) consumes rows zero through \(p\) inclusive. The visible count at offset \(i\) is \(N-447+i\). At 16K, 32K and 64K, respectively, PG-19 uses books 45313, 55871 and 37702. RULER uses seeds 191, 192 and 193. The RULER retrieval question lies beyond each prefix. These are continuation traces.

The primary evaluation walks all 384 positions, including the cold start and every seal. The [reader](issue.py) consumes the frozen layer-17 group-0 operands. It never generates the next query. Its own seeded entropy tape is shared across the four heads and their stopping levels. Tape choices are paired by absolute position across histories. One bank and policy apply throughout. The nearest published phase by absolute position wins, with ties resolved in favor of the earlier phase. The fixed 16K policy uses width 4. The 32K and 64K policies use width 8 by the same layout formula.

The [nested CUDA control](evidence/nested.json) uses one in-range PG-19 trajectory. Its 16K, 32K and 64K windows end at 16,320, 32,704 and 65,472 visible rows. It preserves all previous K and V words and all generated IDs. The input text between windows extends the state but generates no additional measured query bill. The nested 32K segment shares source text with a separate PG-19 history. Treat these as correlated observations.

## What enters the bill

* The K bill includes the phase bank slice, descriptor, rails, balls, nodes, all rounded-up prefix lines and native K. Each V row costs 256 B. Staging retains lines without eviction within one query. A fresh query starts with empty staging.
* The matched split control uses the original physical split layout with a charged directory and an incremental writer. It receives the exact same retained set, origins, threshold grid and completed marks. The full tape and score verification are observers. Main K/V omits the same 128 B norm line in each query. Lifecycle includes it and the norm read/write at seals.
* The source comparisons distinguish K/V alone, a one-sided line charge for the original source and the same charge for the [deferred schedule](deferred.md). In the latter two comparisons the split reader gets marks for free. A source line costs 128 B and is rounded per call. These columns are sensitivity calculations. The work proof independently charges random-bit generation.
* The panels use the [published 65,280 B bank](calibration.json). The offline calibration operand slice contains 20,811,776 B of BF16 K and Q. It is a one-time fit with its own linear algebra and model preparation. If validating the entire bank once per history, add 65,280 B to candidate cold reads. On each individual query the descriptor, 33,024 B common bank and 2,688 B selected phase are charged. At each seal the writer reads the common bank and all four deployed phases, or all twelve for the nested writer. Their initial serialization is charged.
* The fused writer receives arriving raw rows directly. The separate implementation keeps the native store plus both strings and the index. Split directly encodes cold sealed K, stores the remaining raw suffix, appends subsequent native rows and charges the split directories and codec. Both store raw V. The unfused sensitivity adds one reread each of K and V for every newly sealed row. Cold temporary input is provided to both under this convention.
* The line model excludes workspace, CPU cache hierarchy and authentication. At 64K offset 255, the proposal IDs, mark words, unpacked first codes and four first caps alone require \(56{,}357(8+8+128+32)=9{,}918{,}832\) B in this reference implementation. This excludes staged payloads and other state. The backing-line comparisons are not peak-memory or runtime measurements.

## Query traffic

The six separate histories saved **454,980,864 B** in joint K/V over all calls. The nested trajectory saved **234,859,264 B** and tied on three calls. At 16K the candidate won most calls but lost p95 in every window. At 32K and 64K it lowered p95 throughout. This distinction survives keeping every exit in the tail.

The first three numerical columns are p95 bytes. Wins count strict paired joint savings. Any skip counts sparse calls with at least one sealed region for which the query bought neither a row prefix nor an original key. These are original-reader results. The [prefetch control](lookahead.md) changes physical transfers.

| Window | K | K + V | Split K + V | Wins | Dense | Any skip |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 1,480,064 | 1,716,608 | 1,675,904 | 310 | 1 | 46 |
| PG-19 32K | 2,082,432 | 2,271,488 | 2,545,920 | 380 | 2 | 38 |
| PG-19 64K | 3,537,920 | 3,734,272 | 4,069,888 | 383 | 1 | 364 |
| RULER 16K | 1,542,400 | 1,791,616 | 1,761,920 | 304 | 1 | 36 |
| RULER 32K | 2,074,368 | 2,271,488 | 2,531,584 | 382 | 2 | 10 |
| RULER 64K | 3,318,912 | 3,454,080 | 3,830,272 | 382 | 2 | 379 |
| Nested 16K | 1,585,408 | 1,881,856 | 1,854,720 | 248 | 4 | 22 |
| Nested 32K | 1,959,808 | 2,136,448 | 2,384,640 | 383 | 1 | 52 |
| Nested 64K | 3,251,072 | 3,394,944 | 3,722,496 | 384 | 0 | 383 |

There were 214,865 fully skipped regions among 12,387,264 regions on the 2,295 sparse separate calls. On the 1,147 sparse nested calls there were 174,405 among 6,197,888. The main [walk rows](evidence/walk/) count 174,406 regions there with no prefix. At nested 64K/127, region zero contains the paid sink. Of the 2,517 regions with no prefix on this one call, 2,516 were wholly skipped. The physical count removes it. On a dense exit the entire native pool is opened.

### Which savings need a whole-region skip?

Keep every decision and publication fixed and now charge every first-prefix line. This adds \(32m-B_1\) per query, where \(m\) is the sealed row count and \(B_1\) the actual first-prefix bill. The difference includes avoiding one line of a partly touched region. The [independent audit](review/walk/review.md) computes this sensitivity.

* At PG-19 64K/127 and /255 the increments are 542,208 and 191,616 B. That still leaves joint savings of 499,712 and 473,088 B. Including the original source only on the candidate leaves a 44,032 B gain at 127 and a 61,824 B loss at 255.
* The full first stream would add 69,257,344 B to the six separate walks and 55,429,760 B to the nested one. So most of the original joint advantage survives this charge. The success of this comparison alone cannot establish that skipping caused the entire saving. Reading the full first stream would itself cost linear work as the cache grows.

### Random-source sensitivity

Each cost is the p95 of whole per-call sums, in B. Both source variants charge only the candidate. The matched split column is unchanged. Wins compare each variant to split on the same call. [Paired source records](evidence/source/summary.json) · [Why a paired stream is needed](deferred.md)

| Window | Eager | Deferred | Split | Eager wins | Deferred wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 1,846,016 | 1,745,664 | 1,675,904 | 0 | 227 |
| PG-19 32K | 2,531,200 | 2,317,184 | 2,545,920 | 123 | 379 |
| PG-19 64K | 4,259,072 | 3,831,296 | 4,069,888 | 37 | 380 |
| RULER 16K | 1,918,848 | 1,820,928 | 1,761,920 | 0 | 238 |
| RULER 32K | 2,529,920 | 2,315,904 | 2,531,584 | 130 | 382 |
| RULER 64K | 3,992,448 | 3,554,048 | 3,830,272 | 55 | 382 |
| Nested 16K | 2,011,136 | 1,912,448 | 1,854,720 | 0 | 159 |
| Nested 32K | 2,400,768 | 2,183,936 | 2,384,640 | 95 | 383 |
| Nested 64K | 3,949,312 | 3,534,464 | 3,722,496 | 58 | 383 |

The eager schedule spent 5,639,992,640 bits on the separate histories and 2,822,486,656 on the nested one. The deferred schedule spent 1,063,186,560 and 585,738,496, reducing the rounded bill on every call. The independent [wire replay](review/walk/source.md) matched the full coupled stream on all 3,456 calls. This is a post hoc change in purchase order on coupled inputs. Direct reuse of a numeric seed generally changes the marks.

The eager charge reverses both separate 64K p95 wins and the nested 64K win. Including writers it leaves **losses of 280,523,392 B and 141,800,448 B** on the two panels. Deferred charging recovers every 32K and 64K p95 win and leaves **savings of 291,576,832 B and 137,793,024 B**. The 16K results remain a boundary. The two separate 16K histories lose 4,270,080 B and 1,863,936 B over their entire lifetimes under the deferred charge.

## What the writer adds

Index space is the active packed bank, descriptor, row strings, page records, balls and frontier, in B. It excludes raw K and V and the common 128 B norm. Index transfers include boundary read-modify-write operations. Writer columns are the two fused totals with initial publication, every subsequent append, every seal, raw storage and norm updates. [Ledger and geometry](aggregate.py) · [Line audit](review/walk/review.md)

| History | Index space | Index reads | Index writes | Writer | Split writer |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 1,409,920 | 175,872 | 1,410,688 | 9,943,296 | 7,603,072 |
| PG-19 32K | 2,525,568 | 175,872 | 2,526,336 | 19,447,552 | 15,116,032 |
| PG-19 64K | 5,016,960 | 175,872 | 5,017,728 | 38,716,160 | 30,182,784 |
| RULER 16K | 1,409,920 | 175,872 | 1,410,688 | 9,943,296 | 7,613,056 |
| RULER 32K | 2,525,568 | 175,872 | 2,526,336 | 19,447,552 | 15,139,200 |
| RULER 64K | 5,016,960 | 175,872 | 5,017,728 | 38,716,160 | 30,193,664 |
| Nested, full | 6,084,992 | 26,206,464 | 6,962,816 | 66,790,144 | 43,011,328 |

For each independent history, cold publication takes \(N-447\) visible rows, including \(N-512\) sealed rows. Another 383 appends give three more seals. At 16K, 32K and 64K the candidate's final raw K and V together cost 8,355,840, 16,744,448 and 33,521,664 B. The sum with the active index and norm is 9,765,888, 19,270,144 and 38,538,752 B. Split's final total at 64K is 30,082,432 B on PG-19 and 30,093,312 B on RULER. Lower traffic here comes with greater storage.

The [nested writer](evidence/walk/nested-0-1152.json) begins with 15,937 visible rows and receives 49,535 more. It makes 388 publications including the initial one. At 16,384 sealed rows it merges adjacent four-row nodes, reading 780,288 B of previously published records across twelve phases. It never rebuilds old raw pages on this trajectory. At 65,472 visible rows, 65,408 are sealed. The active total is 39,606,784 B versus 30,063,872 B for split. Counting the implementation's unused dyadic capacity raises the former to 41,183,744 B.

### Cold construction and later work

Both writers store each new K and V after cold construction at 512 B per row. That common charge appears once in the middle column below. For either writer, add its cold bill, the raw appends and its subsequent seal transfers to recover its fused total above. Cold construction includes the initial index, raw state and first norm. The later columns include the norm updates, directory traffic or dyadic merge work. [Per-publication reconstruction](publications.py) · [All twelve nested receipts](evidence/nested-details.json.gz)

| History | Cold | Cold split | Raw appends | Later seals | Later split seals |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 9,581,312 | 7,326,976 | 196,096 | 165,888 | 80,000 |
| PG-19 32K | 19,088,640 | 14,839,552 | 196,096 | 162,816 | 80,384 |
| PG-19 64K | 38,357,248 | 29,907,328 | 196,096 | 162,816 | 79,360 |
| RULER 16K | 9,581,312 | 7,337,216 | 196,096 | 165,888 | 79,744 |
| RULER 32K | 19,088,640 | 14,864,768 | 196,096 | 162,816 | 78,336 |
| RULER 64K | 38,357,248 | 29,917,824 | 196,096 | 162,816 | 79,744 |
| Nested, full | 10,132,224 | 7,321,856 | 25,361,920 | 31,296,000 | 10,327,552 |

### Full lifecycle

Total bytes include the writers above, the query norm on every call, the full paid discovery and every fallback. The two source columns add the individually padded source bills to that total. Six separate sums six builds and 2,304 queries. The nested row charges the same carried writer once over 1,152 queries. [Lifetime receipts](evidence/walk/summary.json) · [Source totals](evidence/source/summary.json)

| History | K/V | + eager | + deferred | Split |
| --- | ---: | ---: | ---: | ---: |
| PG-19 16K | 507,128,448 | 556,582,400 | 516,092,032 | 511,821,952 |
| PG-19 32K | 773,658,240 | 873,876,608 | 789,634,176 | 854,248,064 |
| PG-19 64K | 1,332,402,560 | 1,535,729,152 | 1,373,491,456 | 1,452,225,664 |
| RULER 16K | 518,444,672 | 567,883,520 | 527,445,888 | 525,581,952 |
| RULER 32K | 799,423,104 | 899,299,968 | 815,022,336 | 879,898,368 |
| RULER 64K | 1,274,589,440 | 1,477,412,864 | 1,316,998,400 | 1,406,485,120 |
| Six separate | 5,205,646,464 | 5,910,784,512 | 5,338,684,288 | 5,630,261,120 |
| Nested, full | 2,547,949,312 | 2,900,830,208 | 2,621,236,736 | 2,759,029,760 |

Fused savings without the source are **424,614,656 B** across the six histories and **211,080,448 B** on the carried trajectory. Rereading both K and V once at each seal gives the unfused totals 5,322,693,760 versus 5,747,308,416 B and 2,581,438,208 versus 2,792,518,656 B, respectively. This increment is identical on both sides. A simple read of every raw K and V plus writing raw state once costs 44,913,000,448 and 22,431,399,936 B in the two panels. This last number is a payload reference without a timing or numerical-kernel comparison.

All 14 [dense exits](evidence/dense-words.json) were grid exhaustion. Including their unsuccessful sparse attempts and norms, the nine separate exits consumed 201,905,280 B versus split's 161,014,400 B. The five nested exits consumed 55,828,480 B versus 44,101,248 B. A single dense recovery could lose 7,329,408 B on joint K/V. No exit is dropped from a percentile or total.

### Actual vectors

The full-population checks covered 26,047 and 13,121 reached head-level tests, including checks before fallback. They checked 1,179,648 and 589,824 final FP32 words. The largest reported upper bounds on the observed errors were 1.314% and 1.047% of the corresponding original weighted value RMS, rounded up. Each measured guard was at most 5%. These observed errors use the original inputs after the call. The [call-wide probability statement](proof.md) concerns the actual issuing rule with fresh independent bits. It does not follow from counting successes.

## Ordinary unopened mass

No sparse call initially certified 2.5%. The population check found a missed fraction at most 2.5% on 520 separate and 119 nested sparse calls. The largest observed bounds reached 9.366% and 8.217%, respectively. The cheap initial upper bounds alone could approach one. The [additional K3 purchases](ordinary.md) are kept off the query and lifecycle tables above.

K3 K is the cumulative p95 key charge after the optional pass. The next column adds norm and eager source lines to each call before taking p95. Cheaper compares that inclusive charge to a full native K scan on the same call. Any skip counts complete physical skips **after** refinement. [K3 ledgers](evidence/mass/summary.json) · [Independent audit](review/mass/review.md)

| Window | K3 K | + norm and eager | Full K | Cheaper | Any skip |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 2,265,472 | 2,392,832 | 4,173,056 | 383 | 2 |
| PG-19 32K | 3,621,760 | 3,886,592 | 8,367,360 | 382 | 1 |
| PG-19 64K | 6,126,720 | 6,657,024 | 16,755,968 | 383 | 108 |
| RULER 16K | 2,387,456 | 2,516,864 | 4,173,056 | 383 | 0 |
| RULER 32K | 3,423,104 | 3,682,048 | 8,367,360 | 382 | 0 |
| RULER 64K | 5,738,752 | 6,267,648 | 16,755,968 | 382 | 195 |
| Nested 16K | 2,379,136 | 2,506,496 | 4,173,056 | 380 | 0 |
| Nested 32K | 3,343,104 | 3,601,792 | 8,367,360 | 383 | 2 |
| Nested 64K | 5,302,528 | 5,840,896 | 16,755,968 | 384 | 272 |

Each of the 3,442 sparse calls needed additional work and completed below a full key scan even with the norm and source. The 14 primary dense exits already bought every original key and cost more than the raw scan. The extra K purchases sum to 2,738,242,688 B on the six separate histories and 1,306,531,840 B on the nested trajectory. They change no V purchase, output or writer state. The maximum final mass caps were 2.495% on each panel, rounded up. Only 306 and 274 calls retained a whole skip.

## Checks and boundaries

[The main aggregator](aggregate.py) verifies chronology, full line identities at detailed checkpoints, bound ordering, all head-level counts, fallback accounting, metadata geometry and lifecycle. [The full walks](evidence/walk/) retain per-call line totals, addresses and masks by digest, output and complete-tape hashes, reasons, stops, errors and ordinary missed mass. The comparator maintains the same V union on every measured call.

The [wide integer regression](evidence/accumulator.json) matters at RULER 32K/354 and nested 64K/201. The earlier observer could not prove signed dot safety with a single maximum for each array. The corrected observer rejects the signed-minimum endpoint before absolute values and uses a columnwise triangle bound. The [independent check](review/reader/observer.md) recomputed both exceptions. The [dense check](check_fallbacks.py) verifies every actual dense output via integer accumulators and rational nearest-word decisions. All numerical replays require assertions enabled.

[Independent walk audit](review/walk/review.md) · [K3 interpretation](ordinary.md) · [Replay commands](reproduce.md)
