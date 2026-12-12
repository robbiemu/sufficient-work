# Independent check of deferred bit purchases

I reconstructed all 125,230,893 proposal streams across 3,456 calls using the eager mark tape and the two published row caps. This is a post hoc check of [the paired policy](../../deferred.md). The [wire digests](lanes.json) were calculated without reading any of the recorded deferred traces. All 3,456 source lengths, SHA-256 wire digests, proposal counts, address hashes, output hashes and resulting prices agreed with the [deposit](../../evidence/source/summary.json).

A partial draw buys only the first eight conditional bits. A full draw extends to the eager word. In each case the reader purchases blocks of 64 bits. The traffic sensitivity rounds up again, once per call, to 128 B lines. Split has a free mark tape. The first two byte columns total those source lines only. P95 compares K/V plus deferred source against matched split K/V, both excluding the common norm. Wins count strict per-query savings. The last column subtracts the entire deferred lifecycle from split including norms, cold and subsequent publications, and every fallback.

| History | Partial | Full | Eager source B | Deferred source B | Deferred p95 B | Split p95 B | Wins | Fused saving B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 5,779,017 | 353,951 | 49,453,952 | 8,963,584 | 1,745,664 | 1,675,904 | 227 | -4,270,080 |
| PG-19 32K | 12,022,547 | 366,320 | 100,218,368 | 15,975,936 | 2,317,184 | 2,545,920 | 379 | 64,613,888 |
| PG-19 64K | 23,153,881 | 534,840 | 203,326,592 | 41,088,896 | 3,831,296 | 4,069,888 | 380 | 78,734,208 |
| RULER 16K | 5,771,330 | 365,353 | 49,438,848 | 9,001,216 | 1,820,928 | 1,761,920 | 238 | -1,863,936 |
| RULER 32K | 12,027,934 | 397,513 | 99,876,864 | 15,599,232 | 2,315,904 | 2,531,584 | 382 | 64,876,032 |
| RULER 64K | 22,893,218 | 391,341 | 202,823,424 | 42,408,960 | 3,554,048 | 3,830,272 | 382 | 89,486,720 |
| Six separate | 81,647,927 | 2,409,318 | 705,138,048 | 133,037,824 | 3,569,536 | 3,788,032 | 1,988 | 291,576,832 |
| Carried | 39,902,559 | 1,271,089 | 352,880,896 | 73,287,424 | 3,374,336 | 3,599,104 | 925 | 137,793,024 |

## Independent construction

[The replay](native.py) consumes the same 64-bit blocks as the eager generator, recording the actual gap draws and the exact conditional digits for each sampled address. For each reached level it concatenates the gap bytes and the first byte of each fresh conditional draw. The first byte gives a dyadic subinterval of the original band. I divided the integer endpoints directly by their denominator to obtain rounded binary64 limits. For the first prefix I tested both limits against the caps of every active head. When the two union decisions differed, I appended the remaining conditional bytes in address order. For the second prefix I appended every still-missing tail whose lower endpoint could reach a raw trial. I checked both exact address sets against the eager traversal after each step. Previously opened words remain open. I padded the resulting bytes on the right to the next 64-bit block and hashed them.

At [PG-19 64K offset 127](../../evidence/source/pg19-65536-65536-127-source.json), there were 43,489 partial and 1,406 full draws. At 64 bits for each full draw that gives 437,896 mark bits. A further 2,048 bits resolved rounding. Adding 767,808 gap bits and 56 padding bits gives 1,207,808 bits, or 151,040 B after line alignment.

[The standard-library check](source.py) removes only the attempted-level trace digest from each paired row, serializes the remaining fields with sorted keys, compact separators and a trailing newline, then matches the independent SHA-256 digest for each 384-call window. The trace digest includes implementation-specific floating enclosures. I checked it separately against all 26 available detailed eager traces, including the two extra dense examples. The compact walks omit detailed gate traces for the remaining calls. I also checked all 36 detailed source records against their full histories and recomputed the distributions and lifecycle costs in [this receipt](source.json).

These results concern paired finite tapes. The charged bytes are inputs to an independent forward replay. Offline pairing, extra interval evaluation and local staging have no price in the persistent-line comparison. [The source-policy review](../source/review.md) addresses fresh fair streams. See [the main audit](review.md#reproduction) for commands and assumptions.
