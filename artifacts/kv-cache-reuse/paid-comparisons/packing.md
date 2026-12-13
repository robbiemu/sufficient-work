# How much of the SmolLM3 saving survives packing the other reader?

[Evidence guide](README.md) · [K4f](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) · [Original review](https://github.com/robbiemu/sufficient-work/pull/18#issuecomment-7643883940) · [Four-arm replay](../rolling-pilots/length-scaled-regions/paid-query/split_pack_walk.py) · [Independent audit](split-audit/review.md)

**The saving shrinks to 2.04% across the six separate histories and 4.88% on the carried history.** The packed reader wins at p95 in every primary window, yet costs more over PG-19 at 64K. A single dense recovery and the extra writer cost explain that reversal. The policy was developed on these inputs. The results measure backing transfers under the stated layout and staging assumptions.

## What changed

The [earlier comparison](../rolling-pilots/length-scaled-regions/paid-query/short.md) gave the shared-mark reader a lossless short-prefix stream. It compared that reader with the original split-prefix layout. Now the [split reader](../rolling-pilots/length-scaled-regions/paid-query/split-packing.md) also packs its first pass, with its own directory, independently decodable packets and publication bill. At PG-19 16K, the 124 cold pages originally cost 571,392 B. The packed headers, strings, framing and alignment cost 519,680 B, plus 128 B for the directory. The 51,584 B reduction per call explains most of the previous 62,848 B p95 gap.

Below 16,384 visible rows the shared-mark reader buys all first strings. This layout saves bytes without pruning whole regions. At 32K and 64K the original and packed versions of that reader take the same query path. Split uses its packed first pass at every length. The carried writer retains the early companion and every intervening publication.

Split gets the reached grid, paid origins and completed marks for free. The shared-mark reader buys its own random source. Each call uses the same original BF16 operands and the same reached tests under both layouts. This isolates the effect of packing on an established comparison. A separate [Qwen study](qwen.md) gives an appendable full-key competitor its own choices.

## Construction plus the entire walk

One call covers four heads in one KV group at layer 17. The six separate PG-19 and RULER histories contain 2,304 calls. The [carried trajectory](../rolling-pilots/length-scaled-regions/dyadic/histories.md) has a single writer over all three lengths, including rows in the gaps between its 1,152 measured calls. The fused writer receives incoming rows before eviction. The unfused variant also rereads K and V on each newly sealed row. The lifetime bills include backing reads and writes, the random source, a common norm line per call and all dense exits. Local unpacking work and bandwidth are outside these totals.

<!-- history -->
| Histories | Writer | Original reader B | Packed reader B | Original split B | Packed split B | Saving vs packed split |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Six separate | fused | 5,279,115,392 | 5,238,918,272 | 5,630,261,120 | 5,347,993,216 | 109,074,944 B (2.04%) |
| Six separate | unfused | 5,396,162,688 | 5,355,965,568 | 5,747,308,416 | 5,465,040,512 | 109,074,944 B (2.00%) |
| Carried | fused | 2,591,580,672 | 2,571,432,832 | 2,759,029,760 | 2,703,378,432 | 131,945,600 B (4.88%) |
| Carried | unfused | 2,625,069,568 | 2,604,921,728 | 2,792,518,656 | 2,736,867,328 | 131,945,600 B (4.82%) |
<!-- /history -->

With the fused writer the previous comparison against original split saved 391,342,848 B (6.95%) and 187,596,928 B (6.80%). Packing split removes 282,267,904 B and 55,651,328 B from those leads. The two populations have different histories. Adding their savings into a single score would obscure that difference.

## Query tails with both layouts packed

Each p95 is the 365th ordered joint K/V and random-source cost among 384 calls in the window, including failures. Add the same 128 B norm line to both sides to include it here. A strict win compares corresponding calls, whereas a p95 saving subtracts separate order statistics. The two extra seed schedules repeat the 16K inputs and stay outside the primary totals.

<!-- windows -->
| Window | Reader p95 B | Split p95 B | Saving B | Strict wins | Dense | Redraw p95 savings B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 1,613,056 | 1,624,320 | 11,264 | 366 | 1 | 1,152 / 24,704 |
| PG-19 32K | 2,317,184 | 2,436,736 | 119,552 | 371 | 2 | — |
| PG-19 64K | 3,831,296 | 3,846,144 | 14,848 | 193 | 1 | — |
| RULER 16K | 1,689,088 | 1,707,776 | 18,688 | 364 | 1 | 23,424 / 21,888 |
| RULER 32K | 2,315,904 | 2,419,584 | 103,680 | 370 | 2 | — |
| RULER 64K | 3,554,048 | 3,604,992 | 50,944 | 258 | 2 | — |
| Carried 16K | 1,779,840 | 1,802,240 | 22,400 | 350 | 4 | 39,040 / 59,648 |
| Carried 32K | 2,183,936 | 2,332,160 | 148,224 | 381 | 1 | — |
| Carried 64K | 3,534,464 | 3,670,016 | 135,552 | 378 | 0 | — |
<!-- /windows -->

The packed reader wins 1,922 of 2,304 primary calls across separate histories and 1,109 of 1,152 on the carried history. One carried 64K price ties. The smallest 16K redraw lead is **1,152 B**, just nine 128-byte lines. That leaves little room to generalize the sign of the comparison.

## Where the savings go

The first column is the total saving on calls that issued before dense recovery. Subtract the extra cost on completed dense exits and the extra writer traffic. The result is the net lifetime saving under either writer convention. Extra resident space is a separate final footprint, excluded from traffic.

<!-- breakdown -->
| History | Issued saving B | Dense extra B | Writer extra B | Net saving B | Extra resident B |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 31,219,456 | 1,935,616 | 2,503,040 | 26,780,800 | 2,292,992 |
| PG-19 32K | 34,730,624 | 7,711,872 | 2,089,344 | 24,929,408 | 3,188,608 |
| PG-19 64K | 8,987,904 | 7,638,016 | 4,046,464 | -2,696,576 | 6,325,376 |
| RULER 16K | 32,945,408 | 1,961,216 | 2,494,848 | 28,489,344 | 2,284,800 |
| RULER 32K | 34,058,240 | 7,881,856 | 2,068,992 | 24,107,392 | 3,168,256 |
| RULER 64K | 26,776,064 | 15,274,368 | 4,037,120 | 7,464,576 | 6,316,032 |
| Carried | 163,826,560 | 11,625,344 | 20,255,616 | 131,945,600 | 7,803,648 |
<!-- /breakdown -->

![At offset 230 the cumulative query savings drop by 7.64 MB. They finish at 1.35 MB against 4.05 MB in extra writer transfers.](fallback.svg)

The horizontal line is the full writer premium for the history. The curve accumulates the savings on queries alone. [Rebuild the figure](split-audit/plot.py)

At [PG-19 64K](evidence/pg19-65536.json.gz), offset 230, the four heads reached levels 3, 3, 2 and exhaustion. The reader spent 751,744 source bits, charged as 94,080 B after line rounding. Split kept 328,320 B of fourth-plane lines already purchased and paid for completion. The call cost 36,718,336 B versus 29,080,320 B. The reader still saved 1,349,888 B across the queries, short of its 4,046,464 B writer premium. This explains why looking only at p95 would give the wrong answer about lifetime savings.

## What the replay checks

The [public driver](../rolling-pilots/length-scaled-regions/paid-query/split_pack_walk.py) reconstructs both split layouts from the actual words, compares sampled and heavy masks and first-entry levels, reissues the reached tests and compares stops and FP32 outputs. The [receipts](evidence/) cover 3,456 primary calls and 2,304 additional calls. The [independent packet builder](split-audit/native_packets.py) reconstructs all 412 split packets, and the [separate ledger](split-audit/native_ledger.py) prices the histories from the archived decisions. [Reproduction](REPRODUCE.md)

The [native certificate](../rolling-pilots/length-scaled-regions/dyadic/proof.md) targets 5% of original attention-weighted value RMS with a failure budget of 5% per four-head call under fresh independent bits. The replays compare fixed tapes. A fixed seed does not establish that source law, or give a single 5% budget for the entire trace. A [separate continuation](../rolling-pilots/length-scaled-regions/dyadic/ordinary.md) prices ordinary unopened mass. Its purchases do not enter these output-only bills. No timing or throughput conclusion follows.
