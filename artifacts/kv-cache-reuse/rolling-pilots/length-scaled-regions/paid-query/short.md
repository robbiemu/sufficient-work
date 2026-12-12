# A cheaper 16K path for the native shared-mark reader

On 1,152 paired SmolLM3 calls, the short path reduced p95 traffic at all three 16K windows. After buying the random source, the original margin on PG-19 was only 7,552 B. One new seed schedule lost by 2,560 B. **A lossless layout for the first strings recovered another 55,296 B per PG-19 query.** The price includes the entire first-string pass. Every 16K call opens all sealed regions.

[Original comparison](../dyadic/histories.md) · [Short-path review](review/short/README.md) · [Layout review](review/layout/README.md) · [Reproduction](reproduce.md)

![P95 margins on the three paired windows and six additional draws. The uncompressed reader loses one PG-19 comparison.](savings.svg)

## The control that suggested it

At 64K the [tilted supports](../dyadic/proof.md#live-support-calculation) can exclude entire regions. At 16K the same per-node charge competes with a small first-string budget. To separate weak supports from an expensive format, [the control](oracle16.py) supplied exact within-region maxima on the **previously reached levels**. It used full-population weight intervals from 192-bit MPFR, the actual completed marks, the four active heads as appropriate and the original first and second screens. It charged the frozen metadata price even with a grant. It priced neither a replacement index nor an outward-rounded gap generator for the oracle.

Each price below is a p95 of joint K/V bytes, with no random-source charge. Each region contains four rows. The ideal control grants the exact rowwise hit set. Unit proposes every eligible row and keeps the old metadata price. Wins are the oracle's strict wins against split in 384 calls, including dense exits.

<!-- oracle -->

| 16K | Frozen | True block maximum | Ideal | Unit | Oracle wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 | 1,716,608 | 947,200 | 804,608 | 1,716,608 | 383 |
| RULER | 1,791,616 | 984,576 | 829,696 | 1,791,616 | 383 |
| Nested | 1,881,856 | 1,148,672 | 1,009,152 | 1,881,856 | 380 |

<!-- /oracle -->

The oracle leaves room for better geometry. The other useful observation is that paying the whole first pass under the old metadata price leaves these **three percentiles** unchanged. This suggests a simpler intervention. If short queries already touch almost every first line, remove the node reads, then exploit the resulting sequential access.

In [the compact control records](evidence/oracle/), each case stores proposal count, first bytes, second bytes, native K bytes and joint bytes in that order. The sixth entry is an exploratory price for omitting raw K where every active head can already be classified as a miss or a light hit. It does not implement an alternative issuer and never enters the savings reported here.

## What the query buys

The policy branches on visible length before drawing any marks.

* Below 16,384, [`ShortRun`](short.py) buys a descriptor, the common norm, the shared basis and bit counts, the page rails and the page radii. It supplies a unit diagonal, zero template and slopes, and radius 8,192 without fetching a phase or a node. Validated centered coordinates have magnitude at most 1,024, so a 32-coordinate group has norm at most \(1024\sqrt{32}<8192\). The page box remains a valid bound. The retained sink and suffix still supply the paid reference.
* One unit band proposes every nonsink sealed row. The reader stages every first string. Its increasingly precise uniform intervals use 2, 4, 7, 12 and 20 bits, then a complete rounded word if necessary. The unit band makes those short dyadic endpoints exactly representable. Monotonicity of the cutoff lets the two endpoints settle a decision when they agree. Every native trial gets a full rounded word. A source failure retains the preceding charge.
* From 16,384 on, the policy uses [`DeferredRun`](../dyadic/deferred.py) including its bought regions and gap generation. The long-length growth theorem still has the [original hypotheses](../dyadic/proof.md). Its conditional bound is separate from the [deterministic range theorem](proof.md). The companion has no role in that theorem.

Use a single companion owned by the same append-only writer. Serialize publication and query calls. Pairing packets from another history of the same length could silently reverse an output. The public methods now reject a different writer, and a [regression](review/layout/snapshot.py) exercises that case. The identity check needs only the current publication handle. All native sweeps below used correctly paired writers before this guard was added. The [layout audit](review/layout/README.md) compares the revisions and replays the corrected entry point.

Both short layouts keep the entire original writer for longer lengths. No writer savings are assumed. In the new physical layout [`Alias.publish`](packed.py) also writes a directory and append-only packets in a separate extent. The short view exposes only that extent, the descriptor and norm, the original K/V and the original second strings. It gets no uncompressed first strings, rails, radius stream or basis from the writer. The entire packet stream is bought before screening. All remaining rows and second lines use the original charged buffers. First-string row and line hashes now describe the decoded staging arrays.

### Lossless packets

Each packet has a 16 B little-endian header carrying the page count, compressed metadata length, first-string payload length and mode. The packet ends at the next 128 B line. The first metadata payload includes the basis and bit counts. Each payload includes its exact rail and radius bytes. A fresh zlib stream uses no external dictionary. A 128 B directory holds total pages, segment count and total aligned length. The segment boundaries follow from the headers. There is no offset table supplied by the caller.

The cold first-string payload uses [asymmetric numeral systems](https://arxiv.org/abs/1311.2540) with [interleaved states](https://arxiv.org/abs/1402.3392). Group the original codes by coordinate bit width. For each nonzero width the wire sends positive 16-bit frequencies totaling \(M=4096\). The bit allocations determine each alphabet. The writer assigns one unit to each symbol and divides the rest in proportion to its observed count, assigning the remaining units to the most frequent symbol. This uses only the newly sealed rows.

For \(L=2^{16}\), each of 512 states lies in \([L,L^2)\). A symbol has frequency \(f\) and cumulative start \(c\). If \(x\ge fL^2/M\), emit the low 16 bits and replace \(x\) by \(\lfloor x/L\rfloor\). Encode
\[
                    x' = M\lfloor x/f\rfloor + (x\bmod f)+c .
\]
Before encoding, \(fL/M\le x<fL^2/M\), so \(L\le x'<L^2\). The slot \(x'\bmod M\) identifies the unique symbol. Decoding gives \(x=f\lfloor x'/M\rfloor+(x'\bmod M)-c\). Exactly the states below \(L\) need their emitted low digits restored. Reverse the step order while preserving ascending lanes within each emitted group. This recovers the original strings and consumes all digits. The writer selects raw strings if the row count does not fit full lane groups or the coded payload would be at least as long. Each of the three one-page extensions here uses raw strings.

The prior writer remains fully charged. The separate builder buys a source descriptor, the previous companion directory if any, the whole basis, added first strings and rails, and the touched ball lines on every seal. It writes the padded segment and a directory. Existing immutable segments remain resident even when the nested walk grows past 16K. The resident addition is the final wire size. Query savings below are constant within each observed window.

The matched split control in the original native tables uses its original uncompressed two-bit first pass. It scans that pass too, so lossless compression is also available to it without changing its screening decisions. Its original-coordinate codes differ from this reader's projected codes: neither the compression ratio nor a native saving can be transferred from one representation to the other. The [compressed split control](split-packing.md) supplies the separate comparison and identifies which native runs still require the authenticated operands. The tables below remain the measured comparison against the original split layout.

<!-- publication -->

| 16K | Extra writer, B | Extra resident, B | Saved per query, B | Net saved over 384 calls, B |
| --- | ---: | ---: | ---: | ---: |
| PG-19 | 1,282,944 | 563,456 | 55,296 | 19,950,720 |
| RULER | 1,282,176 | 562,688 | 56,064 | 20,246,400 |
| Nested | 1,282,432 | 562,944 | 55,808 | 20,147,840 |

<!-- /publication -->

## The output certificate and its limits

For an exogenous call under fresh independent bits, the inherited [issuance proof](../dyadic/proof.md#the-paid-grid-and-the-four-emitted-vectors) bounds the probability that **any** emitted FP32 vector misses dense attention by over 5% of that head's original weighted value RMS by 5%. The bound applies to the short reader's own preassigned grid. The five early levels spend at most \(20/400\) in total when the terminal is unavailable. With the terminal available, the total is at most \(20/480+4(10004)/2^{23}<0.05\). Dense completion is deterministic. This guarantee covers one call. The seeded histories carry no joint probability claim. The lossless layout changes only the representation of inputs to this controller.

[Paired replay](short_walk.py) completes the original conditional-band tape outside the reader. It extracts needed unconditional digits into a forward stream. A new reader consumes only those purchased words. Reusing a numeric seed with a different request order would generally change the marks. [The packed replay](pack_walk.py) compares the bought fields byte for byte on every publication and reruns every call using the same forward stream. Across these 1,152 calls the grids, hits, heavy masks, first entries, stops, guards and FP32 words match. All six dense recoveries remain. Each priced amount adds the consumed 64-bit words padded to 128 B. Split uses the same reached grid and completed marks at no source charge.

Two [192-row regressions](review/short/README.md#two-boundaries) explain the limit of pairing. In one the weaker short caps add nine second strings and three raw keys while preserving the outputs. In the other, the original upper bound arms a terminal while the short bound cannot. At the fifth early level the short reader exhausts and pays dense. Equal stops and equal final addresses on the measured histories are empirical. In contrast, decoding the lossless packet reconstructs the inputs to the **same short rule**.

## Primary histories

The comparison covers SmolLM3-3B layer 17, KV group 0, query heads 0–3. The [six published Metal captures](../../../rolling-generalization/capture/README.md) are separate histories. The [CUDA trajectory](../dyadic/histories.md) carries one writer across lengths, including 388 publications. The calibration bank was fitted on teacher-forced prefill. The short intervention is post hoc and uses no refit. The change at 16K was chosen after seeing the original trials. The 32K and 64K numbers are the [unchanged deferred receipts](../dyadic/evidence/source/) joined by length and position. These rows receive no second allocation of random bits.

Each p95 is the 365th lowest whole-call price in a 384-call window. Columns use bytes, omit the same 128 B norm on both sides and include all source lines for the candidate. Earlier is the original deferred schedule. Short changes the small calls. Packed adds the companion. The saving is the difference of marginal percentiles. Wins count individual paired calls in which packed costs less than split.

<!-- windows -->

| History | Size | Earlier | Short | Packed | Split | P95 saving | Wins | Dense |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Nested | 16K | 1,912,448 | 1,835,648 | 1,779,840 | 1,854,720 | 74,880 | 372 | 4 |
| Nested | 32K | 2,183,936 | 2,183,936 | 2,183,936 | 2,384,640 | 200,704 | 383 | 1 |
| Nested | 64K | 3,534,464 | 3,534,464 | 3,534,464 | 3,722,496 | 188,032 | 383 | 0 |
| PG-19 | 16K | 1,745,664 | 1,668,352 | 1,613,056 | 1,675,904 | 62,848 | 381 | 1 |
| PG-19 | 32K | 2,317,184 | 2,317,184 | 2,317,184 | 2,545,920 | 228,736 | 379 | 2 |
| PG-19 | 64K | 3,831,296 | 3,831,296 | 3,831,296 | 4,069,888 | 238,592 | 380 | 1 |
| RULER | 16K | 1,820,928 | 1,745,152 | 1,689,088 | 1,761,920 | 72,832 | 381 | 1 |
| RULER | 32K | 2,315,904 | 2,315,904 | 2,315,904 | 2,531,584 | 215,680 | 382 | 2 |
| RULER | 64K | 3,554,048 | 3,554,048 | 3,554,048 | 3,830,272 | 276,224 | 382 | 2 |

<!-- /windows -->

Full lifetime includes the norm on every call, cold construction, native appends, every intervening seal, rebuilds, extra companion reads and writes, and sunk purchases on dense fallback. Fused construction consumes newly appended words before eviction. [Unfused charges and resident bytes](evidence/layout.json) are also reported. The nested history stands alone.

<!-- lifetime -->

| History | Calls | Writer, B | Queries, B | Combined, B | Split, B | Saving, B | Wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 384 | 11,226,240 | 455,126,784 | 466,353,024 | 511,821,952 | 45,468,928 | 381 |
| PG-19 32K | 384 | 19,447,552 | 770,186,624 | 789,634,176 | 854,248,064 | 64,613,888 | 379 |
| PG-19 64K | 384 | 38,716,160 | 1,334,775,296 | 1,373,491,456 | 1,452,225,664 | 78,734,208 | 380 |
| RULER 16K | 384 | 11,225,472 | 466,193,408 | 477,418,880 | 525,581,952 | 48,163,072 | 381 |
| RULER 32K | 384 | 19,447,552 | 795,574,784 | 815,022,336 | 879,898,368 | 64,876,032 | 382 |
| RULER 64K | 384 | 38,716,160 | 1,278,282,240 | 1,316,998,400 | 1,406,485,120 | 89,486,720 | 382 |
| Six separate | 2,304 | 138,779,136 | 5,100,139,136 | 5,238,918,272 | 5,630,261,120 | 391,342,848 | 2,285 |
| One nested | 1,152 | 68,072,576 | 2,503,360,256 | 2,571,432,832 | 2,759,029,760 | 187,596,928 | 1,138 |

<!-- /lifetime -->

On the six separate histories the largest observed output error is below 1.314% of weighted RMS. On the nested history it is below 1.047%. The probability guarantee comes from the gate. Ordinary unread-key mass is a different measurement. Because raw K addresses matched the paired reference, the largest observed mass across the six histories is still about 9.37% and the nested maximum is about 8.22%. See [the separate K3 experiment](../dyadic/ordinary.md) for what buying additional keys costs. Neither a timing win nor generalization to other layers or serving with approximate feedback follows from the byte counts.

Before adding the companion packing, the same deposited comparison saves 351,145,728 B (6.24%) across the six histories and 167,449,088 B (6.07%) on the carried trajectory. At the three primary 16K windows, the unpacked short reader's p95 margins are only 7,552, 16,768 and 19,072 B for PG-19, RULER and nested respectively. Packing adds 55,296, 56,064 and 55,808 B. The compression contribution and the controller contribution should be compared separately against the corresponding split layouts.

## Two more schedules

[The redraw driver](redraw.py) fixes the inputs and issues directly with new seeded bits, without compiling a prior tape. Each window and draw has disjoint seeds. A full-population observer then completes the tape, checks each reached event against native MPFR enclosures and prices the physical split reader. The packed and unpacked calls rerun with identical seeds and no layout-dependent bit requests. Their per-stage traffic digests differ. The full-tape digest, thresholds' stop indices, guards and FP32 output digests agree at each pair. These draws test the source sensitivity on the **same queries** and stay outside the primary percentiles and lifecycle totals.

<!-- seeds -->

| 16K | Draw | Short | Packed | Split | P95 saving | Wins | Dense |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 | 1 | 1,665,280 | 1,609,984 | 1,662,720 | 52,736 | 381 | 1 |
| PG-19 | 2 | 1,651,456 | 1,596,160 | 1,672,448 | 76,288 | 381 | 1 |
| RULER | 1 | 1,740,288 | 1,684,224 | 1,761,792 | 77,568 | 381 | 2 |
| RULER | 2 | 1,755,520 | 1,699,456 | 1,775,488 | 76,032 | 381 | 2 |
| Nested | 1 | 1,804,544 | 1,748,736 | 1,840,256 | 91,520 | 374 | 2 |
| Nested | 2 | 1,824,384 | 1,768,576 | 1,880,704 | 112,128 | 372 | 4 |

<!-- /seeds -->

RULER offset 328 illustrates the tail risk. The original tape issued. Both additional draws exhausted the grid and paid dense. On the first new draw the packed reader lost 1,908,352 B to matched split on that call. A p95 improvement does not bound the largest loss.

The next practical question is whether the extra decoding work and staging fit a serving budget. The cold code book and 512 states cost bytes and computation. An honest timing experiment should keep the same input words and certification, compare with certified dense, charge both writers and retain every dense recovery.

[Original and unit-band receipts](evidence/summary.json) · [Companion and draw receipts](evidence/layout.json) · [Verification driver](verify.py)
