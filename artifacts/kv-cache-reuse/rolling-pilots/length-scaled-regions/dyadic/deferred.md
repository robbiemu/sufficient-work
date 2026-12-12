# What if acquiring a random bit costs traffic?

The [main replay](README.md) charges distinct K/V lines and counts random bits separately. A deliberately one-sided comparison also charges the candidate for every 128 B source line and gives matched split its whole mark tape for free. That comparison reverses the two 64K p95 wins for the original schedule. This motivated the following **post hoc** check of when to read the same random bits. The purchased index, proposal grid, row strings, thresholds and stopping tests remain fixed.

## Buy eight conditional bits first

For a proposal born in a newly exposed band \((a,b]\), write its mark as \(U=a+(b-a)V\), with \(V\) uniform on the unit interval. The same band and conditional variable persist across levels and heads. [DeferredRun](deferred.py) buys the first eight binary digits of \(V\). This determines a closed interval containing \(U\), including both endpoints to cover ties. Rounding both dyadic endpoints to nearest-even binary64 encloses the exact rounded mark by monotonicity.

Let \(t_h\) be the positive lower threshold at the current level. The original row test keeps a key if the upper cap for **any** active head is at least

\[
 \operatorname{down}\!\left(t_h\max(0,\operatorname{down}(u))\right)
\]

at the rounded mark \(u\). This cutoff is nondecreasing. The OR of keep predicates is nonincreasing. Evaluate the first-string test at both endpoints. Agreement gives the exact decision at every possible mark inside. Otherwise, buy enough additional bits to round the same mark uniquely and evaluate the original test. Only then issue the second-string requests. A second-string failure even at the lower endpoint rules out every mark. Complete the word of every remaining possible trial before deciding the raw-key addresses. Thus every row reaching the exact hit, heavy or first-entry calculation has its full rounded word available. An overlapping exact comparison can refine the original handle further.

For example, on the band \((0,1]\), prefix 192 means \(U\in[192/256,193/256]\). For a unit threshold, cap \(1/2\) rejects without further digits. Cap \(385/512\) straddles the cutoff, so coverage at the midpoint alone cannot decide it. Deferral never rounds a mark to an eight-bit point value for an estimator.

A direct induction uses the same fresh gap uniforms and the same conditional streams for all proposal addresses. Equal active sets give the same cuts, identical gap draws expose the same addresses, and the argument above gives identical first and second purchases. The exact trials, gate and next active sets then agree. This covers calls where both schedules complete the relevant rounding operations. A numerical guard can force an eager schedule to go dense when the deferred one never requested that particular word. No claim of pathwise equality on arbitrary precision failures is needed. Both retain paid recovery. Above the pilot length limit the implementation delegates directly to the original methods.

In a live call each next bit request is a function of earlier observations. Unused lower bits of an independent fair stream remain independent of that decision. Consequently a single fresh fair source implements the same conditional law by exposing a fresh digit whenever needed. Skipped digits are never used to select a stopping level. The original [unconditional risk proof](proof.md) and the large-length branch are unchanged. Serial gate use and the [same numeric assumptions](receipt-proof.md) are required.

## Three executions for the finite comparison

[The pairing harness](deferred_replay.py) first records the original seeded execution. Second, an offline encoder uses the same logical gap draws and transposes the demanded prefixes of each existing conditional handle into consumption order. It pads the last block to 64 bits. Third, a new controller and line buffers receive only a forward `getrandbits` source and the ordinary paid inputs. This last reader cannot query the original tape or the encoder. The test requires the entire physical stream to be purchased, including unused reservoir bits.

The control checks all bands and proposed IDs, stage line bills, native K/V and prefix address hashes, hit and heavy masks, first entries, intermediate FP32 words, stopping decisions, dense dispatch, K3 initial caps and final words. It permits changes only to the seed label, source ledger and source-inclusive sum. The harness constructs coupled test inputs. The live path never has to buy an eager stream or run a compiler. Feeding the same numeric seed to two different request orders would generally generate different tapes. A transcript produced with access to the reference cannot by itself establish a law on fresh inputs.

| PG-19 64K offset | Original bits | Deferred bits | Only eight bits / proposed | K + V + deferred source B | Split K + V B |
| ---: | ---: | ---: | ---: | ---: | ---: |
| [127](evidence/source/pg19-65536-65536-127-source.json) | 3,645,184 | 1,207,808 | 43,489 / 44,895 | 2,951,296 | 3,842,176 |
| [255](evidence/source/pg19-65536-65536-255-source.json) | 4,279,232 | 1,191,424 | 55,094 / 56,357 | 3,209,984 | 3,725,696 |

These are actual requested source bits under the two schedules for the paired examples. Source bytes are aligned separately for each call. Both sides omit the same norm line. No timing, entropy-generation throughput or GPU memory claim follows. Extra interval calculations, local dictionary entries and endpoint comparisons can cost time even if fewer source bits are bought.

All **3,456** paired calls used fewer bits and fewer padded source lines. Across the six separate histories only 2,409,318 of 84,057,245 proposals needed more than eight conditional bits. The deferred source cost 133,037,824 B in padded lines versus 705,138,048 B for the original schedule. On the nested trajectory this was 73,287,424 versus 352,880,896 B. Every stage, decision, accessed address and output digest agreed. Both 16K separate lifetimes still lost against split under the deferred charge.

[Full history comparison](histories.md) · [Independent two-seal check](review/source/review.md) · [All wire digests](review/walk/source.md) · [Replay steps](reproduce.md)

For a short call the optional sixth all-light test is also wrapped when enabled. The stored `marks` in this schedule contain lower endpoints for unfinished rows. Their full binary64 words are deliberately unrequested. [The full-population audit](audit_paid.py) applies to the eager reference. The paired check compares the exact trials and gate inputs on the same latent tape, including first entries and emitted words.
