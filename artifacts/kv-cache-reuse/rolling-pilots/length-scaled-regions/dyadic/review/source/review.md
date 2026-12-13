# Independent check of deferred mark bits

**Reproduced on both PG-19 64K interiors.** [The paid reader](../../deferred.py) can discard many proposals before resolving a full binary64 mark. I checked [the paired replay](../../deferred_replay.py) on SmolLM3 layer 17, KV group 0. [Inputs, revisions and results](receipt.json) · [Checker](check.py)

| Offset | Eager bits | Gap + mark + unused bits | Deferred bits | 128 B source lines | K + V + source, B | Saved vs matched split, B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 127 | 3,645,184 | 767,808 + 439,944 + 56 | 1,207,808 | 1,180 | 2,951,296 | 890,880 |
| 255 | 4,279,232 | 667,392 + 524,016 + 16 | 1,191,424 | 1,164 | 3,209,984 | 515,712 |

Each source buys 64-bit multiples and pays a further 512 bits of line padding. Split gets its marks free. Both omit the common 128 B norm line. At 127 the 43,489 short prefixes, 1,342 full 64-bit prefixes and 64 extended 96-bit prefixes cost exactly 439,944 mark bits.

## Why the schedule works

The eight conditional bits give a closed enclosure of the mark in its purchased band. Rounding both endpoints to nearest-even brackets the full **rounded word**. The directed cutoff in [Run.refine](../../issue.py) is nondecreasing in that word for positive finite threshold lows. Failure at the lower word excludes the row. Success at the upper guarantees passage. The reader resolves every other first test before requesting the second string. It resolves every possible second survivor before native classification. Old proposals keep their prefixes across levels. This gives the same ordered K/V purchases and native trials on a common latent tape wherever both schedules complete. Exact comparisons refine the same mark. First-entry checks use the full rounded word.

With fixed inputs and policy, each choice of the next gap or conditional bit depends only on exposed prefixes and already paid operands. The reservoir's unused values stay private. Independent fair bits therefore give the [same conditional transitions](../../receipt-proof.md) by induction. The [four-head bound](../../proof.md) applies with failure budget 1/20 per exogenous call and tolerance 5% of original weighted value RMS. This includes dense recovery. The source schedule covers every level through \(n=2^{25}\), including an optional sixth. At larger lengths both methods dispatch to the original reader, preserving its conditional growth theorem.

## Checks and boundaries

Building on the [eager review](../reader/review.md), I reconstructed the seeded lanes using consecutive integer survival powers, exact rational endpoint rounding and both row caps. The reconstructed wire hashes matched. I traced logical consumption at both string reads and native trials, checked every acquired prefix against its reference lane and repeated the call with changed reservoir padding and extra trailing bytes. Core logs and address hashes matched. Full-population decisions using the existing MPFR enclosures recovered all hit, heavy and first-entry masks, stops, 3,072 candidate words and 1,024 emitted words. Reusing the numeric seed directly gave different tape and output hashes. Those runs also passed their own full-tape checks.

For a 192-row fixture take \(q=16e_1\), \(k_1=-12e_1\), other keys zero and values all ones. Every eligible row is proposed. A 1,216-bit prefix beginning exactly at the rounding midpoint \(1/2+2^{-54}\) forces eager dense recovery. The deferred reader excludes row 1 after eight bits and issues at level zero. Moving its mark to either side of the actual hit cutoff by about \(2^{-100}\) gives opposite decisions with the same rounded word. Both consume 320 conditional bits. An unresolved central prefix or source failure buys dense completion.

The post hoc pairing establishes a traffic sensitivity for [K](https://github.com/robbiemu/sufficient-work/blob/43ba6a4/investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md). [Missed sample hits](https://arxiv.org/html/2610.24991v1#A1.SS9) are empty at the checked levels. Ordinary unopened mass, lifecycle, p95 and serving time require separate evidence.

## Reproduce

From the repository root use the pinned Python 3.12.10 and NumPy 2.5.5 CPU environment. Set `PYTHON` to its interpreter, `D` to the reader directory, `RAW` to verified/raw/smollm3, `MPFR` to the library built from [weights.c](../../../review/grants/weights.c), and `OUT` to writable scratch. The synthetic checks also run with just the first argument to check.py.

~~~sh
rtk proxy timeout -k 5 240 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$D/deferred_replay.py" "$RAW" "$OUT" --offsets 127 255
rtk proxy timeout -k 5 240 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$D/review/source/check.py" "$D" "$RAW" "$MPFR" "$OUT" > "$OUT/receipt.json"
rtk proxy timeout -k 5 10 cmp "$OUT/receipt.json" "$D/review/source/receipt.json"
~~~
