# Independent witness and phase review

Both phase policies reproduced the original adaptive sampling decisions and all 11,264 emitted FP32 words on the 22 later PG-19 calls. Nine phase banks reduced total reads and fused lifecycle bytes relative to two banks. Their nearest-rank p95 remained above signed-selective and physical split-prefix on this four-head group. [Per-call audit](panel-audit.json)

| Layer 17, group 0 | Per-call p95 K | Offset at p95 | Maximum K | Sum of 22 query K reads | Fused K publication | K lifecycle |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Two witness banks | 7,134,208 | 144 | 8,117,632 | 117,303,680 | 14,832,768 | 132,136,448 |
| Nine witness banks | 7,132,672 | 255 | 8,117,632 | 108,942,080 | 18,730,368 | 127,672,448 |
| Full original BF16 K | 16,760,576 | 382 | 16,760,832 | 367,660,544 | 16,760,832 | 384,421,376 |
| Signed-selective | 4,692,864 | 382 | 4,714,112 | 100,381,440 | 10,944,256 | 111,325,696 |
| Physical split 2+1+1 | 3,772,928 | 382 | 3,845,120 | 77,173,120 | 13,409,280 | 90,582,400 |

All entries are bytes. The p95 is the 21st observation in each sorted series. The nine banks beat full, signed and split on 22, 7 and 3 paired calls. The two banks won 22, 4 and 3. The nine-bank query saving against two was 8,361,600 B. Its extra publication cost was 3,897,600 B. The remaining fused lifecycle saving was 4,464,000 B. The combined K/V p95 was 7,241,856 B for each witness policy. Physical line and original BF16 byte accounting applies throughout. Device traffic, scratch traffic and execution time require separate measurements. [Independent ledger](panel-audit.json)

## Row IDs, demotion and delayed reads

For each block and slope, sort the sixteen individually outward-rounded integer supports by decreasing value and then increasing chronological ID. Let the fourth support be F, the maximum T and the stored decrement g. The writer chooses the largest grid value satisfying g ≤ T − F. Every row outside the retained triple has support at most F ≤ T − g. Each decoded endpoint therefore upper-bounds the row identified by its chronological ID. The two-slope combination uses nonnegative coefficients. For a negative endpoint, multiplying it by the directed lower coefficient gives an upper product. For a nonnegative endpoint the directed upper coefficient applies. Taking the maximum over a node's aligned rows and intersecting with its parent preserves the upper. A tie introduced by outward quantization follows the chronological rule on the wire grid. [Independent reconstruction](audit_witness.py)

I reconstructed 3,456 transmitted words from native BF16 keys and serialized geometry at three 256-row regions across all nine external-RULER phases. Integer dot products and integer square roots gave the 55,296 identified row endpoints, including 174 top-three members tied at their published support. For 1,447 region-block/head/phase comparisons the two slope triples differed. In the original first block, head zero at position 65,088 retained local IDs 0, 1, 3 at slope 1 and 0, 1, 12 at slope 4. An additional 12,288 signed and tied fixture words matched the independent encoder. [Wire checks](witness-audit.json)

The canonical pivot's search visits all nodes whose upper can tie the incumbent's lower. The fine test also admits equality. The exact dot table then supplies the earliest original ID among ties. A fixture with equal maxima at sealed IDs 7, 31, 94 and suffix ID 128 bought all four and returned 7 on every head. The author's all-identical fixture bought every sealed key. [Tie fixture](witness-audit.json) · [All-identical and fallback replay](../witness/boundary.json)

The singleton sampler re-enqueues the minimum of the existing upper and the fine upper using the same chronological mark. At cold row 59,936 the fine test happened at level 0, exact release at 25 and first sample at 39 on head 0. At seal row 28,858 the corresponding levels were 0, 29 and 43 on head 3. There were 481 and 280 eventually sampled rows whose exact release occurred after the first fine test. A buffer-address observer saw exactly 9,877 and 6,773 distinct aligned 128-byte views, comprising 39,508 and 27,092 fine rows. It also matched all four returned rows against the original 16-row decoder on sixteen purchased lines per call. The reported skipped-region count means regions with **zero fine-code reads**. The reader still purchases each frontier record and can purchase witness lines in such a region. [Chronological and physical controls](witness-audit.json)

## Phase routing, full costs and scope

The little-endian header contains 46 fixed bytes followed by the nine eight-byte positions, using 118 bytes of a single 128-byte line. The reader routes the public query position to the closest serialized position, breaking an equal-distance tie at the earlier slot. A guarded fixture raised on access to any unselected phase book, coarse arena or witness arena. Seventeen exact, midpoint and off-grid positions passed, including offset 24 choosing slot zero and offset 25 choosing the next slot. The reviewed implementation also validates that the serialized positions match the writer's in-memory phase tuple and that its book count matches. These consistency checks assume a resident arena descriptor. After routing by position, the reader loads geometry from the selected bank and its paid arenas. [Guarded reads](witness-audit.json)

For a pool of m rows on this 64K schedule, each slot retains 132,096 B of basis, 384 × (⌊m/128⌋ + ⌊m/256⌋) B of region records and 512 × ⌊m/256⌋ B of witness records. The audit reconstructs the writes at each seal from changes in those counts. The nine-slot witness writes were 1,170,432, 0, 4,608 and 0 B across the four publications. The peak retained K was 18,608,896 B, including an index of 7,400,448 B. The two-slot peaks were 14,713,984 and 3,502,848 B. Each query read one 132,096 B bank. Each policy's middle seal bought 22,400 B from previously packed K. [Publication and resident ledger](panel-audit.json)

Six of the nine preselected phase offsets occur in the 22 measured calls. At offset 144 the exact phase match reduced the nine-bank pivot from 2,844,032 to 395,904 B and total K from 7,134,208 to 3,509,888 B. At offset 208 the nearest of the nine was offset 192. Its pivot used 2,855,552 B and its full query bought all 65,152 fine rows, reaching the shared 8,117,632 B maximum. A separate two-slot retrospective fit placed a bank exactly at 208 and bought 366,720 B for its pivot. This last control records a pivot-only cost. Its full-call and lifecycle costs are unmeasured. The frozen panel was already known to contain expensive calls at 144 and 208 when the nine-slot experiment was proposed. [Phase ledger](panel-audit.json) · [Targeted pivot control](../witness/pivot-later-retargeted.json) · [Phase plan](../phase/phase-plan.md)

I rebuilt the deterministic finite mark forest, canonical integer-dot maxima, all 3,033 attained head-level tests using directed MPFR weights, and the original chronological first-entry and terminal-heavy hashes. Both runs match the same archived emitted words, V traffic, RMS bounds and stopping levels. The ideal-mark probabilistic output guarantee retains the original fixed-query/head assumptions. The separate paid 2.5% ordinary-mass cap covered all four heads on zero of 22 calls. The directed dense observer found an unopened fraction below 2.5% on all four heads at all 22 calls. Results cover this later SmolLM3 layer-17 group-0 PG-19 window. [Panel audit source](audit_panel.py) · [Dense and paid results](panel-audit.json)

## Reproduce

Use the base checkout at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the cited local research packets, assertion-enabled Python 3.12.10 and NumPy 2.5.5. Set STUDY to the directory containing the sibling `witness/`, `cohort/`, `phase/` and this review. Set REPO, RAW, CFG and LATER to the native checkout, authenticated calibration root, model configuration and authenticated later-window `layer_17.npz`. Set PY to the pinned Python executable and OUT to an empty writable directory. The panel reader authenticates the later archive and three comparator receipts. [Producer inputs and commands](../witness/PROTOCOL.md) · [Later-window capture and MPFR build](../cohort/REPRODUCE.md)

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy mkdir "$OUT/source"
rtk proxy cp "$STUDY/witness/derive_witness.py" "$STUDY/witness/witness_support.py" \
    "$STUDY/witness/replay.py" "$OUT/source/"
rtk proxy "$PY" -B "$OUT/source/derive_witness.py" "$REPO" "$OUT/source"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib \
    "$REPO/artifacts/kv-cache-reuse/rolling-pilots/directed-sampled-output/review/weight.c" \
    -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy "$PY" -B "$STUDY/review/audit_witness.py" \
    "$REPO" "$RAW" "$CFG" "$LATER" "$OUT/source" "$STUDY/phase" "$STUDY/cohort" "$OUT/witness-audit.json"
rtk proxy cmp "$OUT/witness-audit.json" "$STUDY/review/witness-audit.json"
rtk proxy cmp "$OUT/witness-audit.traced.json" "$STUDY/witness/exact64.json"
rtk proxy "$PY" -B "$STUDY/review/audit_panel.py" \
    "$REPO" "$LATER" "$OUT/weights.dylib" "$STUDY/phase" "$OUT/panel-audit.json"
rtk proxy cmp "$OUT/panel-audit.json" "$STUDY/review/panel-audit.json"
~~~

A clean replay of all seven witness producer receipts and the three derived modules agreed byte for byte. Their digests appear in [replayed witness files](WITNESS-REPLAY.sha256). The phase input hashes identify the exact two archived ledgers and verifier receipts used in the independent panel check. [Input hashes](panel-audit.json)
