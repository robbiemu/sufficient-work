# Lossless exact keys grouped by frozen Fourier rank masks

The same aggregate coefficients, original scores, marks, adaptive stops and emitted words can use a smaller exact backing. The cold writer partitions K into four disjoint arenas by membership in the two frozen ranks. A row is shared, specific to the first rank, specific to the last rank, or omitted from both. There is one lossless copy of every original key. Each arena has chronological order and starts on a separate 128-row packed page. The writer pads the final page of each arena and pays those bytes. The placement bitmap has one bit per member of a paid rank. New sealed keys publish in their own chronological packed stream. [Addressed reader](packed_root.py) · [Existing original-BF16 codec](../../regional-hull/packed-backing/README.md)

For instance, ranks \(\{1,2,4\}\) and \(\{2,3,4\}\) share rows 2 and 4. The first bitmap sends chronological rows 1, 2, and 4 to one row of the first-only arena and rows zero and one of the shared arena. The second-only and omitted arenas each have their own untouched line ranges on that sparse read. A fallback purchases the other rank, then reconstructs the complete original chronological order from the two ranks and all remaining arena words. This keeps the canonical earliest ties. [Independent address, append and dense fixture](../review/rank/overlap-append-dense.json)

On the two frozen 64K layer-17 group-0 development calls, each query skips all 57,256 complement keys before any compact per-row prefix. Those rows include the entire complement arena and the other phase's exclusive arena. The reader only consumes the addressed header and coefficient streams, paid positions, exact packed K, and V union. The raw replay uses a host archive and checks dense operands separately for verification. The ledger models cache-side 128 B transfers and retains purchased lines within a query. Host archive I/O, staging, device time and a standalone pointer-directory charge are outside that measurement. The arenas and overlap bitmaps are represented by the in-memory backing. [Root and paid probabilistic guard](../aggregate/protocol.md) · [Independent physical check](../review/rank/review.md)

| Logical query reads | Cold 0 | Final seal 383 |
| --- | ---: | ---: |
| Packed root K | 2,172,928 B | 2,239,488 B |
| V and norm | 775,552 B | 144,512 B |
| Savings versus split K+V | 809,856 B | 1,131,904 B |
| Compared with the root's direct BF16 K | 651,392 B saved | 683,264 B saved |

There are two observed missed heavy rows on cold head zero. The detector checks the omitted HT weight and count at each head's earned stop under the declared full-grid event. The independent original-population observer reproduces all eight issued FP32 vectors, bounding the actual errors by 0.375593% cold and 0.606755% at seal. The paid confidence ceilings peak at 4.982691% cold and 4.938783% at seal. The separate ordinary fraction upper is 1.857165% cold and 0.725943% at seal. The confidence statement is per fixed exogenous query and head with the ideal Li marks and independent finite field and audit draws. These are fixed reproducible simulations, and the dense observer verifies their actual words. [Quantitative word checks](../aggregate/word-check/word-bounds.json) · [Native development receipt](65536-all-packed.json)

## Publication and when the change pays

Across the two development calls and all three seals, fused K publication is 13,017,344 B. Joint query plus fused K/V publication saves **1,995,520 B** against signed selective and **2,344,832 B** against split. The comparator convention excludes old directory rereads for signed and split and includes the packed candidate's own 256 B of rereads. Adding the comparator rereads gives savings of 1,996,288 and 2,345,472 B. Common V and norm publication are billed on all three layouts. Fused publication assumes the rank writer and exact encoder share arriving keys. One separate cold input pass of 16,646,144 B erases these gains. The standalone research programs build the two roots and the packed backing in separate stages. Root construction still processes 30,018,633,728 row-frequency pairs at 64K. [Independent lifecycle calculations](../review/rank/independent-ledger.json)

Both intermediate seals require dense completion. The four-call development lifecycle costs 45,978,368 B extra against signed and 47,583,744 B extra against split. The explicitly forced fallback pays 11,982,208 B K including sunk root reads, plus all visible V and the norm. Under RULER-only calibration on the same layer and group, three of twelve calls issue. Only the final 64K seal beats split query K+V. This calibration transfer includes development-related captures and differs from the separate 22-call PG-19-window holdout. [16K](16384-ruler-packed.json) · [32K](32768-ruler-packed.json) · [64K](65536-ruler-packed.json) · [Retargeted interior-seal controls](../interior-seals/README.md)

The valid sparse replay charges the paid retained rank, its bitset, the two addressed arenas, chronological appends, exact suffix, current root and marked V. The layout needs an explicit update policy if the accumulated tail grows. The separate conditional growing-cache proof applies to the common root, pivot, original marks and word guard with a prescribed sink profile and widened representation. A second replay feeds its four 8K to 64K BF16 snapshots through the exact same rank arena reader. Each snapshot pays 2,833,792 B of K, 16,384 B of V and the 128 B norm and stops at level 13 on each head. The published K grows from 2,977,152 B to 17,718,144 B. All four snapshots emit the same checked FP32 vector. [Packed growth receipt](packed-growth.json) At fixed finite logit range the same \(B<1\) pivot certificate cannot prove sparse issuance for an unbounded complement. [Growth conditions and finite-prefix evidence](../aggregate/growth.md)

## Reproduce

Generate each root with the [root commands](../aggregate/protocol.md#reproduction). Set K_ROOT_OUTPUT to the generated root directory and pass K_ROOT_LENGTH and K_ROOT_CAL matching that run. In the existing research checkout set P to this directory and ROOT_PACKET to the sibling aggregate directory. Use the same config, capture and pinned Python as the root writer. The rank replay consumes those on-disk Fourier blobs, compares ports of the exact word path against their frozen hashes, and uses the captured split ledger after the paid calls.

~~~sh
rtk proxy "$PY" -B "$P/packed_root.py" "$ROOT_PACKET" \
    "$ROOT_PACKET/receipts/matched-seals.json" "$OUT/repacked.json"
~~~

Use the same generated seed library and environment to run the separately priced growing-prefix fixture.

~~~sh
rtk proxy "$PY" -B "$P/packed_growth.py" "$ROOT_PACKET" "$OUT/packed-growth.json"
~~~
