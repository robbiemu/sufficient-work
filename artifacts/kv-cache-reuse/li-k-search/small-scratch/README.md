# Compact aggregate certificates on the Alice native capture

A 17-byte per-row, per-head record preserves the source-byte savings of the earlier 32-bin certificate on this development capture. The quadratic reader uses fewer cold source and index bytes than the matched no-mark cap reader, the previous 32-bin no-mark reader and the frozen eager reader on **all 12 ordinary calls and all 12 value-aware calls**. Against the stronger seven-format lossless whole-K reader as well, it wins **six of 12 under each contract**. Its additional named buffer ceiling at the long prefix is 634,562 B for ordinary mass and at most 661,762 B for value-aware RMS. The earlier two-head bin table alone occupied 8,843,264 B. The ordinary and value-aware calls have separate stopping and original V acquisition decisions.

Over all 12 requests, the seven-format whole-K reader uses 533,376 fewer cold bytes for ordinary mass and 1,463,168 fewer for value-aware RMS than the quadratic reader. The layer-0 requests and both long layer-13 requests account for the quadratic reader's six losses under each contract. This is an Alice development observation on one native two-head group of Qwen3-0.6B. The registered query still touches every sealed row and the writer still performs dense matrix products. [Registered plan](plan.md) · [Full comparison ledger](costs.json)

## Bounds and decisions

The same 128-row writer publishes one signed 128-coordinate residual mean and one certified radius. Its query-dependent energy budget bounds the sum of squared scalar score residuals of unknown rows. Buying an original K subtracts its exact squared residual separately for both heads. The **chord** arm interpolates between each row's known proxy ticket and its paid support cap, then uses Cauchy–Schwarz on all remaining slopes. The **quadratic** arm also bounds each exponential with its own linear and quadratic coefficients. Four fixed energy prices turn each row's possible increase into four additive upper bounds. A K purchase updates one block's totals from that row's proxy, baseline, paid cap and exact dot. Both arms intersect with independent caps and use identical probe and value selection policies. [Proof and arithmetic](proof.md) · [Packed implementation](compact.py)

The matched cap control reproduces every prior no-mark K/V union, head stopping point, retained ID order, original FP32 output digest and cold bill. Each new reader's receipt contains the exact 128 little-endian FP32 words for each head, the SHA-256 of the paid original K and V in ID order, all issuer inputs and dense postdecision checks of the omitted ticket bounds. All 24 quadratic value-aware head outputs pass the original attention-weighted RMS criterion. In the four-row exact fixture, a squared budget of one gives a worst completion of 20 and certified bounds of 30, 32 and 64 for quadratic, chord and independent caps. When every row can attain its cap, all three give 64. A finite BF16 regression also demonstrates fail-closed behavior outside the expanded exponential table's domain. [Fixtures](fixtures.json) · [Layer 0](receipt-00.json) · [Layer 13](receipt-13.json) · [Layer 27](receipt-27.json)

## Complete cold calls

Positive savings in the two rightmost pairs mean fewer bytes for the quadratic call. The whole-K comparator selects its smallest complete lossless frame across seven registered transforms, then pays the same full-score issuer's optional norms and selected original V. It was added as an external Alice-only comparison after this node fixed the reader policy. Native query and two FP32 outputs are 512 B and 1,024 B respectively under every method and can be added to every column. The registered source bill counts the actual selected packed fine index, spectral and norm channels where required, and the original K/V unions.

| Layer | Rows | Quadratic ordinary B | Quadratic RMS B | Saved vs seven-format K, ordinary B | Saved vs seven-format K, RMS B | Saved vs matched caps, ordinary B | Saved vs matched caps, RMS B |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4,097 | 909,824 | 951,552 | −93,568 | −122,240 | +214,016 | +214,528 |
| 0 | 4,098 | 1,348,352 | 1,464,576 | −320,384 | −384,896 | +237,312 | +222,720 |
| 0 | 16,385 | 5,073,920 | 5,459,712 | −1,493,120 | −1,708,672 | +155,008 | +150,144 |
| 0 | 16,386 | 5,075,456 | 5,416,448 | −1,417,472 | −1,579,520 | +280,960 | +280,448 |
| 13 | 4,097 | 653,056 | 672,768 | +141,056 | +139,776 | +250,624 | +249,344 |
| 13 | 4,098 | 846,592 | 868,864 | +19,072 | +20,864 | +184,576 | +186,880 |
| 13 | 16,385 | 3,987,072 | 3,881,856 | −548,864 | −436,224 | +863,872 | +799,616 |
| 13 | 16,386 | 4,265,344 | 4,230,272 | −635,776 | −574,080 | +666,496 | +632,192 |
| 27 | 4,097 | 340,480 | 384,512 | +426,752 | +390,656 | +70,912 | +163,072 |
| 27 | 4,098 | 414,720 | 570,368 | +352,896 | +221,824 | +242,176 | +316,416 |
| 27 | 16,385 | 1,372,416 | 1,704,192 | +1,534,976 | +1,267,456 | +268,160 | +342,656 |
| 27 | 16,386 | 1,410,816 | 1,684,736 | +1,501,056 | +1,301,888 | +318,080 | +401,280 |

| Reader | Sum of 12 ordinary calls, B | Sum of 12 RMS calls, B | Ordinary wins vs 32-bin | RMS wins vs 32-bin | Ordinary / RMS wins vs seven-format whole K |
|---|---:|---:|---:|---:|---:|
| Matched caps | 29,450,240 | 31,249,152 | 0 | 0 | 4 / 3 |
| Previous 32-bin no-mark reader | 27,045,632 | 28,748,032 | — | — | 5 / 5 |
| Chord | 26,076,928 | 27,720,960 | 12 | 12 | 6 / 6 |
| Quadratic | 25,698,048 | 27,289,856 | 12 | 12 | 6 / 6 |
| Seven-format whole K plus selected V | 25,164,672 | 25,826,688 | — | — | — |

The quadratic arm also costs less than the chord arm on each individual call. At layer 27 and 16,385 rows, it buys 531 original K and 528 original V for ordinary mass, and 1,116 K and 1,112 V for RMS. At layer 0 and the same length it buys 8,086 K and 8,076 V for ordinary mass, and 8,778 K and 8,764 V for RMS. Full K has a better compression and value-selection tradeoff at the latter call. [Alice-only seven-format control](../review/root-aggregate-controls/alice-only-codecs.json)

## Query scratch and traffic

The 16,385- and 16,386-row calls have 16,256 sealed rows. The two-head proxy and baseline array occupies 552,704 B. The quadratic persistent row/block state and running totals occupy 587,266 B for ordinary mass and 612,432–614,466 B for RMS. Setup adds a 43,008 B one-sided exponential table, a 2,048 B current-block projection, a possible 2,048 B contiguous span copy and 192 B of C tile accumulator/weight payload. The table and projection have setup lifetime. Fixed-width state updates check every packed integer. The new projection performs 4,161,536 integer multiply-accumulates at the long prefix.

| Long-prefix quantity across the six Alice requests | Ordinary quadratic | RMS quadratic |
|---|---:|---:|
| Additional named materialized buffer ceiling | 634,562 B | 659,728–661,762 B |
| Additional logical data-array accesses, including setup and shared input rereads | 14,008,311–18,509,326 B | 15,153,739–23,682,778 B |
| Temporary field marshaling fill and read if placed in backing | 10,870,472–18,344,776 B | 11,661,162–25,902,798 B |
| Prior no-mark 32-bin active table reads alone | 37,231,088–396,948,368 B | 51,404,464–421,139,232 B |

The materialized-array account charges zero fills, proxy/baseline/field accesses, block record reads and writes, exponent-factor table writes and digit reads, both setup passes where used, common cap/support/norm rereads, projection buffers, decoded planes and running totals. A second column in the JSON prices filling and consuming the temporary field encodings and slices. An additional deliberately all-spilled calculation puts every C tile scalar load/store on backing throughout projection, adding 104,558,592 B at the long prefix. Arithmetic register accesses, compiler spills, allocator/bytecode traffic and physical cache-line behavior depend on the runtime and memory hierarchy. The byte ledgers describe explicit payload accesses under their stated placements. If every additional materialized-array access is charged to backing while common working storage stays local, **the quadratic reader loses to matched caps on all 24 calls**. The reduced certificate capacity alone establishes no whole-kernel bandwidth or latency result. [Per-array counters in the receipts](receipt-27.json) · [Spill sensitivity](costs.json)

The common reader also keeps its native score and ticket arrays, decoded index, V staging, optional norms, ordering, and native 160-bit exponent cache. At 16k, named common numeric buffers amount to 7.30–7.43 MB before Python object or transient issuer storage. A second execution traced **all 72 complete cold queries** from before packed-index preparation to after issuing both FP32 outputs, excluding the capture, index writer and subsequent dense observer. Its decisions, original words and source bills reproduce the untraced execution exactly. Quadratic query peaks over all lengths range from 5,725,365 to 76,336,013 B for ordinary mass and 6,232,749 to 80,650,215 B for RMS. Independent fresh-process runs, including all writer preparation, six call variants, source validation and dense audits, peaked at 206,000–213,916 KiB of RSS. The packed ceiling applies only to the certificate's additional named buffers. [Whole-query profiles](memory-profiles.json) · [Process profile](measure_rss.py)

## Publication

The certified spectral writer is identical in all bytes to the earlier fine-cell writer on every prefix. The extra published fields occupy 8,192 B at 4k and 32,896 B at 16k. Through 127 seals they add 97,408 B of publication reads and writes to the common fine-index writer. Each seal uses 4,194,304 integer multiply-accumulates in two dense matrix products, giving 532,676,608 per layer history, and a measured maximum of 926,304 B of temporary storage excluding the prepaid K packet. The shared raw-K refetch through the last seal is 4,161,536 B per layer. The optional value-norm source and publication bill is 4,194,048 B per layer for RMS. All methods share 8,389,632 B of original raw K/V appends. [Frozen writer implementation](../aggregate-mass/writer_costs.py)

Publication plus the four cold calls under the two-requested-pool snapshot schedule gives the following backing bytes, before adding those common raw appends. The seven-format control is charged the read of original K and the write of the selected frame at each of its four requested lengths. This gives it optimistic publication costs because evaluating its other candidate transforms may also use scratch and bandwidth.

| Layer | Quadratic ordinary | Raw full K ordinary | Seven-format full K ordinary | Quadratic RMS | Raw full K RMS | Seven-format full K RMS |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 20,303,488 | 12,911,872 | 26,228,736 | 25,382,272 | 17,519,872 | 30,836,736 |
| 13 | 17,844,992 | 11,804,928 | 26,624,768 | 21,940,736 | 16,075,520 | 30,895,360 |
| 27 | 11,639,936 | 10,625,024 | 25,057,792 | 16,639,360 | 14,990,592 | 29,423,360 |

The raw full-K control wins each four-query comparison after including construction. Rewriting the globally compressed fine index at every seal increases the quadratic four-query totals to 146.4–153.8 MB for ordinary mass and 151.5–157.9 MB for RMS. All schedules and every control are preserved in the machine-readable ledger. [Writer and four-query bills](costs.json)

## Reproduction

Use a little-endian Linux host with Python, NumPy, a C99 compiler named `cc`, and the repository's pinned native data. The driver builds the fused decoder into a temporary directory. Leave Python assertions enabled for the reused frozen readers. From this directory run the following commands. `--baseline-dir` can be omitted to build the frozen comparators under the result directory. The explicit manifest digest, model revision, source array hashes, geometry and comparator identity are validated before issuing results. A different panel requires its own explicit digest. Only the Alice digest activates the historical Alice 32-bin overlay.

```bash
sha256sum -c SHA256SUMS
sha256sum -c dependencies.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python fixtures.py > /tmp/compact-fixtures.json
cmp /tmp/compact-fixtures.json fixtures.json
for layer in 0 13 27; do
  python screen.py --capture ../native-screen/capture \
    --manifest-sha256 a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686 \
    --baseline-dir ../local-envelope --layer "$layer" --output-dir /tmp/compact-replay
done
for label in 00 13 27; do cmp "receipt-$label.json" "/tmp/compact-replay/receipt-$label.json"; done
python costs.py --output-dir /tmp/compact-replay
cmp costs.json /tmp/compact-replay/costs.json
```

For whole-query allocations repeat the three `screen.py` invocations with `--trace`, then run `python costs.py --profile-dir /tmp/compact-replay --output-dir /tmp/compact-replay`. Hardware and allocator versions can alter peak readings. `measure_rss.py --layer 27 --output /tmp/compact-rss.json` runs a fresh process measurement and compares its full receipt with the deposited one. The registered plan, policy source, primary proof and exact decisions have separate hashes. [Policy fingerprint](policy.sha256) · [Primary evidence fingerprint](primary-evidence.sha256)
