# Independent check of the rolling value reader

The nested reader used fewer modeled bytes on every one of 256 full-stack Qwen2.5-1.5B decode invocations, including both PG-19 books and both RULER seeds. This check gave the complete reader the smaller of two value encodings independently on every sealed tile. Both encodings return the exact same 4.9%-budget value vectors. On the frozen 896-byte certificate layout, 25 of 28 layers had negative paired p95 in both workloads. Packing the same certificate fields into a 784-byte stride increased the count to 27. The remaining exception was PG-19 layer 0. [Frozen-layout totals](summary-896.json) · [Contiguous-layout totals](summary-784.json)

| Candidate certificate stride | Both-workload layers | PG-19 stack paired p95 | RULER stack paired p95 | All 256 invocations, total delta |
| --- | ---: | ---: | ---: | ---: |
| 896 B, frozen | 25/28 | −14,819,840 B | −17,211,136 B | −6,078,795,904 B |
| 784 B, subsequent layout | 27/28 | −16,418,304 B | −18,795,264 B | −6,489,916,544 B |

The paired full-stack p95 pooled over both workloads was −1.626 percentage points of raw KV bytes for the frozen layout and −1.796 points for the contiguous layout. Each workload contributed two histories and 64 consecutive calls per history. As a separate measure, cold calls at individual layers had a positive p95 of 327,168 B and 214,016 B respectively. All 112 history/layer lifetime totals favored both candidate layouts over the complete reader. [Frozen per-invocation ledger](calls-896.json.gz) · [Contiguous per-invocation ledger](calls-784.json.gz)

## Which complete reader was compared

At seal, the complete reader can store the archived row-interleaved codes or concatenate the signed-magnitude prefix and full refinement banks. Each record, or each bank in the second format, chooses the smaller of a raw aligned block or a length-stamped zlib level-1 block. A 128-byte-aligned offset leaves seven low bits free in the original eight-byte directory entry. Two bits identify the format and two bits identify compression. A raw prefix's width tags determine its size. A compressed prefix's two-byte length stamp determines where the next bank begins. The complete reader pays the original directory size on reads and writes. [Independent writer and ledger](oracle_control.py)

Across 56,728 sealed tiles, the smaller-format choice selected 3,139 original records and 53,589 two-bank records, using the original record on ties. A third option grouped the two unpadded banks into one aligned block with a shared zlib restart. It yielded zero strict improvements. The verifier reconstructed all digit streams from the archived two's-complement records, compared each full reconstruction bitwise with the archived binary64 decode, serialized and reopened the chosen format, and regenerated the exact key-record sizes from the captured BF16 words. [Per-tile prices](wire-prices.json.gz)

The audit reconstructed all 14,336 group bills from 128-byte lines. It checked the selected prefix and refinement reads, complete reads, raw tails, all cold and append writes, new key and value payloads, directories, certificate fields, and fallback fields. The native panel had zero query fallbacks. For the contiguous layout, the reverse scan retains the single boundary line shared with the next tile. Its metadata read occupies the aligned union of the 784-byte records. At seal, the writer pays for every touched line and reads the old last line if it was partially occupied. All 48 separately supplied physical compact group receipts matched the recomputed bills, masks, output digests and six head bounds. [Native numerical and accounting checks](witnesses.json)

PG-19's frozen-layout p95 losses against the smaller-format control were 98,816 B at layer 0, 22,528 B at layer 4, and 11,008 B at layer 6. Contiguous fields gave +41,728 B, −34,048 B and −46,080 B respectively. RULER's contiguous layer-0 p95 was −147,968 B. The read/write ledgers establish modeled cache traffic on the captured BF16 operands. They cover four histories from one model and a common zlib level. [Per-workload and per-history details](summary-784.json)

## Returned vectors and decisions

For a sealed tile let the rows of `E` be original values minus coarse decoded values, `m` their exact mean, and `c` the stored center. For exact positive weights `w` of mass `Z` and any scalar `a`, the omitted weighted numerator equals `Z(m-c) + (E-1mᵀ)ᵀ(w-a1)`. The stored mean-error cap multiplies the tile's upper mass, and the operator-norm cap multiplies an upper bound on the Euclidean weight spread. Full tiles instead charge the sum of upper weights times each stored upper row error. These terms bound the coding error against the original BF16 values.

An individual two-row example has residuals `+a` and `−a` in one coordinate. Equal weights cancel the residual exactly. Weights 3 and 1 leave a numerator residual of `2a`. The centered matrix has norm `√2 |a|`, and the weight deviation from its mean has norm `√2`, so the spectral bound is attained.

The emitted numerator uses lower-endpoint weights. The weight-interval width times the decoded vector-norm cap pays for the gap to true weights, including the stored center on coarse tiles. Every term in the rounded numerator passes through a dot of at most 191 rows, or a 128-row sum and center product, followed by at most one addition per sealed tile. The Euclidean norm of their coordinatewise absolute sum is bounded by the sum of upper tile masses times the corresponding vector-norm caps. The frozen binary64 reduction slack covers those paths and the additive underflow allowance covers the supported reduction sizes. The directed product residual for the actual stored quotient and the denominator enclosure finish a bound on `||N−Zx||`. Dividing by the lower bound on `√(ZQ)` certifies relative error in weighted-RMS units. A final gate covers the whole result, including calls whose full-tile bound exceeded a running prefix target. [Frozen reader and encoder hashes](witnesses.json)

The independent numerical check used exact integer BF16 dots followed by 75-digit Decimal exponentials. Across four native calls, it reproduced the full six-head skip mask from the exact-weight version of the gate. All four emitted vector digests and selected head bounds matched the frozen receipts. Independent Decimal dense attention gave the following relative errors. [Numerical replay](verify_rolling.py) · [Full results](witnesses.json)

| Native call | Group/head within group | Coarse tiles | Decimal observed | Directed bound |
| --- | ---: | ---: | ---: | ---: |
| PG-19 15562, layer 0, offset 63 | 0/2 | 70/254 | 0.00738618 | 0.04510236 |
| PG-19 30752, layer 13, offset 31 | 1/4 | 105/255 | 0.00399145 | 0.02005666 |
| RULER 39, layer 27, offset 63 | 1/0 | 217/250 | 0.00160678 | 0.04844365 |
| RULER 75, layer 7, offset 63 | 0/3 | 205/254 | 0.00165649 | 0.02005606 |

For three tiles at each of the four sites and every tile of a 448-row synthetic case, exact integer arithmetic checked every stored lower energy, upper row error, mean residual bound, and squared spectral bound against the maximum absolute row sum of the exact centered Gram matrix. The synthetic case exercised both zero-magnitude bins, skipped two of three tiles, and passed the Decimal dense-output check on all six heads. Quantized integer zero takes the positive sign. With a six-bit source code and a four-bit prefix, zero therefore reconstructs to +1.5 scale in coarse mode and exactly zero in full mode. [Synthetic fixture and exact checks](verify_rolling.py)

The zero-signal fixture used the integrated fallback and charged the unsuccessful key, value and certificate passes plus a 41,472-byte complete split reread. A second fixture supplied a common dot-product offset of 2¹²⁰ and a 128-unit difference on one row. Its complete fallback used the exact-integer score retry and charged another 49,920 key bytes and 16,640 value bytes. Its Decimal relative error was below 4.47 × 10⁻⁸. The benchmark's ordinary binary64 dense observer rounds all those scores equal and would reject this particular result. Its reference component is 0.00520833, while Decimal gives 0.99767437. The standalone interval reader and the independent high-precision replay cover this observer boundary. [Fallback ledger and observer regression](verify_fallback.py) · [Fixture results](witnesses.json)

## Reproduction

Start from repository revision `daa7366` and the frozen reader `da41da79521dd18018c56cd134f56d1c2c97845621ef8c118fc1193c4a5e876b` with encoder `c53e6dce118752973cf17eaa44ad8226092871f9eb27f2a17425b49c69aaec52`. The scripts take the repository checkout, directory containing the frozen Python sources, writable scratch directory, captured tapes and published primary receipts as explicit paths. The replay used Python 3.12 and NumPy 2.5.5. [Source and result checksums](SHA256SUMS)

```sh
rtk proxy "$python_bin" -B "$review/oracle_control.py" "$repo" "$frozen" "$work" "$captures" "$work/prices" "$primary" --jobs 4
rtk proxy "$python_bin" -B "$review/oracle_control.py" "$repo" "$frozen" "$work" "$captures" "$work/prices" "$primary" --summary-only --metadata-stride 784 --physical-receipts "$compact_samples"
rtk proxy "$python_bin" -B "$review/verify_rolling.py" "$repo" "$frozen" "$work" "$work/synthetic.json"
rtk proxy "$python_bin" -B "$review/verify_fallback.py" "$repo" "$frozen" "$work"
rtk proxy "$python_bin" -B "$review/verify_rolling.py" "$repo" "$frozen" "$work" "$work/native.json" --captures "$captures" --case pg19-test-15562-32768 --layer 0 --offset 63 --group 0 --head 2 --receipt "$primary/pg19-test-15562-32768-L00.json.gz"
```

The remaining three high-precision checks use the case, layer, offset, group and head listed in the table. Supply the matching primary receipt for each case and layer. The strongest complete format and the contiguous layout were examined after the primary reader was frozen.
