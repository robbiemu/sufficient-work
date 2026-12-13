# Append-only fine cells on consecutive decoder calls

**The fixed quadratic reader used 11,358,848 fewer backing bytes (6.03%) for ordinary attention and 528,512 fewer (0.26%) for 5%-RMS attention than immediately append-compressed full K.** These are construction-from-empty plus sixteen cold two-head calls at each of layers 0, 13 and 27. Immediate append full K was the cheapest registered fixed lifecycle control at both criteria. For RMS, the quadratic reader spent 5,025,024 more bytes on the cold calls. Its 5,553,536-byte construction saving covered that difference. Including the two earlier calls reverses the RMS comparison by 359,296 bytes. [Complete fixed-method bills](lifecycle.csv) · [Registered comparison](plan.md)

On each of 381 native seals, the writer constructed four self-describing alternatives from the same frozen 4-bit fine cells, inverted each and appended the smallest aligned frame. Each cold reader reconstructed the original fine view from the new descriptor, end offsets and frames. All 432 actual fine-backed decisions issued. Their 864 head results matched the archived retained orders, output words and integer gate quantities, and the dense checks passed. The primary sample comprises three related slices of one pinned teacher-forced CPython history. [Capture](../decode-workload/capture/manifest.json) · [Policy registration](registration.json) · [Decision checks](author-checks.json)

## Primary fixed-method comparison

Each column sums the same fixed method across the three layers, in bytes. Ordinary is the 1/40 omitted-mass criterion. RMS is the 5%-of-original-weighted-value-RMS criterion. All RMS methods pay 12,582,144 bytes for sealed original V acquisition and norm publication. Each full-K control uses the same complete original words and its frozen selective-V issuer. [Source, writer and control definitions](proof.md)

| Method | Ordinary build | Ordinary cold | Ordinary lifecycle | RMS build | RMS cold | RMS lifecycle |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Matched caps | 15,732,352 | 186,418,944 | 202,151,296 | 28,314,496 | 203,918,336 | 232,232,832 |
| Chord | 16,024,576 | 164,650,496 | 180,675,072 | 28,606,720 | 180,240,640 | 208,847,360 |
| Quadratic | 16,024,576 | 160,905,984 | **176,930,560** | 28,606,720 | 175,915,264 | **204,521,984** |
| Fine eager | 15,732,352 | 190,205,440 | 205,937,792 | 28,314,496 | 209,188,864 | 237,503,360 |
| Raw full K | 0 | 227,162,112 | 227,162,112 | 12,582,144 | 231,341,056 | 243,923,200 |
| Append full K, complete blocks | 21,578,112 | 166,711,296 | **188,289,408** | 34,160,256 | 170,890,240 | **205,050,496** |
| Append full K, frozen pool | 21,410,560 | 167,200,768 | 188,611,328 | 33,992,704 | 171,379,712 | 205,372,416 |
| Whole-prefix full K, seven layouts | 336,135,552 | **160,435,584** | 496,571,136 | 348,717,696 | **164,614,528** | 513,332,224 |
| Whole-prefix full K, native zlib or raw | 356,759,680 | 181,059,712 | 537,819,392 | 369,341,824 | 185,238,656 | 554,580,480 |

The seven-layout whole-prefix control had the lowest fixed cold-read sum. It used 470,400 fewer bytes than ordinary quadratic and 11,300,736 fewer than RMS quadratic over the long calls. Its repeated prefix construction appears separately in the table. Common K/V ingress adds 25,190,400 bytes to every fixed method and the combined Q inputs and FP32 outputs add 73,728. The fully inclusive quadratic totals are 202,194,688 ordinary and 229,786,112 RMS, versus 213,553,536 and 230,314,624 for immediate append full K. [Every cold call](calls.csv) · [All costs including common IO](lifecycle.csv)

| Layer | Criterion | Matched caps | Chord | Quadratic | Immediate append full K |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | Ordinary | 71,169,408 | 68,783,360 | 68,118,528 | **61,701,376** |
| 13 | Ordinary | 98,236,032 | 83,835,136 | 81,387,264 | **71,099,136** |
| 27 | Ordinary | 32,745,856 | 28,056,576 | **27,424,768** | 55,488,896 |
| 0 | RMS | 77,491,584 | 75,372,544 | 74,781,440 | **67,076,096** |
| 13 | RMS | 104,506,240 | 91,108,608 | 88,641,280 | **76,720,640** |
| 27 | RMS | 50,235,008 | 42,366,208 | **41,099,264** | 61,253,760 |

The previously identified post hoc combination of immediate append full K on layers 0 and 13 with matched caps on layer 27 uses 165,546,368 ordinary and 194,031,744 RMS bytes. These layer-specific choices beat fixed quadratic by 11,384,192 and 10,490,240 bytes, respectively. The registered endpoint fixes one method across all three layers. In cumulative long calls, ordinary fixed quadratic beat every registered control at counts 5 through 16. RMS did so at counts 5 through 8 and 11 through 16. The early results and the intervening losses matter for any workload with a different length. [Mixed-layer totals](heterogeneous.csv) · [Every cumulative checkpoint](cumulative.csv)

## Publication and decision effects

The two early calls use 31 fine blocks. The first long call already has 127, and the pool stays there for all sixteen long calls. The combined workload constructs those two observed views along one publication history. A long sequence spanning several live fine seals would test the small RMS margin under a growing pool.

At the 127-block pools, the entire new fine read costs 878,208, 1,090,176 and 1,090,432 bytes at layers 0, 13 and 27. Compared with the global snapshot, the new cold stream costs 31,872, 29,952 and 29,824 additional bytes per query. Across the 381 selected frames, 374 use compressed nibbles and seven use compressed planes. The 127 winners at each layer were chosen using aligned lengths, with a fixed tie order. The actual artifacts retain each frame's header, padding and bytes, plus the directory and descriptor at each queried prefix. [Layer 0 writer](results/writer-00.json) · [Layer 13](results/writer-13.json) · [Layer 27](results/writer-27.json)

Compared with the old requested-pool snapshot, the new writer saves 6,450,176 construction bytes across the three long pools. The sixteen cold calls per layer add 1,466,368 bytes, leaving 4,983,808 fewer lifecycle bytes. Compared with the old every-seal publication, the corresponding lifecycle saving is 401,153,408. Each of cap, eager, chord and quadratic receives exactly the same format-related changes at both criteria. Switching from matched caps to quadratic on the same representation saves 25,220,736 ordinary or 27,710,848 RMS lifecycle bytes. Switching from chord to quadratic saves 3,744,512 and 4,325,376, respectively. [Shared-format cancellation checks](author-checks.json) · [All construction line items](summary.json)

| Calls and criterion | Quadratic, old requested | Quadratic, old every seal | Quadratic, new append | Lowest fixed control with new append |
| --- | ---: | ---: | ---: | --- |
| Early two, ordinary | 11,224,320 | 34,299,776 | 9,694,848 | Raw full K · 7,419,904 |
| Early two, RMS | 15,341,824 | 38,417,280 | 13,812,352 | Raw full K · 10,876,160 |
| Long sixteen, ordinary | 181,914,368 | 578,083,968 | 176,930,560 | Immediate append K · 188,289,408 |
| Long sixteen, RMS | 209,505,792 | 605,675,392 | 204,521,984 | Immediate append K · 205,050,496 |
| All eighteen, ordinary | 189,186,176 | 583,817,344 | 182,709,248 | Immediate append K · 193,841,536 |
| All eighteen, RMS | 217,823,872 | 612,455,040 | 211,346,944 | Immediate append K · 210,987,648 |

At layer 27, zero-based position 16,384, the ordinary quadratic decision read 1,090,432 fine bytes, 32,896 spectral bytes, 514 original K rows (131,584 bytes) and 501 original V rows (128,256 bytes), totaling 1,383,168. Its fine read consists of a 128-byte descriptor, 1,024 directory bytes and 1,089,280 frame bytes. The complete frozen original output and both head gates agree with the earlier 1,353,344-byte global-format decision. [New decision](results/receipt-27.json) · [Global-format decision](../decode-workload/results/receipt-27.json)

## Temporary work and limits

The long pool reconstructs 1,105,536 legacy fine bytes, already included in the compact reader's named common buffers. Traced decode peaks at that pool ranged from 1,227,417 to 1,229,337 bytes across the three layers. Each writer fed 2,210,816 fine bytes into its two DEFLATE candidates across 127 seals and generated 4,421,632 canonical output bytes while checking all four candidates. Sampled original-K staging, fine sealing and frame encoding peaked at 509,568–510,126 allocated bytes. The separate spectral computation sampled 925,792–927,085. The frozen quadratic reader also recorded 13,574,514–23,895,273 private logical access bytes per long call and packed private peak payload bounds of 634,562–661,760 bytes. Its named common buffers were 7,297,106–7,433,688 bytes. The replay's distinct-original-row caches added 71,680–4,461,824 payload bytes across these calls. These measurements have different boundaries. The reader still scans all indexed rows, and the unchanged finite-width native guards may reject other inputs. Latency and physical accelerator traffic require an instrumented implementation. [Accounting boundaries and worked directory example](proof.md) · [Allocation samples and ranges](author-checks.json)

## Reproduction

The scripts use the prior deposited Q/K/V capture, Python 3.12.16, NumPy 2.3.5, zlib 1.3.2 and the existing C projection compiler. Commands below start at the repository root. The full deterministic cold receipts, writer receipts, archive files, CSVs, summary and fixture can be compared byte-for-byte. The allocation samples record the traced runtime's observations. The author checks contain their ranges. The hashes in both checksum files are relative to this directory.

~~~sh
set -eu
D=artifacts/kv-cache-reuse/li-k-search/append-fine
PY=../native-capture-venv/bin/python
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd "$D" && sha256sum -c dependencies.sha256 && sha256sum -c policy.sha256 && sha256sum -c SHA256SUMS)
"$PY" -B "$D/fixtures.py" --output "$T/fixtures.json"
cmp "$D/fixtures.json" "$T/fixtures.json"
for layer in 0 13 27
do
  "$PY" -B "$D/experiment.py" --layer "$layer" --output "$T/results"
done
"$PY" -B "$D/account_append.py" --receipts "$T/results" --output "$T"
"$PY" -B "$D/check_results.py" --root "$T" --receipts "$T/results" --output "$T/author-checks.json"
for file in calls.csv lifecycle.csv cumulative.csv heterogeneous.csv summary.json
do
  cmp "$D/$file" "$T/$file"
done
for layer in 00 13 27
do
  cmp "$D/results/receipt-$layer.json" "$T/results/receipt-$layer.json"
  cmp "$D/results/writer-$layer.json" "$T/results/writer-$layer.json"
  diff -rq "$D/results/layer-$layer" "$T/results/layer-$layer"
done
~~~

The alternate slot decoder and shared-cost checks can also be run directly on the deposited evidence. This command does not execute a model or rebuild the archive.

~~~sh
"$PY" -B "$D/check_results.py" --root "$D" --receipts "$D/results" --output "$T/author-checks-deposit.json"
cmp "$D/author-checks.json" "$T/author-checks-deposit.json"
~~~
