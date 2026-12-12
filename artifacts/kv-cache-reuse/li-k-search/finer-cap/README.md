# Full 8-bit coordinate caps on consecutive decoder calls

**An ordinary 8-bit cap beat the 4-bit quadratic certificate by 5,811,200 backing bytes (3.28%) for the ordinary target and 13,566,720 bytes (6.63%) for the RMS target.** It used the fewest cold bytes and the fewest construction-plus-cold bytes of the ten fixed methods on the sixteen long queries summed across layers 0, 13 and 27. The quadratic still had the lowest lifecycle total on layer 27 for both targets. The comparison uses one CPython teacher-forced history and a fixed choice across layers. Earlier four-bit and full-key outcomes motivated this post hoc baseline stress test. [Frozen design](plan.md) · [Registration](registration.json) · [Complete lifecycle table](lifecycle.csv)

Only one new attention reader was run. It indexes every sealed key coordinate with one byte, computes a bound for both native query heads, and purchases original K and V rows until the existing no-mark issuer can certify its output. Both criteria retain the original chronological tail. Ordinary attention certifies omitted mass at most 1/40. RMS attention certifies output error at most 5% of the original softmax-weighted value RMS. The two requests pay separate cold bills. [Exact support, stopping and issuance](proof.md) · [Pinned native Q/K/V capture](../decode-workload/capture/manifest.json)

## Sixteen consecutive long calls

The three-layer totals below include a complete construction from empty through each layer's last eligible block. Cold columns sum 48 calls per target. Each layer has 127 eligible blocks throughout its sixteen calls. Every RMS method pays 12,582,144 construction bytes for its original V reads and norm writes. The five full-key controls use their independently reproduced complete original K and exact-score selective-V issuer. The four-bit fine controls use the same append representation as the preceding experiment. [Source-by-source writer ledgers](summary.json) · [Each cold call](calls.csv) · [Full-key review](../review/decode-workload/review.md)

| Fixed method | Ordinary build | Ordinary cold | Ordinary lifecycle | RMS build | RMS cold | RMS lifecycle |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full 8-bit caps | 18,747,648 | **152,371,712** | **171,119,360** | 31,329,792 | **159,625,472** | **190,955,264** |
| Four-bit caps | 15,732,352 | 186,418,944 | 202,151,296 | 28,314,496 | 203,918,336 | 232,232,832 |
| Four-bit chord | 16,024,576 | 164,650,496 | 180,675,072 | 28,606,720 | 180,240,640 | 208,847,360 |
| Four-bit quadratic | 16,024,576 | 160,905,984 | 176,930,560 | 28,606,720 | 175,915,264 | 204,521,984 |
| Four-bit eager | 15,732,352 | 190,205,440 | 205,937,792 | 28,314,496 | 209,188,864 | 237,503,360 |
| Raw full K | 0 | 227,162,112 | 227,162,112 | 12,582,144 | 231,341,056 | 243,923,200 |
| Immediate append full K | 21,578,112 | 166,711,296 | 188,289,408 | 34,160,256 | 170,890,240 | 205,050,496 |
| Frozen-pool append full K | 21,410,560 | 167,200,768 | 188,611,328 | 33,992,704 | 171,379,712 | 205,372,416 |
| Whole-prefix full K, seven layouts | 336,135,552 | 160,435,584 | 496,571,136 | 348,717,696 | 164,614,528 | 513,332,224 |
| Whole-prefix full K, native zlib or raw | 356,759,680 | 181,059,712 | 537,819,392 | 369,341,824 | 185,238,656 | 554,580,480 |

The fine-frame streams add 48,244,736 cold bytes over four-bit quadratic under either target. Dropping the spectral reads saves 1,579,008 bytes. The eight-bit cap saves 27,770,880 original K bytes and 27,429,120 original V bytes for ordinary attention. Its RMS savings are 31,686,400 K and 31,269,120 V bytes. The new writer costs 2,723,072 more bytes than the quadratic writer. The fixed ordinary and RMS lifecycle savings against immediate append full K are 17,170,048 and 14,095,232 bytes. Common K/V ingress adds 25,190,400 bytes to each primary total and Q/output adds 73,728. The inclusive eight-bit totals are **196,383,488** and **216,219,392**. [Cost differences by component and layer](tradeoffs.csv) · [Inclusive totals](lifecycle.csv)

| Layer and target | Four-bit caps | Four-bit quadratic | Full 8-bit caps | Immediate append full K |
| --- | ---: | ---: | ---: | ---: |
| 0 · ordinary | 71,169,408 | 68,118,528 | **56,633,728** | 61,701,376 |
| 13 · ordinary | 98,236,032 | 81,387,264 | 72,658,816 | **71,099,136** |
| 27 · ordinary | 32,745,856 | **27,424,768** | 41,826,816 | 55,488,896 |
| 0 · RMS | 77,491,584 | 74,781,440 | **62,664,320** | 67,076,096 |
| 13 · RMS | 104,506,240 | 88,641,280 | 79,223,424 | **76,720,640** |
| 27 · RMS | 50,235,008 | **41,099,264** | 49,067,520 | 61,253,760 |

At layer 27, position 16,384, the ordinary eight-bit reader bought all 129 tail rows and one additional original K during maximum search. Both heads passed at that opening checkpoint. Their retained union contained 130 V rows. The complete bill was 2,193,920 bytes, including 2,127,360 index bytes. Four-bit quadratic bought 514 K and 501 V rows, read a 1,090,432-byte fine index and 32,896 spectral bytes, and totaled 1,383,168. The wider index alone exceeded that entire quadratic call. At the same position on layer 0, the eight-bit total was 3,433,600 bytes versus 4,434,944 for quadratic. [Layer 27 receipt](results/receipt-27.json) · [Layer 0 receipt](results/receipt-00.json) · [Four-bit example](../append-fine/README.md)

## Workload and mixed-layer sensitivity

| Phase | Eight-bit ordinary | Cheapest fixed ordinary | Eight-bit RMS | Cheapest fixed RMS |
| --- | ---: | --- | ---: | --- |
| Early two | 9,980,800 | Raw full K · 7,419,904 | 13,844,352 | Raw full K · 10,876,160 |
| Long sixteen | 171,119,360 | Eight-bit caps · 171,119,360 | 190,955,264 | Eight-bit caps · 190,955,264 |
| All eighteen | 176,516,864 | Eight-bit caps · 176,516,864 | 197,145,088 | Eight-bit caps · 197,145,088 |

From an empty store, raw full K won at cumulative long-call counts 1–4 for both targets. At ordinary count five, four-bit quadratic won. Eight-bit caps won at ordinary counts 6–16 and RMS counts 5–16. Across individual long layer/query calls, eight-bit caps beat four-bit quadratic on 31 of 48 under each target. These are repeated related queries from the same native history. [All cumulative checkpoints](cumulative.csv) · [Individual calls](calls.csv)

The previously reported post hoc combination of immediate append full K on layers 0/13 and four-bit caps on 27 used 165,546,368 ordinary and 194,031,744 RMS bytes. Replacing that layer-27 choice by eight-bit caps gives 174,627,328 and 192,864,256. Selecting the observed cheapest method in each layer gives eight-bit caps on 0, immediate append full K on 13 and four-bit quadratic on 27 for both criteria. Those lower envelopes total 155,157,632 and 180,484,224 bytes. The primary experiment tested a fixed method across layers. A routing result would require a prospectively specified choice and a new evaluation history. [All mixed-layer bills](heterogeneous.csv)

## Measurements and checks

All **108 two-head decisions** issued across the 54 layer/position pairs and two criteria. The 381 original-key seals produced 1,524 reversible candidate frames. Of the winners, 377 used row-major zlib and four used coordinate-major zlib. The 127-block cold indices cost 1,822,592, 2,124,160 and 2,127,360 bytes at layers 0, 13 and 27. The descriptor, occupied end-offset directory, selected headers, codec selectors and padding are included. Each layer's 127-block decode yields 2,145,792 canonical endpoint/code bytes. Each writer fed 4,291,584 bytes to its two compressors and checked 8,583,168 bytes of inverse output through that pool. [Layer 0 writer](results/writer-00.json) · [Layer 13 writer](results/writer-13.json) · [Layer 27 writer](results/writer-27.json)

The cold reader forms both heads' support on all 16,256 indexed rows of a long call, accounting for 4,161,536 row/head/coordinate terms. The 8-bit decoder's long-pool traced Python peaks were 2,228,670–2,231,862 bytes. Sampled seal-plus-encode peaks were 509,665–510,223 bytes. Inside the frozen cold routine through FP32 issuance, the first long requests had traced peaks of 19,532,416–51,965,483 bytes across layers and criteria. The RMS norm-wire read precedes this trace and diagnostic hashes follow it. Named query buffers ranged from 7,815,946 to 7,951,744 bytes over all long requests, and the additional distinct-row port cache payload ranged from 66,560 to 2,690,048 bytes. These measurements have different boundaries and include no accelerator timing. The wider codes reduce original accesses on this aggregate while retaining a linear index scan. [Layer 0 allocation samples](results/allocations-00.json) · [Layer 13](results/allocations-13.json) · [Layer 27](results/allocations-27.json)

The native harness checked every raw upper against the original dot, both acquired maxima, dense omitted mass and norm bounds, retained lower weights and the FP32 output words after issuance. A separate author check used prior review arithmetic with 224-bit directed exponentials, decoded the actual disk frames and rebuilt every candidate from original BF16 words. It tested 1,608,192 row/head supports once per query, 323,801 seed-or-all-purchased checkpoints and all 216 head outputs. It recovered the recorded K/V first-acquisition orders and head-specific retained orders byte-for-byte. Its largest RMS-target error upper was 0.01813997 of original weighted value RMS. The source and numerical deposit had a separate seal before the requested fresh review. [Author check](check8.py) · [Layer 0](results/author-check-00.json) · [Layer 13](results/author-check-13.json) · [Layer 27](results/author-check-27.json) · [Evidence seal](evidence.sha256)

## Reproduction

From the repository root, use Python 3.12.16, NumPy 2.3.5 and zlib 1.3.2 to match archived codec bytes. Keep assertions enabled. The commands use the deposited native arrays and run from an empty temporary output directory. The checksum lists have paths relative to this **finer-cap directory**. Native measurements and the account tables replay deterministically. Allocator samples describe the particular execution.

~~~sh
set -eu
D=artifacts/kv-cache-reuse/li-k-search/finer-cap
PY=../native-capture-venv/bin/python
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd "$D" && sha256sum -c dependencies.sha256 && sha256sum -c policy.sha256 && sha256sum -c audit-dependencies.sha256 && sha256sum -c evidence.sha256 && sha256sum -c SHA256SUMS)
"$PY" -B "$D/fixtures.py" --output "$T/fixtures.json"
cmp "$D/fixtures.json" "$T/fixtures.json"
for layer in 0 13 27
do
  "$PY" -B "$D/run_native.py" --layer "$layer" --output "$T/results"
  label=$(printf '%02d' "$layer")
  "$PY" -B "$D/check8.py" --layer "$layer" --receipts "$T/results" --output "$T/results/author-check-$label.json"
  cmp "$D/results/author-check-$label.json" "$T/results/author-check-$label.json"
  cmp "$D/results/receipt-$label.json" "$T/results/receipt-$label.json"
  cmp "$D/results/writer-$label.json" "$T/results/writer-$label.json"
  diff -rq "$D/results/layer-$label" "$T/results/layer-$label"
done
"$PY" -B "$D/account8.py" --receipts "$T/results" --output "$T"
for file in calls.csv lifecycle.csv cumulative.csv heterogeneous.csv tradeoffs.csv summary.json
do
  cmp "$D/$file" "$T/$file"
done
~~~
