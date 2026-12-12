# Native attention queries across two publication boundaries

**The 8-bit cap used the fewest backing bytes of the five fixed methods at both accuracy targets across the 32 new query positions.** Summed over three layers, construction from empty plus all cold reads cost **300,381,440 B** for ordinary attention and **328,256,000 B** for RMS-certified attention. Four-bit quadratic cost 313,620,992 B and 354,202,624 B. The 8-bit savings were **13,239,552 B (4.22%)** and **25,946,624 B (7.33%)**. The eight-bit method also won each complete 16-query burst at both targets. [Registered plan](plan.md) · [Complete lifecycle table](lifecycle.csv) · [Per-query bills](calls.csv)

The previously selected layer mapping used 8-bit caps on layer 0, immediate append full K on layer 13 and four-bit quadratic on layer 27. Frozen before acquiring these queries, it cost **286,821,248 B** ordinary and **325,569,408 B** RMS. It saved 13,560,192 B and 2,686,592 B against the best fixed method, even though the old layer-13 choice had become more expensive than the eight-bit cap. The mapping uses the old 16 queries for selection and two later bursts on the same dense trajectory for evaluation. [Earlier layer choices](../finer-cap/heterogeneous.csv) · [Prospective registration](registration.json)

## Construction and cold reads on 32 new queries

Each entry sums 32 separately cold two-head decisions per layer across layers 0, 13 and 27 of Qwen3-0.6B, group 0. Ordinary calls certify omitted mass at most 1/40. RMS calls certify output error at most 5% of the original softmax-weighted value RMS. Construction includes all eligible seals from empty, the quadratic spectral writer, and the original V reads and norm publication for each RMS method. Whole-prefix full K publishes a newly chosen seven-layout frame for each counted query.

| Method | Ordinary build | Ordinary cold | Ordinary build + cold | RMS build | RMS cold | RMS build + cold |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8-bit cap | 19,040,768 | 281,340,672 | **300,381,440** | 31,821,056 | 296,434,944 | **328,256,000** |
| 4-bit quadratic | 16,275,200 | 297,345,792 | 313,620,992 | 29,055,488 | 325,147,136 | 354,202,624 |
| Immediate append full K | 21,745,024 | 323,668,992 | 345,414,016 | 34,525,312 | 332,136,192 | 366,661,504 |
| Whole-prefix full K, seven layouts | 677,094,784 | 310,579,584 | 987,674,368 | 689,875,072 | 319,046,784 | 1,008,921,856 |
| Raw full K | 0 | 445,058,048 | 445,058,048 | 12,780,288 | 453,525,248 | 466,305,536 |
| Preselected layer mapping | 19,000,192 | 267,821,056 | **286,821,248** | 31,780,480 | 293,788,928 | **325,569,408** |

The common input/output bill adds 25,471,488 B for the original K/V ingress through 16,583 rows in three layers and 147,456 B for Q and FP32 outputs at the requested positions. Including both gives 326,000,384 B ordinary and 353,874,944 B RMS for fixed 8-bit caps. The corresponding routed totals are 312,440,192 B and 351,188,352 B. All figures measure the serial backing-transfer model with 128-byte lines. [Build components](build-ledgers.json) · [Definitions and separate working storage](accounting.md)

The eight-bit frames cost 97,240,064 B more cold than the four-bit frames across the primary interval for either target. Eight-bit caps saved 3,185,664 spectral-read bytes. Original K and V purchases fell by 55,320,064 B and 54,739,456 B for ordinary, or 61,660,416 B and 61,106,176 B for RMS. The eight-bit writer cost 2,765,568 B more. Immediate append full K exceeded the fixed eight-bit total by 45,032,576 B ordinary and 38,405,504 B RMS. Whole-prefix construction alone acquired 405,786,624 original K bytes and wrote 271,308,160 selected aligned bytes. [Two-head source receipts](results/layer-13/fine/receipt.json) · [Full-K writer example](results/layer-13/full/writer.json)

## Which results survived the two seals

The new zero-based positions are 16,439–16,454 and 16,567–16,582. Fine block 128 first becomes eligible at position 16,447, and fine block 129 first becomes eligible at 16,575. Each burst therefore has eight pre-seal and eight post-seal queries. The first seal fills the eighth 128-byte directory line. The second opens a ninth. Immediate full K publishes block 129 between the bursts, at 16,512 causal rows. Each phase below pays its own complete from-empty construction once. [Measured boundary transfers](boundaries.json) · [All phase, layer and criterion totals](lifecycle.csv)

| Requested interval | Fixed 8-bit ordinary | Preselected ordinary | Fixed 8-bit RMS | Preselected RMS |
| --- | ---: | ---: | ---: | ---: |
| First 16-query burst | 161,223,424 | 151,913,472 | 180,668,160 | 178,184,704 |
| Second 16-query burst | 158,052,608 | 153,762,176 | 179,163,648 | 178,920,320 |
| Primary 32-query interval | 300,381,440 | 286,821,248 | 328,256,000 | 325,569,408 |
| Earlier 16 plus new 32 | 452,753,152 | 423,213,952 | 487,881,472 | 474,706,560 |

The earlier long queries end at 16,399. There are 39 unqueried positions before the first new burst and 112 between the new bursts. Construction admits their rows at the correct chronological seals. The combined 48-query view reuses only verified old per-call receipts and charges append construction once through the final cut. Across the primary cumulative curve, raw full K won fixed-method counts 1–3 for both targets. Four-bit quadratic won ordinary counts 4–8. The eight-bit cap won ordinary counts 9–32 and RMS counts 4–32. The preselected mapping beat all five fixed methods at counts 4–32 under both targets. [Cumulative checkpoints](cumulative.csv) · [Verified old words and token overlap](overlap.json)

The half-bursts delimit that result. For the first eight ordinary calls, quadratic cost 88,230,400 B against 88,502,272 B for cap8. For the eight RMS calls from the second seal, the fixed eight-bit method cost 103,688,960 B against 104,299,392 B for the mapping. On the complete second burst the mapping's RMS advantage over fixed eight-bit caps was 243,328 B. [Eight-query intervals](lifecycle.csv)

| Layer and target, 32 calls | 8-bit cap | 4-bit quadratic | Immediate append full K | Whole seven | Raw full K |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0, ordinary | **105,238,016** | 128,331,264 | 115,841,664 | 316,473,600 | 154,049,280 |
| 13, ordinary | **115,428,992** | 127,982,848 | 124,276,352 | 345,376,512 | 153,747,200 |
| 27, ordinary | 79,714,432 | **57,306,880** | 105,296,000 | 325,824,256 | 137,261,568 |
| 0, RMS | **113,252,096** | 137,353,984 | 122,444,928 | 323,076,864 | 160,652,544 |
| 13, RMS | **121,028,736** | 134,214,144 | 129,682,816 | 350,782,976 | 159,153,664 |
| 27, RMS | 93,975,168 | **82,634,496** | 114,533,760 | 335,062,016 | 146,499,328 |

The old choice of append full K on layer 13 added 8,847,360 B ordinary and 8,654,080 B RMS against using the eight-bit method there. Its layer-27 quadratic choice saved 22,407,552 B and 11,340,672 B against eight-bit. Layer 0 used the same method in both comparisons. This decomposition accounts for the mapping's smaller aggregate RMS margin. [Per-layer and routed bills](lifecycle.csv)

At layer 27, position 16,574, the eight-bit ordinary query paid 1,024 B for its directory, 2,142,976 B for frames, and 192 original K and 192 original V rows. Including the descriptor, it cost 2,242,432 B. At 16,575, the directory grew to 1,152 B and the frames to 2,159,744 B. The compulsory tail shrank from 191 to 64 rows. The reader bought 71 K and 71 V rows, yielding 2,197,376 B. Four-bit quadratic moved from 1,279,872 B to 1,444,352 B across the same adjacent queries. Its original K purchases rose from 296 rows to 594. Both queries and the published state change at this boundary, so these bills alone cannot isolate a causal effect of the seal. [Exact source breakdown and head outputs](results/layer-27/fine/receipt.json)

## Native provenance, verification and working storage

The capture replayed the same four-thread CPU BF16 SDPA model snapshot, fixed tokenizer, 140,294-byte CPython 3.12.0 source text and dense teacher-forced forward chunk boundaries through 16,400 rows. All 16,400 earlier token IDs, all earlier K/V words at the three sampled layers, and both heads at all 18 earlier Q positions in every sampled layer matched bit-for-bit. The deposit contains all 16,583 token IDs and original K/V rows and all 50 captured singleton Q positions, including the 32 new ones. The old 8-bit and 4-bit implementations and their earlier independent reviews are explicitly reused. The new full-K adapter runs the preceding review's strict seven-layout codec and unchanged selective-V numerical issuer separately for all three representations and both targets. [Capture manifest](capture/manifest.json) · [Pinned dependencies](dependencies.sha256) · [Prior 8-bit review](../review/finer-cap/review.md) · [Prior four-bit/full-K review](../review/append-fine/review.md)

All **960 new two-head decisions** issued. The postdecision archive replay checked both retained orders and recomputed all **245,760 FP32 words** from original V and directed exact-score tickets. The largest original dense omitted-fraction upper bound for ordinary calls was 0.024999913. For RMS calls the largest original-RMS error upper was 0.02141479. The eight-bit observer tested 3,145,728 row/head supports once per new layer/query. Every applicable fine or immediate full-K writer published 129 blocks per layer. The writers strictly inverted 1,548 candidates for each fine format, 2,709 complete full-K block candidates and 672 whole-prefix candidates. The self-contained delivery bundles reproduced all 96 measured whole-prefix files byte-for-byte. A second extraction ran in a sparse directory holding only the two scripts, the two pinned codec sources and the three bundles. [Execution and verification counts](execution.json) · [Standalone transport check](transport-check.json) · [Layer 0 postdecision replay](results/layer-00/author-check.json) · [Layer 13](results/layer-13/author-check.json) · [Layer 27](results/layer-27/author-check.json)

Each target's 8-bit calls evaluated 402,653,184 coordinate/head terms. Its named common buffer capacity ranged from 7,832,776 B to 8,053,302 B, with 33,280–2,875,648 B of separate original-row cache payload. Quadratic used 7,314,576–7,527,118 B of named common capacity, 634,562–671,436 B of private peak capacity and 56,064–4,381,184 B of original-row cache payload. Its private logical accesses totaled 1,523,062,425 B ordinary and 1,798,388,603 B RMS. The full-K issuer materialized 16,834,560–16,980,992 B of int64 K per call and 789,120–795,984 B of score and ticket tables. These are separately scoped implementation quantities. The tested reader still scans its indexed prefix. Hardware latency, closed-loop generation and independent-corpus generalization remain open. [All 960 resource rows](resources.csv) · [Allocation samples and boundaries](accounting.md)

## Reproduction

From the repository root, the following commands verify the author seals and reconstruct every summary from the deposited receipts. The observation inputs are sealed in `capture.sha256` and the historical inputs and operators in `dependencies.sha256`. All five checksum lists use paths relative to this directory.

~~~sh
D=artifacts/kv-cache-reuse/li-k-search/seal-boundary
PY=../native-capture-venv/bin/python
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd "$D" && sha256sum --quiet -c policy.sha256 && sha256sum --quiet -c dependencies.sha256)
(cd "$D" && sha256sum --quiet -c capture.sha256 && sha256sum --quiet -c evidence.sha256 && sha256sum --quiet -c SHA256SUMS)
"$PY" -B "$D/account_boundary.py" "$D/results" "$D/capture" "$D/overlap.json" "$T"
cmp "$D/summary.json" "$T/summary.json"
~~~

For a full cold-reader/writer replay and all deterministic comparisons, run `sh "$D/reproduce.sh" "$T/replay"` in that shell. The default interpreter is `../native-capture-venv/bin/python`. To regenerate and byte-check the native capture first, pass the pinned local model directory in the environment. Both `PY` and `SNAPSHOT` accept absolute paths or paths relative to the repository root.

~~~sh
PY="$PY" SNAPSHOT=../native-model-cache/models--Qwen--Qwen3-0.6B/snapshots/c1899de289a04d12100db370d81485cdf75e47ca \
    sh "$D/reproduce.sh" "$T/native-replay"
~~~

The original wrapper followed the virtual environment's `bin/python` symlink to the base interpreter and exited with `ModuleNotFoundError` at `import torch`. The corrected wrapper preserves that symlink. With the default, an explicit relative path and an absolute path for `PY`, three fresh native launches each reproduced all 16,583 deposited token IDs byte for byte. These checks stopped at tokenization. A separate run using the deposited capture matched `overlap.json` and reached the first layer reader. Of the 152 files in the original author manifest, 150 retain the same hashes. The two revised files are this guide and `reproduce.sh`. [Entry-point check results](wrapper-check.json) · [Original wrapper](archive/wrapper-initial/reproduce.sh) · [Original traceback](archive/wrapper-initial/failure.log) · [Original guide](archive/wrapper-initial/README.md) · [Original author manifest](archive/wrapper-initial/SHA256SUMS)

For a standalone extraction of a layer's 32 measured KZ01 files, run `"$PY" -B "$D/frame_bundle.py" "$D/results/layer-00/full/whole-frames.bundle" --extract-to "$T/kz00"`. It requires the pinned seven-layout codec, a C compiler, NumPy and zlib 1.3.2. [Reproduction script](reproduce.sh) · [Lossless transport definition](accounting.md) · [Author numerical seal](evidence.sha256)
