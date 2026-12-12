# Consecutive CPython decoder calls with a paid index

**After paying for construction, the quadratic certificate saved 6,375,040 backing bytes (3.39%) for ordinary 1/40 attention and used 4,455,296 more bytes (2.17%) for 5%-RMS attention than append-compressed full K.** The comparison sums the same fixed method over layers 0, 13 and 27 on sixteen consecutive long calls per layer. Append-compressed full K was the lowest-cost registered control for both three-layer sums. Layer 27 favored both spectral arms. Layers 0 and 13 favored append-compressed full K. Publishing the globally packed fine snapshot after every seal removed the ordinary saving. [Complete accounting](summary.json) · [All per-layer and combined lifecycle totals](lifecycle.csv)

## Primary workload

The table gives exact bytes from empty construction through the sixteen cold calls, with a single requested-pool fine snapshot. Each column sums over all three measured layer/group slices. The RMS build includes 12,582,144 bytes for reading sealed original V and publishing its norm codes. Ordinary reads include all original K and V selected by each two-head call. RMS reads also include the complete norm stream. [Layer 0 writer](results/writer-00.json) · [Layer 13](results/writer-13.json) · [Layer 27](results/writer-27.json)

| Fixed method | Ordinary build | Ordinary reads | Ordinary total | RMS build | RMS reads | RMS total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Matched caps | 22,182,528 | 184,952,576 | 207,135,104 | 34,764,672 | 202,451,968 | 237,216,640 |
| Chord | 22,474,752 | 163,184,128 | 185,658,880 | 35,056,896 | 178,774,272 | 213,831,168 |
| Quadratic | 22,474,752 | 159,439,616 | 181,914,368 | 35,056,896 | 174,448,896 | 209,505,792 |
| Fine eager | 22,182,528 | 188,739,072 | 210,921,600 | 34,764,672 | 207,722,496 | 242,487,168 |
| Raw full K | 0 | 227,162,112 | 227,162,112 | 12,582,144 | 231,341,056 | 243,923,200 |
| Append full K, all complete blocks | 21,578,112 | 166,711,296 | 188,289,408 | 34,160,256 | 170,890,240 | 205,050,496 |
| Append full K, frozen pool | 21,410,560 | 167,200,768 | 188,611,328 | 33,992,704 | 171,379,712 | 205,372,416 |
| Whole-prefix full K, seven layouts | 336,135,552 | 160,435,584 | 496,571,136 | 348,717,696 | 164,614,528 | 513,332,224 |
| Whole-prefix full K, native zlib or raw | 356,759,680 | 181,059,712 | 537,819,392 | 369,341,824 | 185,238,656 | 554,580,480 |

The quadratic writer cost 896,640 bytes more than the primary append archive over the three layers. Ordinary cold reads saved 7,271,680 bytes, covering that build difference. RMS cold reads already cost 3,558,656 bytes more. Common original K/V ingress added 25,190,400 bytes per fixed method across the three slices, and query inputs plus FP32 outputs added 73,728. Including both gives ordinary totals of 207,178,496 for quadratic and 213,553,536 for append, and RMS totals of 234,769,920 and 230,314,624, respectively. [Fully inclusive totals](lifecycle.csv)

| Layer | Criterion | Matched caps | Chord | Quadratic | Immediate append full K | Raw full K | Lowest control for quadratic |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 0 | Ordinary | 72,808,192 | 70,422,144 | 69,757,312 | 61,701,376 | 77,215,744 | Immediate append full K |
| 0 | RMS | 79,130,368 | 77,011,328 | 76,420,224 | 67,076,096 | 82,590,464 | Immediate append full K |
| 13 | Ordinary | 99,907,456 | 85,506,560 | 83,058,688 | 71,099,136 | 82,139,648 | Immediate append full K |
| 13 | RMS | 106,177,664 | 92,780,032 | 90,312,704 | 76,720,640 | 87,761,152 | Immediate append full K |
| 27 | Ordinary | 34,419,456 | 29,730,176 | 29,098,368 | 55,488,896 | 67,806,720 | Matched caps |
| 27 | RMS | 51,908,608 | 44,039,808 | 42,772,864 | 61,253,760 | 73,571,584 | Matched caps |

On the observed cumulative sequence, the fixed three-layer quadratic ordinary sum first beat every registered control at call six and stayed below them through call sixteen. The three-layer RMS sum reached no such checkpoint. At layer 27, quadratic beat all controls from call three for ordinary and call four for RMS. Layers 0 and 13 had no such checkpoint. The append archive itself overtook raw full K on calls five, seven and six at layers 0, 13 and 27, respectively, for either criterion. Its constant raw-minus-compressed cold K saving and the separate construction price predict those same observed crossings exactly. [Cumulative bills](summary.json) · [Crossing check](author-checks.json)

## Early calls, publication frequency and cold selection

The early pair starts from an empty store through 4,098 tokens. The 18-call workload combines both early and all sixteen long requests with one construction history. Requested snapshots occur at the 31-block and 127-block pools on the combined workload. The every-seal sensitivity adds 396,169,600 bytes to the primary three-layer fine publication bill. [Every fixed method and schedule](lifecycle.csv)

| Workload and fine publication | Quadratic ordinary | Lowest control, ordinary | Quadratic RMS | Lowest control, RMS |
| --- | ---: | --- | ---: | --- |
| Two early, requested pool | 11,224,320 | Raw K · 7,419,904 | 15,341,824 | Raw K · 10,876,160 |
| Two early, every seal | 34,299,776 | Raw K · 7,419,904 | 38,417,280 | Raw K · 10,876,160 |
| Sixteen long, every seal | 578,083,968 | Append K · 188,289,408 | 605,675,392 | Append K · 205,050,496 |
| All eighteen, requested pools | 189,186,176 | Append K · 193,841,536 | 217,823,872 | Append K · 210,987,648 |
| All eighteen, every seal | 583,817,344 | Append K · 193,841,536 | 612,455,040 | Append K · 210,987,648 |

All 54 requested layer/position calls are available with all nine fixed-method bills for each criterion. All 324 compact arm/criterion decisions issued successfully, and the recorded integer inequalities passed for all 648 heads. The frozen dense observer checked omitted mass, the RMS certificates where applicable and the FP32 outputs. Every overlapping prior full-K/eager/cap fingerprint, every candidate whole-prefix frame at the twelve overlapping points, and all 127 earlier fine publication events at each layer matched. All queried fine snapshots selected the historical nibble representation. [All 108 call/criterion rows](calls.csv) · [Author checks](author-checks.json) · [Layer 0 decisions](results/receipt-00.json) · [Layer 13 decisions](results/receipt-13.json) · [Layer 27 decisions](results/receipt-27.json)

On the 48 long layer/position calls, the quadratic arm beat all controls on 18 ordinary calls and 17 RMS calls when charging only cold reads. Its ordinary cold sum was 159,439,616 bytes, compared with 160,435,584 for the best fixed cold control, seven-layout whole-prefix full K. For RMS those sums were 174,448,896 and 164,614,528 bytes. The whole-prefix writer pays a new raw-prefix read and frame publication at every length. [All cold and lifecycle comparisons](summary.json)

## One native call and the cost of the working state

At position 16,384, layer 27, ordinary quadratic fetched 514 original keys (131,584 bytes) and 501 original values (128,256 bytes). Its packed fine snapshot cost 1,060,608 bytes and its spectral mean/radius stream cost 32,896, totaling 1,353,344. The immediate-seal full-K alternative cost 3,006,080 on this call. At layer 0 and the same position, quadratic cost 4,403,072 and immediate-seal full K cost 3,601,152. The layer-27 ordinary quadratic reader also recorded 13,574,514 bytes of private logical access. [Layer 27 decision and scratch counters](results/receipt-27.json) · [Layer 0 comparison](results/receipt-00.json)

Across the long quadratic decisions, private logical accesses ranged from 13,574,514 to 23,895,273 bytes per call and packed private peak payload bounds ranged from 634,562 to 661,760. Named common reader buffers ranged from 7,297,106 to 7,433,688 bytes. Each spectral writer performed two exact 128-by-128 matrix products per seal, totaling 532,676,608 scalar multiply-accumulates per layer. The immediate-seal archive processed 29,360,128 raw bytes per layer through its seven candidate encoders, in addition to the inversions used to verify them. In allocator-traced samples, choosing and checking a block frame peaked at 710,866–714,450 bytes and the final whole-prefix choice at 89,530,098–90,019,186 bytes. These figures describe different access and allocation boundaries. Device traffic, accelerator latency and historical K3 percentiles require measurements on their respective implementations and traces. [Candidate work and frames](results/writer-27.json) · [Temporary allocation samples](codec-memory.json) · [Accounting definitions](proof.md)

## Inputs and comparison

The study uses one teacher-forced CPython history on the pinned Qwen3-0.6B CPU BF16 checkpoint. Layer numbers are 0, 13 and 27. Query heads 0 and 1 share KV group 0. The adapter records 18 two-head calls per layer. The two queries at positions 4,096 and 4,097 keep the original batching schedule. Positions 16,384 through 16,399 form the consecutive long workload. Four positions per layer overlap the previous experiment, leaving fourteen newly observed long positions per layer. All 16,386 overlapping token IDs, all overlapping K/V words and all four prior two-head queries per layer agree exactly. The resulting 54 layer/position observations are related views of a single sequence. Each alternative runs offline on Q/K/V from the unmodified dense decoder, so later states follow the original dense trajectory. The certificates target mathematical attention on those BF16 words and return once-rounded FP32 means. [Registered design](plan.md) · [Freeze record](registration.json) · [Native manifest](capture/manifest.json) · [Prefix comparison](overlap.json)

The original three-arm certificate applies a sum of row caps, a spectral chord bound or the chord plus quadratic bounds to the same no-mark fine-index reader. Each arm tests every additional original K purchase and emits original-word FP32 output under the registered ordinary or RMS gate. The frozen eager control uses the globally packed fine index. Every full-K alternative restores, scores and ranks exactly the same full original keys, buys only the selected union of original V, and retains the original issuer's recent tail. The immediate-seal archive is the primary append-friendly alternative. The matched-pool archive applies the certificate's original sealing schedule to the same K codec. Every full-K alternative pays the same outstanding V norm construction and cold norm metadata in the RMS experiment. [Frozen compact proof](../small-scratch/proof.md) · [Frozen full-K issuer](../local-envelope/all_keys.py) · [Append proof, accounting and decoder boundary](proof.md)

The primary constructor builds the original fine, optional spectral and optional norm stores through 127 seals and publishes the queried globally packed fine snapshot once. An additional schedule republishes that snapshot after every seal. The immediate-seal full-K writer publishes 128 frames. Each frame wins an actual seven-way, lossless BF16 transform and DEFLATE comparison and has its own priced header and padding. The archive also charges its global descriptor and all offset-directory line read/modify/write operations. Rows in its unsealed tail are bought raw on every query. The seven-transform whole-prefix and single-native-zlib controls publish a fresh full prefix per different length. [Frozen codec transforms](../review/root-aggregate-controls/full_key_codecs.py) · [K archive](archives.py) · [Writer and query runner](workload.py)

## Reproduction

Run from the repository root using its pinned local model snapshot, CPU PyTorch environment and C compiler. The capture checks model-file, runtime and source fingerprints against the earlier CPython manifest. The start receipt records the environment used. The comparison rules and accounting program were frozen before capture. The later tabulation script exports the registered results and checks them against earlier matching records. Paths in this node's hash manifests are relative to this directory. Full capture and reader replays write to a fresh temporary directory. The model stays offline.

~~~sh
set -eu
D=artifacts/kv-cache-reuse/li-k-search/decode-workload
PY=../native-capture-venv/bin/python
REV=c1899de289a04d12100db370d81485cdf75e47ca
SNAP=../native-model-cache/models--Qwen--Qwen3-0.6B/snapshots/$REV
MANIFEST=8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913
T=$(mktemp -d)
export PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
export OPENBLAS_NUM_THREADS=1 TOKENIZERS_PARALLELISM=false
(cd "$D" && sha256sum -c policy.sha256 && sha256sum -c dependencies.sha256 && sha256sum -c SHA256SUMS)
"$PY" -B "$D/archives.py" --fixture "$T/fixture.json"
cmp "$D/fixture.json" "$T/fixture.json"
"$PY" -B "$D/capture.py" --snapshot "$SNAP" --output "$T/capture"
cmp "$D/capture/manifest.json" "$T/capture/manifest.json"
"$PY" -B "$D/protocol.py" --capture "$T/capture" --manifest-sha256 "$MANIFEST" --output "$T/overlap.json"
cmp "$D/overlap.json" "$T/overlap.json"
for layer in 0 13 27
do
  "$PY" -B "$D/workload.py" --capture "$T/capture" --manifest-sha256 "$MANIFEST" --layer "$layer" --output-dir "$T/results"
done
"$PY" -B "$D/account.py" --receipts "$T/results" --output "$T/summary.json"
"$PY" -B "$D/tabulate.py" --receipts "$T/results" --summary "$T/summary.json" --output-dir "$T"
for name in summary.json calls.csv lifecycle.csv author-checks.json
do
  cmp "$D/$name" "$T/$name"
done
for layer in 00 13 27
do
  cmp "$D/results/writer-$layer.json" "$T/results/writer-$layer.json"
  cmp "$D/results/receipt-$layer.json" "$T/results/receipt-$layer.json"
done
"$PY" -B "$D/codec_memory.py" --capture "$T/capture" --manifest-sha256 "$MANIFEST" --output "$T/codec-memory.json"
~~~

For a reader-only replay, point the reader commands at the deposited capture. Sampled allocation peaks and progress-log elapsed times are environment observations. The capture manifest omits elapsed times and includes every array and layer file digest. [Runner registration](execution-start.json) · [Auxiliary memory samples](codec-memory.json)
