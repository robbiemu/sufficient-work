# Native two-head comparison and reproduction

All 24 Qwen3-0.6B query heads admit an ordinary exact-softmax certificate with **4,260–4,728 draws** given paid exact-energy range sums and the writer's maximum value norm. Seventeen of the 24 counts are below the universal 4,608-draw norm-tilted bound. A single writer min/max summary suffices for **8,192 ordinary dyadic draws on every head**, with no query-time energy passes. The value-norm sampler's universal row-count improvement survives, while its advantages in native source traffic depend on the comparison and layer. [Universal proofs](proof.md) · [Scalar baselines](comparisons.md) · [Frozen screen design](design.md)

The capture contains the first KV group of layers 0, 13 and 27, two actual query heads per group, four teacher-forced decode positions, and native 128-dimensional BF16 Q/K/V words. The source is Qwen3-0.6B at revision `c1899de289a04d12100db370d81485cdf75e47ca` on *Alice's Adventures in Wonderland*. The capture manifest SHA-256 is `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686`. This is a separate December 2026 CPU capture. The original SmolLM3 trace comparison remains open. [Capture design](../native-screen/design.md)

## Draw counts, variance and scalar preparation

The positive native value norms have writer upper-to-lower ratios of 5.88 at layer 0, 57.65 at layer 13, and 45.65–46.56 at layer 27. Using the ordinary exact rational mean and the available absolute FP32 rounding bound allows the one-line summary to reduce its counts to 4,544, 8,054 and 7,240–7,302, respectively. The source-order extreme codes, zero test, radius ratios and integer count decisions are certified directly by integer and rational arithmetic. The minimum condition holds on each recorded prefix. A zero row would disable this extrema-only comparison.

The approximate row energies \(S_i^2/k^2\), from the same two-byte norm codes, give sufficient ordinary counts of **4,261–4,730**. Both these and the exact-energy counts use exact integer dots of the native words, an exact finite rational score grid, integer scalar mass sums, an upper directed square root, and an upper rational bound for \(\log 160\). The reported probabilities and occupancy expectations separately use float64 exponentials and sums. The largest logit gap observed is 52.27 or less. The code checks each source-array digest and verifies the exact norm encoding on all captured values.

The truly tilted centered second moment falls by 6.5%–87.9% relative to ordinary categorical sampling on the same heads. Its ratios to original squared RMS range from 0.0450 to 0.6656, against 0.1312 to 0.9143 for ordinary sampling. Its coarse-cap accept/reject procedure would use 1.031–1.657 proposals per accepted row for the specified shifted cuts. Lower centered variance and fewer distinct source rows are separate properties. Changing the row law can give previously rare high-norm rows much greater sampling probability.

For the exact-tilt scalar proof, the literal uniform fine grid has 4,521,984–4,980,736 halfspace cuts per head, before maximum searches and ordinary sampling preparations. The 8,192-draw direct issuer uses 2,368 or 2,496 integer cuts, of which 884–2,070 score bands are occupied. Its score-quantization bias on these heads is 0.000162–0.002703 times original RMS, and its omitted original softmax mass is at most \(7.05\times10^{-11}\). The direct issuer needs no post-preparation key evaluations. The large theoretical fixed-dimensional partition was not instantiated in this screen.

## Query-side source traffic

Each entry is a percentage of one shared dense K/V stream, \(512n\) bytes. All columns read \(256n\) native key bytes to prepare the scores. Tilted and code-energy columns also read the full norm-code array rounded to 128 bytes, and the extrema-only columns buy one aligned line. Each column then buys 256 bytes for each distinct staged value across the two native heads. For head row laws \(q_{hi}\) and independently drawn batches of sizes \(L_h\), this expected number is \(\sum_i[1-\prod_h(1-q_{hi})^{L_h}]\). The theorem controls simultaneous accuracy across four heads. Each traffic entry covers the two heads present in this capture.

| Layer | Rows | Ordinary 18,585 | True tilt 4,608 | Direct tilt 8,192 | Ordinary, code energy | Ordinary, extrema | Ordinary, dyadic extrema 8,192 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 4,097 | 62.309% | 57.758% | 59.639% | 57.659% | 57.413% | 59.262% |
| 0 | 4,098 | 69.311% | 61.698% | 65.433% | 60.405% | 60.251% | 63.689% |
| 0 | 16,385 | 58.951% | 55.244% | 57.095% | 54.688% | 54.371% | 56.018% |
| 0 | 16,386 | 59.940% | 56.223% | 58.313% | 55.301% | 55.008% | 56.826% |
| 13 | 4,097 | 57.228% | 53.950% | 55.193% | 53.909% | 54.724% | 54.767% |
| 13 | 4,098 | 60.793% | 56.453% | 58.192% | 56.455% | 57.727% | 57.784% |
| 13 | 16,385 | 56.528% | 53.909% | 55.000% | 53.871% | 54.511% | 54.546% |
| 13 | 16,386 | 58.285% | 54.941% | 56.336% | 54.887% | 55.803% | 55.848% |
| 27 | 4,097 | 53.393% | 53.329% | 54.728% | 51.548% | 51.702% | 51.870% |
| 27 | 4,098 | 56.217% | 57.666% | 60.628% | 52.703% | 53.264% | 53.566% |
| 27 | 16,385 | 51.712% | 52.345% | 53.160% | 51.034% | 50.909% | 50.986% |
| 27 | 16,386 | 51.685% | 52.132% | 52.892% | 51.021% | 50.898% | 50.973% |

The ordinary code-energy comparison uses fewer expected bytes on eleven of twelve calls. True tilt gains 24.89 expected bytes on layer 13 at 4,098 rows, smaller than one backing line in expectation. True tilt also spends *more* staged raw bytes than the 18,585-draw ordinary comparator on three of the four layer-27 calls despite its much smaller sample count. The three fixed budgets and head population were specified before their outcomes. The secondary code-energy and writer-extrema traffic columns answer comparisons raised after the initial screen. None of those comparisons changes the fixed algorithms or excludes calls.

These are cold source reads plus ideal staging within one call. The common 512 query bytes and 1,024 output bytes, query scratch tables, random generation, integer arithmetic, cache capacity and wall-clock time are outside the displayed percentages. Exact tilt and its direct variant have different preparation and lookup work. The full-key observer has linear query work and full source-key traffic even if the value occupancy is small. The table cannot establish the practical break-even point of the sublinear geometric index or actual decoder latency.

## Writer and index costs

The source-order writer reads the original 256-byte value per appended row once to compute its integer energy and two-byte upper norm. The receipt records the byte counts and SHA-256 digests of the serialized little-endian norm codes and cumulative buffers. The index stores a prefix total before each 64-row page, plus the final endpoint. Each separate buffer is rounded up to a 128-byte boundary. The signed vector layout below is a capacity calculation for the same page organization. Exact energies and signed sums in these lean prefix layouts need native values at two partial endpoints of any span. In the norm-code layout the partial endpoints buy compact codes. Chronological block permutations and the general geometric structures have additional cost. The dense probability observer can use a direct source-order code stream, so it does not charge a page-prefix buffer it never reads.

| Prefix rows | Norm codes plus scalar prefixes | Exact-energy prefixes | 128 signed-coordinate prefixes | Raw value input to writer |
| ---: | ---: | ---: | ---: | ---: |
| 4,097 | 10,752 B | 4,608 B | 295,680 B | 1,048,832 B |
| 16,385 | 42,240 B | 17,664 B | 1,155,840 B | 4,194,560 B |

The published norm index occupies about 2.58 bytes per row at the larger prefix. A known signed-value range structure can compute deterministic attention to the requested relative precision without sampling. Its 128 channels and the choice of record layout change the storage, build and query costs. The sampler's novelty claim is limited to the explicit scalar-index tradeoff and finite certificates. [Existing deterministic halfspace result](../partition/proof.md)

## Reproduction

From the repository root, use Python 3 with its standard library for the analytic checks. The native observer also uses NumPy. The `--capture` directory must contain the four pinned files verified by the code. Compare `native-receipt.json` byte-for-byte under the recorded NumPy version.

~~~sh
python -B artifacts/kv-cache-reuse/li-k-search/norm-sampling/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B artifacts/kv-cache-reuse/li-k-search/norm-sampling/native.py \
  --capture /workspace/scratch/d99cd688fb75/native-qwen3-screen \
  --output /tmp/li-k-native-norm-replay.json
cmp /tmp/li-k-native-norm-replay.json artifacts/kv-cache-reuse/li-k-search/norm-sampling/native-receipt.json
~~~
