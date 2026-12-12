# Independent review of eight-bit coordinate caps

**Reproduced.** On the sixteen consecutive long queries, the eight-bit cap had the lowest construction-plus-cold total among all ten fixed methods, summed over layers 0, 13 and 27. It saved **5,811,200 B** for the ordinary omitted-mass target and **13,566,720 B** for the separate weighted-value RMS target relative to four-bit quadratic. It also had the lowest aggregate cold-only cost for both targets. This is a post hoc baseline challenge on one teacher-forced Qwen3-0.6B CPython trajectory. [Independent accounting](accounting.json) · [Consolidated receipt](receipt.json) · [Registered design](../../finer-cap/plan.md)

| Sixteen long calls per layer, three layers summed | Eight-bit ordinary | Four-bit quadratic ordinary | Eight-bit RMS | Four-bit quadratic RMS |
| --- | ---: | ---: | ---: | ---: |
| Construction from empty | 18,747,648 | 16,024,576 | 31,329,792 | 28,606,720 |
| Cold queries | 152,371,712 | 160,905,984 | 159,625,472 | 175,915,264 |
| **Construction plus cold** | **171,119,360** | **176,930,560** | **190,955,264** | **204,521,984** |
| Including common original K/V ingress and Q/output | 196,383,488 | 202,194,688 | 216,219,392 | 229,786,112 |

The subject's 56-entry outer manifest is `e66d0ae177b8f313cbeaca1b3b973dad5a7f79fe19c48e69c84343ad95c68e20`. The 52-entry numerical deposit is `7d8341e04cd15fddbbf88f1e33fc0d5b1f5199b5e7467b1d79853ea41afa8225`. The policy was registered at 10:04:29 UTC on December 12, 2026. I knew the headline totals and checked the subject against the frozen evidence. I verified the capture and array hashes, then matched the 54 K/V prefix pairs and 108 query vectors against the earlier original-model recapture. The native inputs are two query heads in KV group zero, layers 0, 13 and 27, at zero-based positions 4,096, 4,097 and 16,384 through 16,399. I reused the previously reviewed 224-bit exponential bounds, norm arithmetic, gate, exact-rational FP32 issuer and original-attention observer. The eight-bit codec, source-restricted acquisition, score bounds and reconstruction of this panel's aggregate costs were implemented independently. [Pinned inputs](inputs.sha256) · [Capture recapture](../decode-workload/native.json) · [Frozen arithmetic](../aggregate-mass/arithmetic.py) · [Stopping and observer primitives](../aggregate-mass/reader.py)

## From the original words to a score bound

The independent writer exposed each new 128-row block when its last row had a 64-row chronological tail. It read one complete 32,768-byte original K block and, for the RMS construction, one original V block for its 256-byte norm packet. Eight successive bisections classified each key coordinate in its native dyadic units. Equality at the maximum takes the upper half eight times and yields 255. A constant column has code zero. First numerical extrema select the original BF16 bit patterns at ties. On the native arrays this matched **6,242,304 codes and 97,536 endpoint words**. Dropping the four low bits and repacking the actual historical high/low planes reproduced every earlier four-bit canonical block hash. [Independent writer and decoder](archive_review.py) · [Archived four-bit writer](../append-fine/streams.py)

For an integer query coordinate $q_j$, take its most favorable full-box endpoint $b_j=M_j$ when $q_j\ge0$ and $b_j=m_j$ otherwise. With span $s_j=M_j-m_j$ and stored byte $c_j$, the distance from that endpoint to the favorable closed edge of the row's cell is $(255-c_j)s_j/256$ for a nonnegative query coordinate and $c_js_j/256$ for a negative one. Let $d_j$ be the corresponding byte distance, either $255-c_j$ or $c_j$. The independent support is

$$
U=\sum_j q_j b_j-
\left\lfloor\frac{\sum_j |q_j|s_j d_j}{256}\right\rfloor.
$$

The corner dot is integral, so subtracting the floor implements a single outward ceiling on the signed cell optimum. It includes the saturated endpoint and all constant coordinates. Every one of the **1,608,192** distinct native row/head supports matched the subject, enclosed its exact original dot and was strictly smaller than its corresponding four-bit support. Each of the two cold criteria paid for its own scan. [Layer 0](native-00.json) · [Layer 13](native-13.json) · [Layer 27](native-27.json)

The exact-source conversion requires scaled magnitude below $2^{53}$. The largest possible span is therefore below $2^{54}$, and the writer's multiplication by 256 stays below $2^{62}$. My fixtures covered every code 0–255, widened 255 before adding one, and checked both endpoints on signed-zero ties. A grid-zero block containing $\pm 8{,}972{,}014{,}882{,}652{,}160$ passed. Both signs of $2^{53}$ and their next larger BF16 magnitudes were refused. The wide admitted block forced Python-integer support accumulation and matched 256 scalar arbitrary-precision results. A support of $2^{63}$ was refused. In the subject's fast path, the $\ell_1$ query bound controls every code product and partial sum, the positive correction, the negation for the ceiling and the final addition. All native blocks satisfied both guards. The finite smallest subnormal paired with the largest normal exceeded the original common-grid width. [Boundary checker](boundaries.py) · [Boundary receipts](boundaries.json)

## Chronological storage, paid rows and issuance

I produced all 1,524 literal/compressed, row-/coordinate-major native candidates. Every recorded candidate hash and aligned size matched, along with every selected frame byte, 381 intermediate frame-stream/directory/descriptor hashes, cumulative grids, norm packets and each read/write charge. The winners comprised 377 row-major and four coordinate-major zlib streams. With $g$ frames of combined length $F$, the cold index costs $F+128(1+\lceil g/16\rceil)$ B. The from-empty ordinary writer costs $32768g+F+128(1+4g-\lceil g/16\rceil)$ B. RMS adds $33024g$ B for norm construction and $256g$ B for each cold norm read. The strict independent and subject parsers rejected all 42 malformed frame, root and directory cases, including a complete DEFLATE stream with an extra declared payload byte. A 16,889-byte compressed payload and a 16,896-byte literal occupied the same 17,024-byte frame in the tie fixture. Layout zero, literal encoding won. Older saved directories recovered their exact prefixes from the final immutable frame file. Canonical native words and grid metadata come from the trusted serial writer. [Wire replay](archive_review.py) · [Boundary results](boundaries.json)

In the equal-score fixture the ordinary head must keep at least $\lceil39n/40\rceil$ rows. At $n=2239$ and $2240$ this gives 2,184 retained rows in both cases. The extra input row changes the latest eligible block count from 16 to 17 and the mandatory tail from 191 to 64. The cold index rises from 4,352 to 4,736 B, with a fresh directory line on seal 17 and a 128-byte prior-line read on seal 16. The subject and independent issuers also agreed in synthetic cold runs at 1, 63, 64, 191 and 192 rows. [Synthetic issuance and original ports](boundaries.json)

Each native cold replay reopened the descriptor, directory and every eligible frame. The reader received only the query, the exact-length original K/V row files and its paid metadata. The tail set the initial original-key incumbents. Descending stable upper-score scans reconstructed the two exact maximum searches. Descending largest two-head ticket bounds fixed the remaining probe order. At every checkpoint I tested the tail-only and all-purchased predicates and then the first passing exact-score prefix of the purchased extras. Each head froze separately, and the final V union used the original BF16 rows. The paid V tail supplied its own RMS norm codes. All 108 two-head decisions, 323,801 head checkpoints, K/V first-acquisition orders, retained orders, gate integers, native maxima and **27,648 FP32 words** matched. Only after both cold requests finished did the observer receive the complete original K/V prefix. [Independent cold replay](decision_review.py) · [Receipt](receipt.json)

The largest independently enclosed dense omitted fraction on ordinary calls was **2.253627%** (rounded upward), below the 2.5% target. On RMS calls the largest independently certified output-error upper was **1.813997%** of the original softmax-weighted value RMS. An ordinary-target output had an RMS-error upper of **5.068197%**. This last number is an upper bound under the separate ordinary contract. [Dense bounds by criterion](receipt.json)

## Workload, controls and limits

The five complete-K controls each use their previously independently replayed complete original keys, selected original V, norm bill and own publication schedule. I repriced them from their cold port records and backing extents. I also repriced the four earlier fine-backed methods and the new eight-bit arm. All **1,080** per-call prices, 240 lifecycle rows, 1,280 cumulative method prices, 18 mixed rows and 48 component decompositions matched. For the primary workload common original K/V ingress costs 25,190,400 B and common Q/output costs 73,728 B. The eight-bit frames add 48,244,736 cold B over quadratic while eliminating 1,579,008 spectral B. Original K/V savings are 55,200,000 ordinary B and 62,955,520 RMS B. Construction adds 2,723,072 B. [Independent cost reconstruction](account_review.py) · [Complete panel](accounting.json) · [Earlier full-K review](../append-fine/review.md)

The early pair favors raw full K, at 7,419,904 ordinary and 10,876,160 RMS B. Including all eighteen calls gives the eight-bit arm the lowest fixed totals of 176,516,864 and 197,145,088 B. Starting from empty, raw full K wins both cumulative comparisons through long call four. Ordinary quadratic wins call five, followed by eight-bit caps through sixteen. RMS eight-bit caps win counts five through sixteen. The observed cheapest layer choices in the primary comparison were eight-bit cap on layer 0, immediate append full K on layer 13 and four-bit quadratic on layer 27. Their retrospective totals are 155,157,632 ordinary and 180,484,224 RMS B. The prior append/append/four-bit-cap mix and the eight-bit substitution are preserved in the full panel. [Per-layer, cumulative and heterogeneous comparisons](accounting.json)

Layer 27 at position 16,384 illustrates the cost of the larger index. Its ordinary eight-bit call read 130 K and 130 V rows, including the 129-row tail, and cost 2,193,920 B. The index alone cost 2,127,360 B. Four-bit quadratic's entire matching call cost 1,383,168 B. All sixteen native long calls at each layer share one 127-block index. The early pair shares a 31-block index. These results establish a localized upper-bound certificate and a fixed-method source-byte comparison within the stated KV question. A native crossing of a new seal, workload generalization, routing, calibrated device performance and Li's candidate-search complexity require additional evidence. [Layer 27 acquisitions](native-27.json) · [KV question and criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md)

A clean execution reproduced the 37 deterministic author files, including the fixture, all three separate author checks and the numerical exports. All 24 sampled allocation peaks matched. Of 24 sampled live-byte counts, the first layer-0 seal measured 53,941 B against the deposited 53,895 B, with the same 510,223 B peak. Each 127-block decoder returns 2,145,792 canonical bytes. Its peak traced allocations were 2,228,670–2,231,862 B. The first-long full-cold trace peaks ranged from 19,532,416 to 51,965,483 B. The RMS norm-wire acquisition precedes this trace. Named long-call buffers range from 7,815,946 to 7,951,744 B, with 66,560–2,690,048 B of distinct-row port cache payload. The implementation's largest K gather includes its postdecision hash of previously bought words. These measurements distinguish stored extents, scratch capacity and interpreter allocations. A physical memory-traffic or latency comparison would require hardware measurements. [Clean implementation replay](implementation.json) · [Instrumentation checks](evidence_review.py)

## Reproduction

The two checksum lists below use repository-root-relative paths. The subject's own lists use paths relative to its directory. From the repository root, the following commands check the inputs, edge cases, accounting and consolidated receipt using Python 3.12.16, NumPy 2.3.5 and zlib 1.3.2.

~~~sh
R=artifacts/kv-cache-reuse/li-k-search/review/finer-cap
PY=${PYTHON_FOR_REVIEW:-../native-capture-venv/bin/python}
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c "$R/inputs.sha256"
sha256sum --quiet -c "$R/SHA256SUMS"
"$PY" -B "$R/boundaries.py" --output "$T/boundaries.json"
cmp "$R/boundaries.json" "$T/boundaries.json"
"$PY" -B "$R/account_review.py" --receipts "$R" --output "$T/accounting.json"
cmp "$R/accounting.json" "$T/accounting.json"
"$PY" -B "$R/evidence_review.py" --receipts "$R" --output "$T/receipt.json"
cmp "$R/receipt.json" "$T/receipt.json"
~~~

For a full reconstruction, run `sh "$R/reproduce.sh" "$T/full"` in that shell. This also rebuilds each layer's chronological frames, opens fresh row ports for every criterion, repeats the author implementation and regenerates the input index. The implementation receipt preserves the new run's allocation samples. [Full reproduction](reproduce.sh)
