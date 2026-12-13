# Exact dictionaries on the synthetic BF16 queries

The original 4,096-row fixture has 128 distinct numerical keys. A cold four-head call reads **354,944 B** with the tree, **360,832 B** with a plain per-key dictionary and **65,664 B** with the same dictionary after losslessly factoring powers of two from its signed sums. All three emit identical FP32 words. On a second 4,096-row fixture with a different key in every row, the tree reads **1,330,560 B**, saving **766,592 B** against raw dense. Its cold writer costs **35,582,720 B** on that fixture. [Six complete receipts](evidence/dictionary.json)

## What the dictionary stores

Rows with the same numerical key always have the same dot product. For any inclusive threshold, their contribution is either zero or their full count and signed value sum. For example, take two rows with the same key and values $(3,-1)/64$ and $(-1,5)/64$ in the first two coordinates and zeros elsewhere. They contribute a count of 2 and a sum of $(2,4)/64$ in those coordinates. In BF16 units of $2^{-133}$ the sum is $2^{128}(1,2)$. The scaled packet stores the shift 128 and the integer vector starting with 1 and 2. The reader restores the original sum before applying the score-bin coefficient. [Attention head](bucket.py)

The writer groups decoded BF16 numerical keys, including both zero encodings in the same group. Each entry carries the first original 256 B BF16 key followed by a whole-line aggregate packet. The plain packet contains the multiplicity and 128 signed integer sums in units of $2^{-133}$. The scaled packet contains the same multiplicity, the largest integer $s$ such that $2^s$ divides every nonzero sum component, and the 128 signed quotients. An all-zero vector uses shift zero. Both formats use the tree's signed varints and pad each aggregate packet to a multiple of 128 B. [Dictionary writer and reader](dictionary.py)

A packed, line-aligned directory carries the row count, codec and consecutive runs of equal aggregate-packet lengths. The reader takes only the directory, the byte arena and the current queries. It transfers each directory line, each representative key and each aggregate packet once per four-head call. It reconstructs exact dots locally, sorts the entries per head and moves a count-and-vector cursor over each inclusive threshold. The dense observer separately regroups all original rows, checks every published numerical key, multiplicity and signed sum, and checks the FP32 words and bin receipts against the tree and its direct scan. [Replay and signed-zero, cancellation, subnormal and threshold-tie regressions](check_dictionary.py)

## Cold query bytes

Each row below uses the same four queries and K/V prefix across readers. The dense column charges one 512 B native K/V row per token, staged across heads. The rightmost column compares the common FP32 output with an 80-digit dense softmax calculation, normalized by the original attention-weighted value RMS. [Tree observer](check_tree.py) · [Historical tree receipts](evidence/tree.json)

| Fixture and publication | Rows | Varying coordinates | Distinct keys | Tree, B | Plain dictionary, B | Scaled dictionary, B | Raw dense, B | Largest observed error / RMS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Constant, cold | 128 | 0 | 1 | 4,736 | 2,944 | 640 | 65,536 | 0 |
| Modulo 127, cold | 128 | 127 | 127 | 65,920 | 357,760 | 65,152 | 65,536 | 0.000359 or less |
| Period 128, cold | 4,096 | 1 | 128 | 354,944 | 360,832 | 65,664 | 2,097,152 | 0.000060 or less |
| Period 128, five publications | 4,096 | 1 | 128 | 354,944 | 360,832 | 65,664 | 2,097,152 | 0.000060 or less |
| Period 128, three publications | 1,037 | 1 | 128 | 365,312 | 360,576 | 65,664 | 530,944 | 0.000171 or less |
| Distinct BF16 axis, cold | 4,096 | 1 | 4,096 | 1,330,560 | 11,537,280 | 2,100,096 | 2,097,152 | 0.000033 or less |

The historical modulo-127 generator has zero-based column 63 fixed at $-31/32$, and rows 0 and 127 have identical keys. The five historical receipts now count variation and distinct keys from decoded native words. The correction preserves all five inputs, output digests and byte bills. [Generator and checks](check_tree.py)

On the repeated 4,096-row fixture the two dictionaries each read a 128 B directory and 32,768 B of native BF16 representative keys. All 128 sum vectors admit a shift of 127. Their packets take 327,936 B plain and 32,768 B scaled, a 295,168 B difference from the codec alone. The tree uses its original sum encoding. It takes 39 mixed-child descents across 2,141 range calls. The scaled dictionary costs 289,280 B less on these inputs.

The duplicate-free fixture keeps the four queries, values and 127 constant key coordinates from the repeated fixture. The varying coordinate alternates the negative and positive forms of every magnitude word from `0x3800` through `0x3fff`. Those 2,048 magnitudes range from $2^{-15}$ through $255/128$ with BF16 spacing in each exponent range. This gives 4,096 distinct numerical keys and changes the distribution along the axis. The heads occupy 8, 8, 4 and 1 bins. The tree resolves 2,141 range calls using 110 simplex searches, 123 mixed-child descents and zero raw-row bytes. Its output digest is `1bb4f97817e890ec6b1670b88dd33976aa8bedb7a7a6c6dcc0d133f677f930e1`. The scaled dictionary reads 2,944 B more than dense. [Fixture, exact word comparisons and receipts](evidence/dictionary.json)

These measurements compare a sequential full-key dictionary with the published tree on specified synthetic queries. Both dictionary codecs pay for every full key. The tree can exploit shared coordinates and answer ranges using sums over distinct keys. Compact scalar-key layouts, indexed one-dimensional prefix sums and scaled tree aggregates are separate design choices. The full-dimensional native interiors have their own measurements. [Native controls](index.md#the-64k-control)

## Writer bytes through publication

Each dictionary append writes the new raw rows once, rereads its complete native prefix, groups in local scratch, then writes a new arena and directory. The tree uses its own aligned block rebuilds. The totals include all backing reads and writes, including initial and updated directories. The dense writer appends each original 512 B K/V row once. Both carried rows below use the same publication cuts for all three index writers. [Per-field bills and final backing sizes](evidence/dictionary.json)

| Fixture and publication | Tree writer, B | Plain dictionary writer, B | Scaled dictionary writer, B | Dense append, B |
| --- | ---: | ---: | ---: | ---: |
| Constant, 128 | 136,064 | 134,272 | 131,968 | 65,536 |
| Modulo 127, 128 | 131,712 | 489,088 | 196,480 | 65,536 |
| Period 128, 4,096 cold | 5,218,304 | 4,555,392 | 4,260,224 | 2,097,152 |
| Period 128, 4,096 at five cuts | 28,651,136 | 11,232,128 | 9,757,056 | 2,097,152 |
| Period 128, 1,037 at three cuts | 2,089,472 | 3,198,848 | 2,314,112 | 530,944 |
| Distinct BF16 axis, 4,096 | 35,582,720 | 15,731,840 | 6,294,656 | 2,097,152 |

The duplicate-free tree's final index occupies **31,388,160 B** in addition to the original cache. One cold build and one four-head query cost it **36,913,280 B** versus **4,194,304 B** for a dense append and scan. The receipts price the specified publications and calls. An amortized comparison would require an append/query history. Local arithmetic, scratch traffic and wall time are outside the backing-byte bill.

## Reproduction

Run from the repository root with assertions enabled. The synthetic inputs are generated from integers. CPython 3.12.16 and NumPy 2.3.5 reproduced these results.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/check_tree.py"
python3 -B "$P/check_dictionary.py"
~~~
