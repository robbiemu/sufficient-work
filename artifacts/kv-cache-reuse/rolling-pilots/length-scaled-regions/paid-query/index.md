# What an unopened page can still contribute

A key can have substantial attention weight even when the reader never requests its native row. [K](../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) requires a bound on the **output**. The index here stores exact sums of original values over groups of keys. A query can include an entire group with a shared coefficient. Only uncertainty about *which* group crosses a score threshold triggers further reads.

[Theorem and derivation](proof.md) · [Executable index](range_tree.py) · [Independent criterion review](review/criterion/README.md) · [Reproduction](reproduce.md)

## The guarantee

Use a nonempty append-only cache, a fixed number of heads, and finite BF16 query, key and value vectors of width 128. Dense means real softmax attention on exactly these inputs, with scale \(1/\sqrt{128}\). Each emitted FP32 vector has Euclidean error at most **3.6% of original attention-weighted value RMS**, simultaneously, with zero failure probability. A zero-RMS head emits zero. There is no condition on the score range, weight concentration, observed query history or fitted model.

At fixed dimension the worst-case query bound is \(O(n^{1-1/500000}\operatorname{polylog}(n+1))\) in bit work and aligned 128 B backing lines. The exponent is very close to one. The bound pays for every directory, repeated threshold probe, vertex, signature, count, sum, refinement, leaf and arithmetic operation. Space is \(O(n\log(n+1))\) bits, including growing addresses. The whole construction through \(n\) appends takes expected \(O(n\operatorname{polylog}(n+1))\) bit work. A single carry can cost a complete rebuild. The query uses zero random bits. A randomized builder must pass the deterministic pair test before publishing.

This is a constructive upper bound under the [published settlement criterion](../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md#what-would-settle-it). It supplies no matching lower bound. The trusted writer checks its records against the original cache. A verifier with the query and that publication can rerun the paid traversal and the final rounding. The compact dictionary returned by [`head`](bucket.py) summarizes occupied bins and coefficients. It omits the signed sums and cannot establish the result by itself.

## From comparisons to an FP32 word

1. Interpret BF16 as signed integers in units of \(2^{-133}\). For any inclusive integer threshold, the [tree](range_tree.py) counts the qualifying keys and sums their exact signed values. It searches a checked region of a hyperplane arrangement and descends through at most half the current population in total.
2. Find the maximum dot by 530 paid binary-search calls. Each subsequent cut returns a cumulative count and vector. Subtraction gives a score bin without an address list. At most \(96(\operatorname{bitlength}(n)+24)\) further calls are needed per head.
3. Give all rows in a bin one downward coefficient. Lost weight has two parts, at most \(1/64\) of the true weight and at most two fixed-point units per row. The latter includes the entire omitted tail. Centering the vector error at the true mean controls the first part linearly. Cauchy–Schwarz controls the second.
4. Multiply integer coefficients by the paid sums and round the exact ratio to the nearest FP32 word with ties to even. The minimum nonzero BF16 magnitude controls the subnormal error even when a single nonzero value has tiny probability. [Independent numerical checks](review/numerics/README.md)

For example, suppose two bins have counts 3 and 2 and first-coordinate sums 6 and −4 in common units. If their integer coefficients are 100 and 99, that coordinate before rounding is \((600-396)/(300+198)=34/83\). The reader has used all five contributions without inspecting the five original values. Two groups with the same counts but different signed sums need different outputs. This is where the key–value association in [K1](../../../../../investigation/1d48e13f-6d1f-4412-97b6-c9caf50d4070.md) enters. The [six-row threshold example](proof.md#a-small-check-and-a-limitation) shows when descent is necessary.

## What the reference actually pays

[The builder](range_tree.py) encodes tuples and signed integers as self-delimiting varints, pads each node to a whole line, and stores offsets and lengths in lines. A block starts at a chronological row ID. The packed directory contains the prefix length and one handle, size and root pointer per occupied bit. Directory handles address immutable arenas. The raw backing has 512 B per original row. Every rebuild buys those rows again. A cold batch can build its aligned blocks directly. Later appends merge equal-size neighbors. An extra min/max box can resolve a node early. Its integer endpoints are inside the paid packet.

Use one reader per call. Serialize publication and snapshot acquisition. A reader pins the block handles from its directory and shares staged lines across all heads and thresholds in that call. Old immutable bytes survive carries for a pinned reader. A deliberately retained collection of historical readers would require extra storage. The theorem considers a current publication and a bounded number of active calls. Source data, scratch arrays and wall time play different roles here. The measured backing bill charges the distinct lines transferred into staging. The asymptotic proof even bounds repeated access without reuse. Working-array traffic can dominate actual hardware cost.

The [five synthetic runs](evidence/tree.json) compare every output word and occupied-bin record against a separate scan with the same binning. The last column uses an 80-digit dense calculation as a diagnostic. The [independent tree tests](review/tree/README.md) also check the rounding and enclose dense error on small examples. All bills cover four heads.

| Visible rows | Varying key coordinates | Paid bytes | Raw dense bytes | Unstaged reads, B | Largest observed error / RMS |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 0 | 4,736 | 65,536 | 9,787,520 | 0 |
| 128 | 127 | 65,920 | 65,536 | 154,808,704 | 0.000359 or less |
| 4,096, cold | 1 | 354,944 | 2,097,152 | 202,448,640 | 0.000060 or less |
| 4,096, carried | 1 | 354,944 | 2,097,152 | 202,448,640 | 0.000060 or less |
| 1,037, carried | 1 | 365,312 | 530,944 | 225,740,672 | 0.000171 or less |

At 4,096, both histories include 128 distinct keys. Both pay 2,141 halfspace calls, 59 simplex searches and 39 descents through mixed children. They request **no raw K or V**. The final index occupies 1,023,744 B in addition to raw backing. The cold build reads 2,097,152 B of native rows and writes 1,023,616 B of tree packets. Appending at 2,032, 2,047, 2,048, 4,095 and 4,096 forces 47 block builds, 8,386,560 B of builder rereads and 18,166,016 B of packet writes. The [ledger](evidence/tree.json) also charges native writes and the directory. A query saving need not repay the writer on a short history.

The 128-row generator has 127 varying coordinates, a constant zero-based coordinate 63, and 127 distinct numerical keys. Earlier descriptions used its requested fixture parameter as the measured dimension. The corrected metadata preserves the same operands, output words, and byte bills. [Generator and measured metadata](check_tree.py)

The repeated-key example alone does not isolate a benefit from geometry. The [dictionary comparison](dictionary.md) uses exact counts and value sums on the same original keys and includes a separate duplicate-free example. It prices plain integer packets and a common-power-of-two encoding separately. Its cold query bills are not measurements of an alternative writer's full lifetime.

| Cold input | Tree query, B | Plain dictionary query, B | Scaled dictionary query, B | Dense query, B |
| --- | ---: | ---: | ---: | ---: |
| 4,096 rows, 128 distinct keys | 354,944 | 360,832 | 65,664 | 2,097,152 |
| 4,096 rows, 4,096 distinct keys | 1,330,560 | 11,537,280 | 2,100,096 | 2,097,152 |

All outputs and occupied-bin receipts match. The duplicate-free tree opens no raw row and makes 123 mixed-child descents and 110 simplex searches. Its cold writer costs 35,582,720 B including source reads and writes, versus 6,294,656 B for the scaled dictionary and 2,097,152 B for the raw dense append. The tree therefore loses a build-plus-one-query comparison despite saving query bytes. These controls use one varying key coordinate and do not compare against an optimal one-dimensional prefix-sum index. [Physical layouts, verification and writer bills](dictionary.md)

## The 64K control

The literal high-dimensional construction includes at least \(2^{129}\) cube corners when all 128 coordinates vary. The code uses a fixed small-leaf cutoff of eight. Above two varying coordinates it also permits a raw scan through \(2^{8d}\) rows, where \(d\) is the number of varying coordinates in that node. Constant-key nodes aggregate directly. This preserves the theorem at fixed dimension and makes the practical limitation visible. Do not attempt the general high-dimensional enumeration on a workstation.

Both original SmolLM3 PG-19 interiors at layer 17, KV group 0 reached only raw roots. [The raw-leaf control](native_tree.py) explicitly checks this and phases in the extra 128 rows between calls. It stages every native row, locally sorts exact dots per head and moves a signed-sum cursor for the threshold probes. This pays a full scan and additional index bytes. In the separate observer, independently scaled native dots select bins row by row. Direct numerator sums reuse the posted coefficients and converter. A second check uses 192-bit MPFR weight enclosures against the emitted words.

| Offset | Visible | Range calls | Paid, B | Raw dense, B | Excess, B | Largest error / RMS, upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 127 | 65,216 | 15,967 | 33,583,232 | 33,390,592 | 192,640 | 0.001255 |
| 255 | 65,344 | 15,772 | 33,649,152 | 33,456,128 | 193,024 | 0.001217 |

[Native receipts, including the writer](evidence/native-tree.json) · [Geometric audit](review/geometry/README.md) · [Original operands](../../../rolling-generalization/capture/README.md)

## What is specific to this argument

[Chazelle’s cutting construction](https://www.cs.princeton.edu/research/techreps/39) controls how many hyperplanes can cross a simplex. [Chan’s partition trees](https://experts.illinois.edu/en/publications/optimal-partition-trees-2/) give much stronger dimension-dependent query exponents for classical simplex range searching. [Dehghankar and Asudeh](https://arxiv.org/abs/2605.06763) formulate sparse attention retrieval above a threshold as halfspace range searching. We make no priority claim for those connections. The [proof here](proof.md) gives its own checked, deliberately loose construction so the charges for exact signed sums, finite precision, all probes and append-only rebuilding can be traced to the same output.

Finite BF16 alone allows a dictionary keyed by distinct original keys with counts and signed sums. There are \(65{,}279^{128}\) possible numerical keys after identifying signed zeros. A sparse dictionary has \(u\le\min(n,65{,}279^{128})\) entries, so a scan and the same binning cost \(O((u+1)\operatorname{polylog}(n+1))\). With the alphabet treated as fixed this is already formally polylogarithmic in \(n\), with deterministic polylogarithmic append work. The existence of a sublinear fixed-format algorithm is therefore not the novelty claim. The geometric argument does not enumerate that alphabet; the [growing-precision statement](precision.md) makes the full output reduction's dependence on key and query bit length explicit while retaining BF16 values for the FP32 error proof.

The output reduction need never generate a sample hit. It leaves [Li’s missed-hit question](https://arxiv.org/html/2610.24991v1#A1.SS9) and [K3's ordinary missed mass](../../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) distinct. The 4,096-row case illustrates why. Every native key may be unopened by the live query even though every contribution is represented by a purchased signed sum. A useful next test is whether an exact low-dimensional representation of native blocks, with a paid residual for the discarded directions, can beat the [practical shared-mark reader](short.md) after paying both index construction and repeated probes.
