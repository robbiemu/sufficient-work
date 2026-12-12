# Aggregate residual certificates on a separately selected code text

The frozen residual-moment reader completes the ordinary omitted-mass and original weighted-RMS contracts on the code panel. It reduces cold source/index reads on some calls, including against a stronger lossless whole-key baseline. Its four-call workload still loses to reading raw full keys when the declared construction reads and publications are charged. The implementation's large temporary tables and linear index scans prevent a serving-speed or sublinear-work claim.

This is a new text on the same Qwen3-0.6B checkpoint. It does not replace the missing authenticated SmolLM3 device archives or the original K3 pinned-trace comparison. [Frozen design](design.md) · [Method proof and development](../aggregate-mass/proof.md) · [Independent original-word reader audit](../review/aggregate-mass/review.md) · [Independent native capture audit](../review/code-capture/review.md)

## What was fixed before execution

The source consists of `Lib/ast.py` followed by `Lib/asyncio/base_events.py` from CPython v3.12.0, with their source comments, original bytes and complete license preserved. The producer uses the first 16,386 token IDs, with no chat template or special tokens. It captures KV group zero, its two native query heads, layers 0, 13 and 27, and prefix lengths 4,097, 4,098, 16,385 and 16,386. The four adjacent-position calls per layer are correlated observations. [Sources and digests](text-sources.json) · [Input assembler](prepare_inputs.py) · [Capture manifest](capture/manifest.json)

The design and producer were hashed before downloading the source and running the model. The primary Alice policy was sealed before any code-panel reader call. The no-mark, every-key sensitivity was declared separately after capture began and before reader execution. Both policies ran unchanged on all twelve calls. The records establish within-session chronology and file identity; there is no external attestation of timing or information isolation. [Capture freeze](capture-freeze.json) · [Separate sensitivity plan](secondary-plan.md) · [Reader registration](reader-registration.json) · [Execution start](execution-start.json) · [Execution completion](execution-complete.json)

The assembler adds two LF bytes after the final file as well as between files. This makes the deposited input 140,294 rather than 140,292 bytes. An independent tokenizer check found the same complete 29,154-token count and the same first 16,386 token IDs without those trailing bytes. The measured prefix consumes 73,969 source bytes, including 9,924 body bytes of the second file. [Independent provenance check](../review/code-capture/provenance.json)

An independent forward pass observed the actual PyTorch SDPA calls and the cache returned by the model. All 24 archived query vectors and all twelve complete K/V prefix pairs matched bit for bit, including the uint16 word convention. All 560 observed calls obeyed the causal restriction of their batch. The pinned checkpoint files and CPython source blobs were checked against their official revisions. [Capture replay](../review/code-capture/receipt.json) · [Upstream identities](../review/code-capture/upstream.json)

## The new information in the certificate

Each chronological block retains a signed mean of its local quantization residual and a scalar upper bound on that residual matrix's operator norm. With the query and paid coordinate spans, this bounds the sum of squared residual score errors. Buying an original key reveals its exact error; subtracting that squared error leaves a valid budget for the unopened rows. It limits how many remaining rows can exceed each positive residual threshold.

The reader combines these count bounds with 32 intervals of clipped, row-specific exponential gains. Fixed nonnegative multipliers give separate upper bounds for ordinary mass and norm-weighted mass. The ordinary issuer requires `39 U <= A`, where `A` is retained floor weight and `U` upper-bounds omitted weight. The RMS issuer uses its separate value-aware gate and paid norm codes. A passing RMS stop need not pass the ordinary-mass target. [Proof](../aggregate-mass/proof.md) · [Independent derivation and sharp finite cases](../review/aggregate-mass/review.md#why-the-certificate-holds)

The primary policy uses the original shared mark tape and fixed key-probe checkpoints. Its matched control has identical opening, ranking and stopping rules with the moment upper removed. The secondary drops the mark tape and checks after every original key. Its matched control makes the same changes. Thus comparisons within a policy isolate the moment summary; primary-versus-secondary differences also include a different seed and checkpoint schedule.

## Complete cold-call comparisons

Each number below counts strict wins out of twelve complete two-head calls on the named text. Ordinary omission is at most 1/40 per head. RMS error is at most 5% of the original softmax-weighted value RMS. Both contracts issue actual FP32 vectors. These are separate cold requests.

| Comparison | Alice ordinary | Alice RMS | CPython ordinary | CPython RMS |
| --- | ---: | ---: | ---: | ---: |
| Primary 16-cell moments versus its matched caps | 10 | 8 | 6 | 6 |
| Primary 16-cell moments versus all four cap policies and historical controls | 5 | 4 | 4 | 1 |
| No-mark per-key moments versus its matched caps | 12 | 12 | 11 | 11 |
| No-mark per-key moments versus all four cap policies and historical controls | 6 | 6 | 5 | 4 |
| Primary 16-cell moments versus those controls **and strengthened lossless full K** | 5 | 4 | 4 | 1 |
| No-mark per-key moments versus those controls **and strengthened lossless full K** | 5 | 5 | 4 | 2 |

The four-cell primary moment arm has no matched-cap wins on either text. All its outcomes remain deposited. The three historical controls are the globally packed eager four-bit complete reader, raw full K with selectively acquired V, and ordinary losslessly packed full K with selected V. The strengthened whole-key control tries seven reversible layouts followed by DEFLATE, records the chosen layout in a standalone header and charges the aligned frame. It was introduced after the main results as a baseline stress test. It removes several weaker-baseline wins. [Original comparisons](summary.json) · [Independent comparisons](../review/aggregate-mass/comparisons.json) · [Stronger baseline receipt](../review/root-aggregate-controls/full-key-codecs.json) · [Independent codec audit](../review/key-codecs/review.md)

The cold bill counts distinct 128-byte backing lines for the stored index, summaries, original K/V, optional norms and the complete external mark tape when used. K is shared across heads; V is the union of their retained IDs. Query input and output are common fixed costs. The bill excludes internal scratch traffic, decoding arithmetic, sorting and the process's dense correctness observer. It is not physical memory traffic or latency.

At CPython layer 27 and length 16,385, the no-mark ordinary reader uses 1,499,008 B against 1,788,672 B for its matched cap-only reader. The strengthened full-key/selective-value control uses 2,967,424 B. The no-mark RMS reader uses 2,199,424 B against 2,618,880 B for its matched caps and 3,040,128 B for strengthened full K. Those are individual cold-call comparisons. [Call evidence](results/incremental-27.json) · [Independent replay](../review/aggregate-mass/code-27.json)

At layer 0 and length 16,385 the no-mark ordinary method saves 17 K rows and 111 V rows versus matched caps. Their 32,768 B saving is 128 B less than the extra 32,896-byte summary. For RMS it saves 17 K and 97 V rows and loses by 3,712 B. Tighter bounds therefore do not imply a lower complete byte bill.

The primary moment bound certifies just one initial head on the new panel: layer 27, length 4,098, head zero. Its upper omitted fraction falls from 0.02570006 to 0.01554105. The other head still needs 496 additional original keys, so there is no two-head initial ordinary certificate. Six initial heads truly meet the ordinary target; those hidden-dot observations are diagnostics and do not drive the reader. The primary and secondary RMS issuers pass their separate ordinary test at 23 of 24 final head stops. [Initial and final gate counts](summary.json)

An independent reader imports none of the aggregate subject modules. It reconstructs BF16 fields, summary wires, tape bits, directed exponentials, checkpoints, retained IDs and FP32 words. Across Alice and CPython it reproduced 672 new-policy head vectors and 288 historical comparator vectors. It also independently enclosed original dense-output errors. The worst enclosed CPython RMS errors are 0.01454883 for the primary 16-cell reader and 0.00748903 for the no-mark secondary, below their 0.05 contracts. [Full numerical review](../review/aggregate-mass/review.md)

## Construction and scratch remain the limiting costs

The following table adds all four measured calls at each layer to the on-demand construction schedule, publishing the 31-block and 127-block packed snapshots. Ordinary and RMS are separate workloads. Common original K/V ingress, 8,389,632 B per layer, is excluded equally.

| Layer | Ordinary primary | Ordinary no-mark | Ordinary raw full K | RMS primary | RMS no-mark | RMS raw full K |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 19,532,672 | 19,826,816 | 12,912,384 | 24,095,616 | 24,593,280 | 17,381,376 |
| 13 | 24,009,856 | 21,124,224 | 13,013,504 | 27,806,336 | 25,625,728 | 17,419,520 |
| 27 | 12,832,384 | 12,624,512 | 10,675,200 | 19,597,440 | 19,064,704 | 15,364,352 |

All quantities are bytes. Raw full K plus selected V wins every comparison in this schedule, on Alice as well as CPython. This compares four observed calls; it does not establish a break-even point for a longer query sequence. At CPython layer 27, publishing the two packed snapshots costs 2,695,296 B. Publishing one after every seal costs 138,683,776 B. The older full-key compression schedule likewise needs each changed prefix to be republished. [Writer receipts](results/writer-00.json) · [Layer 13](results/writer-13.json) · [Layer 27](results/writer-27.json) · [Independent reconstruction](../review/aggregate-mass/code-writer.json)

Through 127 seals the moment summary adds 97,408 B of publication traffic and 532,676,608 integer multiply-accumulates. Its common key-block refetch is 4,161,536 B; the optional RMS norms separately refetch the same number of value bytes. These arithmetic counts and backing-line counts do not price all CPU/cache activity.

At the longer prefix the actual two-head cap/base/32-increment arrays occupy 8,843,264 bytes. One write and one full read already move 17,686,528 logical bytes. Repeated checkpoint accesses are larger. At the illustrative Alice layer-27 call they total 60,828,448 logical table bytes for the primary ordinary reader and 52,917,056 for the no-mark version, excluding other arrays and allocation. Scratch residency must be measured on any intended device before interpreting cold backing savings as a system improvement. [Detailed accounting](../review/aggregate-mass/review.md#writer-and-working-memory)

## Numeric boundary and prior work

Every deposited call finishes within the frozen exponent evaluator's numeric domain. The evaluator supports eight radix-256 digits. A valid BF16 block can need 68 bits after the proxy grid expands an otherwise supported native score gap, causing `IndexError` before any certificate is issued. The counterexample and a separately constructed original-word reproduction are retained. The frozen prototype therefore makes no all-BF16-input success claim. Its packed whole-index selector is implicit; all tested snapshots choose nibbles under the same fixed convention. [Independent boundary cases](../review/aggregate-mass/boundaries.json) · [Root reproduction](../review/root-aggregate-controls/wide-gap.json)

Variance-sensitive deterministic exponential-mass bounds and exposed-outlier peeling precede this experiment in Smirl's *Subquadratic Sparse Attention*, section 5.7. ReadKV also supplies precedent for query-adaptive reads from progressive stored K/V codes. The contribution tested here is the paid combination of local code-residual moments, subtraction of purchased squared errors, clipped row-specific gains and value-aware certificates. There is no claim of the first moment-based attention certificate or a measured improvement over those papers' implementations. [Pinned SSA source](https://github.com/jonsmirl/ssa/blob/0613e78d65db5b90ddba840d069fa66307faefed/paper/subquadratic_attention.md) · [ReadKV abstract](https://arxiv.org/abs/2610.11245) · [Independent prior comparison](../review/aggregate-mass/review.md#prior-work-and-remaining-question)

## Reproduction

`INPUTS-SHA256SUMS` pins the source/registration/capture dependencies. `RESULTS-SHA256SUMS` pins the fifteen initial primary, secondary and baseline result payloads. The later writer and synthesis files have a separate manifest so the original execution record is unchanged. Hash paths start at the repository root.

The generic runner accepts an explicit capture path and manifest digest. See the development [runner interface](../aggregate-mass/README.md) and the [independent full replay wrapper](../review/aggregate-mass/reproduce.sh). The capture review has its own offline model replay, with exact checkpoint and runtime identities. Root's [tabulator](tabulate.py) imports only the standard library and checks the result hashes, gate inequalities and comparison arithmetic; it does not replace the independent original-word replay.
