# What to use from the certified-attention studies

[Proof status](#proof-status) · [Reproduce the checks](REPRODUCE.md) · [K](../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [K3](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [K4f](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) · [Li](../../../investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md)

Start with **what the caller needs back**. An attention vector, the identities of sampled rows and a bound on the ordinary mass left unopened are three different answers. A faster way to compute the first need never list the second. Exact recovery of the second gives no small bound on the third.

The maintainer resolved [K](../../../records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) for certified output and [Li](../../../records/c9d1f63d-bf11-484f-8c61-2b18aa0b6910.md) for enumerating coordinated sample hits. Earlier reviews and hash-verified evidence use the original label **K5** for Li. The question ID and the reviewed criterion are unchanged.

| Question | Start here | What it establishes |
| --- | --- | --- |
| K · Can an index certify the output? | [Integer sums (PDF)](../../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) and [relative counts](../li-k-search/shallow-sampling/relative-issuer.md) | At dimension 128 with finite BF16 values and fixed heads, actual FP32 error is at most 1.439% of original weighted value RMS on the integer lattice, or 1.9% for the rational construction. Both return exact zero at zero RMS. |
| Li · Can an index return coordinated sample hits? | [Retrieval and its limits](retrieval.md) | The same original row IDs at every reached threshold under fresh independent row marks. The cost depends on the window, reported IDs, precision and grid. A flat first level at threshold one can force a linear report. |
| K4f · Does selective access pay over a growing cache? | [SmolLM3 with both readers packed](#smollm3-packing) and [Qwen with an appendable scan](qwen.md) | Packing split reduces the SmolLM3 savings to **2.04%** on six separate histories and **4.88%** on one carried history. On Qwen the unit of a query reverses the p95 comparison. |
| K3 · What remains unopened? | [Layer-13 result](../../../records/960edff5-716b-41d3-89d3-c0157599889d.md), [extra reads after sampling](../rolling-pilots/length-scaled-regions/dyadic/ordinary.md) and [Qwen examples](qwen-review.md) | On two finite panels, layer 13 certified less than 0.884% ordinary unopened mass with key-side p95 below a BF16 scan. Qwen tests retained mass. A visited key can lie outside the retained set. |

## Proof status

The [manuscript inventory](../../../lean/Manuscripts.md) traces TeX editions to verification entry points and follows the Lean files back to their written arguments. The [reproduction guide](REPRODUCE.md) separates finite controls, original-word checks and model captures.

| Claim | Verification | Scope |
| --- | --- | --- |
| [Original shared marks](../../../drafts/shared-mark-retrieval-fixed-bf16.pdf) | **Partial Lean proof** | [Sampling and gap laws](../../../lean/KVReads/SharedMarks/README.md) include adaptive masks and histories. The paper composes these transitions analytically. |
| [Charged BF16 reader, 5% RMS](../../../drafts/shared-mark-retrieval-fixed-bf16-v3.pdf) | **Main theorem checked in Lean** | [One executable receipt](../../../lean/KVReads/SharedMarks/ChargedFixedBF16-v3.md) covers masks, issued FP32 words, confidence, reads and work for a fixed exogenous call under the bounded paid-envelope hypotheses. |
| [Integer halfspace sums, 1.439% RMS](../../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) | **Main theorem checked in Lean** · [Note for v2 readers](../../../drafts/certified-attention-from-integer-halfspace-sums-v2.md) · [Proof and replays](../../../lean/KVReads/Halfspace.md) · [Numerical review](rounding/review.md) | The writer builds the index and the paid query returns the certified words on every tape. The proof includes the growing-precision extension, the capped sampler and its exhaustive fallback. The [earlier 3.6% estimate](../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) applied to the same reader. |
| [Relative counts, 1.9% RMS](../li-k-search/shallow-sampling/relative-issuer.md) | **Written proof** and [independent checks](../../../records/492a4c08-ffe2-4755-bdfa-430f5d782a1c.md) | This construction uses rational inputs and a different [signed-zero convention](../li-k-search/shallow-sampling/signed-zero-correction.md). A negative underflow may emit `0x80000000` where the older encoder emits `0x00000000`. |
| [Li · Coordinated retrieval](../../../records/70de6069-78be-4940-b330-5423a47c2ecb.md) | **Written proof**, [criterion review](li-math/enumeration-review.md) and finite controls | Exact enumeration on a supplied grid meets the fresh-mark alternative. The caller still needs to select a grid, pay for stopping and handle any dense recovery. |
| [One paid threshold per head](../li-k-search/shallow-sampling/proof.md#a-paid-one-level-threshold-and-fp32-output) | **Written proof** and [independent review](../li-k-search/review/shallow-core/review.md#coarse-normalization-and-actual-fp32-output) | For 128-dimensional rational keys and queries, finite BF16 values, fixed head count, a bounded window and polylogarithmic widths, expected query work and aligned reads are sublinear. This includes selecting the threshold before sampling. The emitted FP32 vectors meet the 5% original weighted-RMS tolerance simultaneously with probability above 95% per call. |
| [Independent finite marks](../li-k-search/rational-inputs/finite-marks.md) | **Written proof** and [independent replay](../../../records/ffcb4aa5-46ce-4ef7-b196-cf8cff7105fa.md) | The one-level output guarantee accounts for the bias of discrete sampling with $2^B \ge n$ mark values. The bounded-envelope Lean theorem above uses fresh continuous marks. |
| [SmolLM3 lifetime totals](packing.md#construction-plus-the-entire-walk) and [Qwen](qwen.md) | **Measured traffic** and [independent replays](REPRODUCE.md) | Finite histories and specified layouts. These comparisons measure bytes. Serving latency and approximate feedback remain untested. |

The charged proof was rebuilt from the unchanged sources with warnings treated as errors. The [v3 commands](../../../lean/KVReads/SharedMarks/ChargedFixedBF16-v3.md) produced 31 named axiom reports and audited 4,121 shared-mark and 254 moment declarations. This check covers the bounded-envelope algorithm only. The integer and relative-count proofs establish zero call-wide failure probability for their respective output contracts. Lean checks the integer construction under the manuscript’s bit tariff. The relative-count and Li results have written proofs. The charged BF16 development covers a different construction.

The [scope note](../../../lean/KVReads/Halfspace.md#scope-of-the-formalization) explains the boundary. The integer reader can aggregate without reporting a list of hits or bounding the ordinary mass of unopened rows. The [native dyadic guarantee](../rolling-pilots/length-scaled-regions/dyadic/proof.md) is a separate conditional argument. Its empirical comparisons require their own call traces, source words and lifecycle bills.

## How to read the measurements

### SmolLM3 packing

The [completed native replay](packing.md#what-the-replay-checks) covers all seven histories. See the [lifetime totals](packing.md#construction-plus-the-entire-walk), [query p95](packing.md#query-tails-with-both-layouts-packed) and [PG-19 64K loss](packing.md#where-the-savings-go).

The “split reader” link in [What changed](packing.md#what-changed) describes the [pre-native packing protocol (archived)](../rolling-pilots/length-scaled-regions/paid-query/split-packing.md). The replay above answers the question that protocol left open.

The packed SmolLM3 comparison grants split the reached grid, paid origins and completed marks. It isolates the two layouts on the same operands. The 5,760 receipts include histories sharing text, reused position seeds and redraws of the same operands. They do not represent 5,760 independent workloads.

### Qwen query units

On one dense teacher-forced Qwen history, the fixed eight-bit cap improved lifetime bytes and p95 for sums across three selected layers. Pooling the individual layer calls reversed p95. Both units were analyzed retrospectively. The routed policy used earlier calls on the same history. The [registration](../li-k-search/seal-boundary/registration.json) records the work order without an independent public timestamp. The [review](../../../records/35349bb0-7d1f-4c04-8b08-3eadd3e9303c.md) supports this descriptive comparison. K4f awaits maintainer acceptance.

## Which earlier work still matters?

- **Use the shallow bound for the geometric exponent.** It permits any fixed rational $63/64<\beta<1$ in place of $127/128<\beta<1$. Keep the [ordinary construction](../li-k-search/rational-inputs/proof.md) for rational comparisons, the [finite-mark variant](../li-k-search/rational-inputs/finite-marks.md) and the [adaptive-writer argument](../li-k-search/adaptive-history/proof.md). The [compact output](../li-k-search/rational-values/compact-format/proof.md) answers a different representation question for growing rational values.
- **Choose the output proof by input model.** [Exact signed sums](../../../records/904c501e-4f4b-45d0-b388-73bcb722b718.md) give the tighter numerical estimate on an integer lattice. Their query exponent is $1-1/500000$. [Relative counts](../../../records/10f83de3-ebc0-4548-87c6-de39ffb5a9fb.md) give a stronger geometric exponent and allow rational keys and queries. Both have enormous constants. At fixed BF16 precision, an [exact-key dictionary](../rolling-pilots/length-scaled-regions/paid-query/dictionary.md) is also asymptotically sublinear. Section 5.2 of the [v2 paper](../../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) compares earlier structures, including the static planar case.
- **Use packed split for the headline comparison.** The older unpacked prices isolate the effect of layout. The loss on PG-19 64K shows why a lower query p95 alone does not pay a writer. Neither comparison measures wall time.
- **Retire the early selectors as performance targets.** The [initial screen](../li-k-search/review/native-screen/review.md) required fallback. The [progressive packets](../li-k-search/review/heldout-reader/review.md) sometimes improved the first candidate bill but lost after certification. The [compact residual method](../li-k-search/review/small-scratch/review.md) brought that bill down against four-bit controls. Keep these as failure cases and checks on what to charge.
- **Use the eight-bit cap as the fixed Qwen baseline.** Keep the four-bit quadratic method for layer 27. Its advantage there explains why the [earlier layer choices](../li-k-search/seal-boundary/plan.md) beat every fixed method on lifetime bytes. In an [audit of all 1,920 emitted vectors](both-tests.md), quadratic was the only fixed reader whose outputs always met both targets. At 16 of its 96 RMS stops the paid mass test was still inconclusive. See the [independent reconstruction](qwen-audit/unit-check.md) for a position where the cost on one layer changes the ranking.

## What the original synthetic saving tells us

The [review](https://github.com/robbiemu/sufficient-work/pull/18#issuecomment-7643883940) asked whether the tree was getting credit for repeated keys. On the original 4,096 rows, only 128 keys are distinct. A [dictionary that factors powers of two out of the exact sums](../rolling-pilots/length-scaled-regions/paid-query/dictionary.md) reads **65,664 B** against the tree’s **354,944 B** and emits the same FP32 words. The plain dictionary reads 360,832 B. A small change in the representation of the sums reverses the ranking.

With 4,096 distinct keys along one axis, the tree reads **1,330,560 B** against 2,097,152 B for a raw dense call. Building it costs 35,582,720 B. This example isolates a query saving without duplication. The [measured fixture counts](../rolling-pilots/length-scaled-regions/paid-query/evidence/dictionary.json) also correct the separate 128-row modulo-127 example. Column 63 stays fixed and rows 0 and 127 coincide, leaving 127 varying coordinates and 127 distinct keys.

## Why the theorem and the replays need separate assessments

With polylogarithmic key and query widths, the deterministic issuer’s worst-case query bound is sublinear. Its [writer](../li-k-search/shallow-sampling/relative-issuer.md#storage-and-query-accounting) places each row in an all-row tree and one value bucket for each of 128 coordinates. At $n=65{,}536$, even the limiting power $n^{63/64}$ is about $0.841n$ before the precision factors and constants. This illustrates why the asymptotic upper bound alone says little about the 64K byte bill.

## What to test next

For retrieval, price a practical way to choose the threshold before fresh marks, then charge the caller’s stop and every dense recovery on the same run. For the reader comparison, freeze both a routing policy and a query unit before a new independent history. Price the extra work needed to guarantee both targets at one stop. The observations here come from fixed traces. They do not establish serving latency or generalization to approximate feedback.

## Which revision am I reading?

The [review response](../rolling-pilots/length-scaled-regions/paid-query/README.md) and [long research account](../li-k-search/README.md) preserve their reviewed bytes. Their statements about missing SmolLM3 inputs, branch separation and GitHub write access describe the [earlier handoff](https://github.com/robbiemu/sufficient-work/commit/b2b8b29e785c4f17bef5d6ee827acde73e188201). For split packing, see the [completed native comparison and earlier protocol](#smollm3-packing). The [v2 result](../../../records/904c501e-4f4b-45d0-b388-73bcb722b718.md) and [assessment](../../../records/9a0090ad-f80c-41fc-9f3e-b07b9d3a791c.md) supersede the older accuracy estimate. The [archived manifest](archive/b2b8b29/DEPOSIT-SHA256SUMS) identifies the exact catalog and K page before the new questions. The [verification command](REPRODUCE.md) checks that only those two paths moved and every original digest stayed the same.

The original result and review IDs remain under K. The new [window](../../../records/4e1d2b67-7a9a-498d-b832-c8247056b915.md) and [pool-size](../../../records/7a91271c-b8de-42bf-b21d-579072bfa6e6.md) corrections narrow two summaries. The [window review](li-math/window-check.md) covers the earlier statements. The [current Li review](../../../records/abb7d6ae-c8d5-4b42-bcb0-33ef2c8678ad.md) checks the explicit enumeration criterion.
