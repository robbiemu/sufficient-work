# What to use from the certified-attention studies

[Reproduce the checks](REPRODUCE.md) · [K](../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [K3](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [K4f](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) · [K5](../../../investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md)

Start with **what the caller needs back**. An attention vector, the identities of sampled rows and a bound on the ordinary mass left unopened are three different answers. A faster way to compute the first need never list the second. Exact recovery of the second gives no small bound on the third.

| Question | Start here | What it establishes |
| --- | --- | --- |
| K · Can an index certify the output? | [Relative-count proof](../li-k-search/shallow-sampling/relative-issuer.md) | With fixed heads, rational keys and queries of dimension 128 and finite BF16 values, the actual FP32 error is below 1.9% of positive original weighted value RMS. Zero RMS gives exact zero. This is a constructive bound with very large constants. |
| K5 · Can an index return coordinated sample hits? | [Retrieval and its limits](retrieval.md) | The same original row IDs at every reached threshold under fresh independent row marks. The cost depends on the window, reported IDs, precision and grid. A flat first level at threshold one can force a linear report. |
| K4f · Does selective access pay over a growing cache? | [SmolLM3 with both readers packed](packing.md) and [Qwen with an appendable scan](qwen.md) | Packing split reduces the SmolLM3 savings to **2.04%** on six separate histories and **4.88%** on one carried history. On Qwen the unit of a query reverses the p95 comparison. |
| K3 · What remains unopened? | [Ordinary mass continuation](../rolling-pilots/length-scaled-regions/dyadic/ordinary.md) and [two opposing examples](qwen-review.md) | A bound on emitted error and a test on ordinary retained mass can disagree in either direction. K3 also needs an account of the original keys actually opened and a comparison on its specified traces. |

## Which earlier work still matters?

- **Use the shallow bound for the geometric exponent.** It permits any fixed rational $63/64<\beta<1$ in place of $127/128<\beta<1$. Keep the [ordinary construction](../li-k-search/rational-inputs/proof.md) for rational comparisons, the [finite-mark variant](../li-k-search/rational-inputs/finite-marks.md) and the [adaptive-writer argument](../li-k-search/adaptive-history/proof.md). The [compact output](../li-k-search/rational-values/compact-format/proof.md) answers a different representation question for growing rational values.
- **Use the 1.9% bound for accuracy.** The [3.6% paper](../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) remains a simpler route through exact signed aggregates, actual rounding and executable controls. For fixed BF16 keys a [dictionary](../rolling-pilots/length-scaled-regions/paid-query/dictionary.md) already gives an asymptotic shortcut. [Prior work](../rolling-pilots/length-scaled-regions/paid-query/related-work.md) also supplies reusable fixed-dimensional attention structures. The useful contribution is the explicit cost and numerical guarantee.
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

The [review response](../rolling-pilots/length-scaled-regions/paid-query/README.md) and [long research account](../li-k-search/README.md) preserve their reviewed bytes. Their statements about missing SmolLM3 inputs, branch separation and GitHub write access describe the [earlier handoff](https://github.com/robbiemu/sufficient-work/commit/b2b8b29e785c4f17bef5d6ee827acde73e188201). Use this directory for the completed native comparison and current reading order. The [archived manifest](archive/b2b8b29/DEPOSIT-SHA256SUMS) identifies the exact catalog and K page before the new questions. The [verification command](REPRODUCE.md) checks that only those two paths moved and every original digest stayed the same.

The original result and review IDs remain under K. The new [window](../../../records/4e1d2b67-7a9a-498d-b832-c8247056b915.md) and [pool-size](../../../records/7a91271c-b8de-42bf-b21d-579072bfa6e6.md) corrections narrow two summaries. [K5’s independent assessment](li-math/window-check.md) checks the revised statements. The evidence makes no editorial change to K or its subquestions.
