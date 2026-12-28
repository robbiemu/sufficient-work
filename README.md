# Sufficient Work

Algorithms and complexity for machine learning.

## Research question

**When can an ML algorithm do less work while still giving us a checkable guarantee about the result?**

We measure savings against a baseline on the same inputs. We count preprocessing, verification, and any extra work needed when a check is inconclusive.

We’ve resolved one of four main questions, **[certified KV-cache reads (K)](#resolved-main-questions)**. Three remain open. The [research map](investigation/README.md) also records [two resolved subquestions](#resolved-subquestions), Li and ReKV.

- **[Quantization calibration (C)](investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md).** We can recover every mask’s exact loss for a tiled quantizer. Can we predict when screening will save time on a new job, given the outputs the caller needs and how often the inputs change?
- **[Hadamard sign selection (H)](investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md).** Can one shared sign mask control low-bit layer error at competitive calibration cost? For any supplied Hadamard matrix, can a deterministic algorithm match the known peak bound in near-linear time?
- **[Training-data selection (T)](investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md).** A strict cutoff saved 83.8% of complete candidate evaluations in one replay. When does screening save time on a live backward pass?

[Results](#results-at-a-glance) · [Published questions](#results-on-published-questions) · [Selection and quantization](#selection-and-quantization) · [Progress graphs](#progress-graphs) · [Open questions](#open-questions) · [Other accomplishments](#other-accomplishments) · [Root question R](investigation/R.md) · [Mermaid diagram](investigation/DIAGRAM.md)

## Resolved Main Questions

- **[K · Certified KV-cache reads](investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md).** A decoder can certify its attention output with **sublinear reads** of a growing cache. An append-only index stores exact counts and signed value sums. These summaries account for rows the decoder leaves unread. For 128-dimensional finite BF16 inputs and a fixed number of heads, the Euclidean error of each returned FP32 vector against dense attention on the same inputs is at most **1.439% of the original attention-weighted value RMS**. The guarantee holds simultaneously with zero failure probability.\
  Lean checks the output, index construction and worst-case query cost, including metadata and aligned 128-byte reads. The result extends to keys and queries on a fixed integer lattice with polylogarithmic bit widths. The constants are large. At the two native 64K checks, the index cost 192,640 B and 193,024 B more than dense. [Resolution](records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) · [Paper (PDF)](drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) · [Note for v2 readers](drafts/certified-attention-from-integer-halfspace-sums-v2.md) · [Lean proof and replays](lean/KVReads/Halfspace.md) · [Independent review](records/c897d6f7-5758-4b34-837c-68e7ec259327.md) · [Rounding review](records/9a0090ad-f80c-41fc-9f3e-b07b9d3a791c.md)\
  A separate [written proof for rational keys and queries](records/10f83de3-ebc0-4548-87c6-de39ffb5a9fb.md) uses relative counts to guarantee **1.9%** at the same RMS scale with finite BF16 values. [Proof status](artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status) · [Earlier 3.6% paper (PDF)](drafts/certified-attention-from-integer-halfspace-sums.pdf) · [First edition (PDF)](artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/archive/e0c0c0d/certified-attention-from-integer-halfspace-sums.pdf)\
  *[@robbiemu](https://github.com/robbiemu) (research direction) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, original integer reader, Lean and independent checks) · ChatGPT 6 Pro (review, direct proof and manuscript contributions) · GPT-6.2 Astra (growing precision and relative counts in ChatGPT)*

## Resolved Subquestions

| Question | What the adopted decision establishes | What remains open |
| --- | --- | --- |
| [ReKV · RefineKV re-scoring](investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md) | On a matched family of four caches, one score refresh saved **17.5%** in mean charged bytes against the best common fixed order at the same tolerance. [Decision](records/22e419bf-f35b-49b4-820b-1a69f97fa4e3.md) | How often do those savings survive on decoder workloads and repay the execution cost? |
| [Li · Coordinated sample retrieval](investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md) | An index can recover exactly the row IDs a full scan would sample on a supplied threshold grid, with sublinear expected work under the stated growth conditions. [Decision](records/c9d1f63d-bf11-484f-8c61-2b18aa0b6910.md) | What does it cost to choose and stop at levels adaptively, including dense fallback? |

The [catalog](catalog/investigation.json) records the three adopted decisions. For a new resolution, [someone outside the author group must review the result against its criterion](CONTRIBUTING.md#map-and-editorial-review) and a maintainer must adopt the decision. The [outside review queue](docs/tc-criteria.md#resolution-queue) identifies the criteria and results for T1c2, GF1, C4 and C4a.

## Results at a glance

| Result | What it covers | Practical check |
| --- | --- | --- |
| [K · Resolved](#resolved-main-questions) | A deterministic reader certifies attention outputs with sublinear reads on the stated integer lattice. | The proof has large constants. A [separate rolling reader](records/85e4e1f5-9dd9-4370-9764-53820b9e2d16.md) saved 5.78% of charged bytes on three decoders at its own 5% error target. |
| [H1 · Large banks](#sao-et-al-open-problem-2) | For any supplied Hadamard, one mask meets the requested peak bound in near-linear time when there are at least as many vectors as coordinates. | The early exit passed on all 1,048 tested Qwen4 table–bank pairs. Small banks for arbitrary tables remain open. |
| [C · Measured calibration time](#what-must-calibration-retain) | For a frozen W4A8 projection serving two batches, the screen returned the same 65 weight choices as direct optimization. | On Qwen2.5-7B, [total time from measured components](artifacts/pr22-cost/menu/RESULTS.md) averaged **4.78% less** than the fastest fixed direct method. This retrospective comparison required masks alone. Pricing and reuse can change the outcome. |
| [T · Cutoff replay](#what-saves-work-on-a-cutoff) | At a strict cosine cutoff of ¼, screening stopped early on **83.8%** of candidates and kept all 912 positives. | At zero it saved no evaluations. A live backward pass still needs a timing comparison. |

## Results on published questions

### Sao et al., Open Problem 2

**[H1 · Shared signs for a fixed bank](investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).** The large-bank condition meets our current goal for [the peak question](https://arxiv.org/html/2609.05641v1#S10). Given $m\ge d$ vectors of width $d$ and any supplied Hadamard, a deterministic algorithm selects one mask meeting the peak bound in $\widetilde O(md)$ exact-real operations, including setup. For matrix products the condition is $M+N\ge K$, where $K$ is the inner dimension. A certified early exit passed on two tables for each of 199 regenerated instances from the authors’ experiments and on all 1,048 Qwen4 table–bank pairs, including 992 with both operands and 56 with weights only. The proof’s worst-case walk is impractical. [Sylvester–Walsh](drafts/deterministic-walsh-sign-selection.pdf) covers every bank size. For arbitrary tables, the unrestricted small-bank case remains open. [Paper (PDF)](drafts/shared-signs-from-a-table-or-circuit-v3.pdf) · [Illustrated proof guide](drafts/shared-signs-from-a-table-or-circuit-guide.md) · [Lean proof](lean/WalshSigns/Scan/README.md) · [Blind review](records/c7f03a22-5ca7-434b-a25c-574c456eafae.md) · [Worked repair](drafts/shared-signs-from-a-table-or-circuit-guide.md#9-what-ran-in-practice) · [Practical test](artifacts/h1-qwen4/README.md) · [Independent replay](records/cdf9a7a5-1458-4c9e-ac5a-5ba2f179ef5c.md)\
*OpenAI Codex (GPT-6.3 Astra)*

### LESSER §6

**How reliably can a cheap ranking predict the update?** [LESSER](https://arxiv.org/html/2610.03702v1#S6) reports aligned updates despite substantially different selections. In our [selection paper](drafts/sharp-probe-limits-for-gradient-selection.pdf), one adjacent swap can keep **15 of 16 winners** and reverse the centered update. Kendall correlation is then $1007/1008$. The two comparisons use [different rankings and centering rules](docs/tc-manuscripts.md#selection).

[T1c2](records/a9af9efb-5253-47e9-9053-dc5706852cfa.md) gives sharp worst-case counts of full gradients up to the approval decision. The validation gradient, projections and lengths are public. Each fixed failing panel of 64 may be approved at most 5% of the time.

| What the diagnostic certifies | What it must approve | Fewest probes in the worst case |
| --- | --- | ---: |
| Kendall correlation at least ½ | Every identical order | 14 |
| At least 12 of 16 winners | Every identical winning set | 31 |
| All 16 winners | Every identical winning set | 62 |
| Defined centered cosine at least 0.8 | Every identical winning set with defined cosine | 62 |
| The same direction target | At least 10% probability on each panel with cosine above 0.999 | [64](records/9f9aa35a-b848-46c5-8769-7ccdaa01594c.md) |

On [eight fresh requests](artifacts/tc-followup/reports/measurements.md) spanning four panels at two Pythia scales, readout alone met the ranking target on **3/8** and the direction target on **1/8**. Choosing depth from the query raised those counts to **8/8** and **7/8**. A separate 32-row pilot approved seven chosen rankings. Its resident CPU time including fallback fell 9.96% at 70M and 12.47% at 160M. All eight chosen rankings were good. On 70M GSM8K, [47.33% of uniform samples](artifacts/pr22-review/pilot/README.md) would approve the ranking even though the centered cosine was **0.766**. The timed sample refused. A ranking approval cannot certify direction.

Coverage also depends on the proxy. On a [separate 70M readout test](artifacts/tc-followup/reports/measurements.md), the pilot refused all 63 failing rankings and the one passing ranking.

[Why the distinction matters](lean/ProbeLimits/README.md) · [Unseen workloads and backward-pass costs still to test](docs/tc-criteria.md#t-and-lesser-6)

### Sao et al., Open Problem 4

**Even both singular-value lists can miss the cost of sharing a weight.** In the [shared-factor paper](drafts/when-two-products-share-a-quantized-factor.pdf), the two outputs can reach their individual nuclear error floors together exactly when their output Gram matrices commute. For two perpendicular unit vectors the best equal error is zero. Rotate one to 45° and it rises to 0.30656. A bit choosing between two designs reduces the expected error to 0.20711.

[GF1](records/e9c78104-76f1-4c8d-9702-1e87ac33faa6.md) assumes both products have operator norm at most one, a joint sender, free real axes and in-range adjacent ternary rounding with scalar and product means preserved within each design. It gives the [complete tradeoff in a plane](lean/SharedAxes/Plane.lean). The [C4 and C4a results](#fixed-grid-contractions) address scalar and matrix obstructions on fixed grids. [GaugeFloors](records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) and the [full published question](https://arxiv.org/html/2609.05641v1#S10) remain open.

A [one-bit obstruction](records/1a48d32c-1c2b-4bf6-a09b-3b5f8c299911.md) also rules out any fixed list of low-order moments as a general answer. On a ternary grid with one shared bit, two scalar sources can agree through any specified order and have different optimal distortions. For the [degree-three pair](artifacts/tc-overnight/shared/theory/check_one_bit_moments.txt), the minima are $477/3584$ and $479/3584$ at budget $11/448$. The number of source atoms can grow with the order. [Written proof](artifacts/tc-overnight/shared/theory/one-bit-moments.md) · [Review](artifacts/tc-overnight/reviews/one-moment/review.md)

## Selection and quantization

### What saves work on a cutoff?

| Setting | Result | Limit |
| --- | --- | --- |
| [T · Full-gradient cutoff](artifacts/tc-followup/progressive/README.md) | At a strict cosine cutoff of ¼, the scan stopped early on **5,576 of 6,656 candidates (83.8%)** across 104 first queries. It kept all 912 positives. | At zero it saved nothing. [Candidate block visits](artifacts/tc-followup/reviews/cutoff-counts/review.md) were 28,196 with continuation, 50,464 with restarts and 47,616 direct, plus 744 query blocks each. These are replay counts. |
| [T1b · Mean validation gradient](records/a8714f86-1f02-4030-89f5-ebd8e24758ac.md) | Across two held-out panels, grouped screening beat the fastest tested full-head method at **16/16 tuned settings**. One Qwen/CPython case took 7.21 ms with planning versus 25.25 ms. | **0/16** wins at zero. The resident head comparison includes a separately timed plan and excludes feature extraction. It measures a different task from the full-gradient scan. |
| [T · Strict cutoff](records/0dfc1a71-53e4-4366-9a95-97ffe1251bf3.md) | Order the crossings of 64 fixed affine scores once. At most **7** exact replies locate the cutoff mask, saving at least **57** evaluations per prepared request. | Direct evaluation won every original one-use comparison with setup charged. [Why endpoint rounding matters](artifacts/tc-followup/affine/README.md) |

### What must calibration retain?

[**What must an exact calibration service remember?**](drafts/information-cost-of-tiled-calibration.pdf) For a frozen tiled W4A8 projection, the original inputs can be discarded after pricing both choices. Across 168 Qwen2.5-0.5B projections, the [signed tables](artifacts/tc-overnight/reports/calibration.md) took **115,420 bytes** against **23,199,744 bytes** of distinct original BF16 inputs, a **201× reduction** in retained bytes for those losses. Lists answering only optimal-decision requests were [estimated at 28,058 bytes](artifacts/tc-followup/reports/calibration.md). Before computing the losses, [a check using only dimensions](artifacts/pr22-cost/RESULTS.md#a-check-using-dimensions-alone) predicts a space saving on **256/256** input banks across Pythia-160M and Qwen2.5 at 0.5B and 7B.

| Question | Result | Limit |
| --- | --- | --- |
| [C · Retained information](records/9afbc65c-b984-40b1-8c1f-63b855b48a90.md) | At 4,864 × 896, returning a W4A8 mask and its minimum first loss for every budget on the second loss can require **76,622 bits**. **83,792 bits** suffice to recover both losses of every mask. | The lower bound uses extreme exponents and gives the reader the weights and encoded activations. The encoder still evaluates both alternatives. |
| [C · Calibration time](artifacts/pr22-cost/README.md) | Across **376 projections**, the same mask screen beat five direct methods on each model’s refresh total at every request count from 1 to 64. At 64 the estimated total time including capture was 3.0%, 0.5% and 4.4% below eager direct on Qwen2.5-0.5B, Pythia-160M and Qwen2.5-7B. | Asking for the exact price erased the saving on both smaller models. For priced 7B replies the mean saving through delivery was 16.30 s initially and 2.77 s in a [rerun with stronger controls](artifacts/pr22-cost/wide/RESULTS.md#does-the-stopping-point-matter). The method orders also changed. |
| [C · A range of budgets](artifacts/pr22-cost/menu/README.md) | When asked for **65 choices** per projection, an interval test certified 374 of 376 menus from bounds alone. On 7B the measured components summed to **482.69 s** on average against **506.93 s** for the fastest direct method, including capture, fallback and disposal. | This retrospective test used the same inputs and requested masks alone. The interval test beat all four direct methods on each model. Simpler screens were slightly faster on the two smaller models. |

**How much do the extra choices buy?** On the refreshed inputs, [one mask per projection](artifacts/pr22-review/one-mask/README.md) served every feasible second-batch ceiling on **135 of 376** projections at the exact first-batch optimum. Allowing 1% extra squared error on the first batch raised that to **357**. Every ceiling still holds. This measures reconstruction error. It gives no guarantee about model accuracy.

[Three papers and proof guides](#selection-calibration-and-shared-weights) · [Criterion audit](docs/tc-criteria.md) · [Review inputs and findings](docs/tc-manuscripts.md#proof-revisions-reviewed)

### Further results across the four branches

- **K · Decoder traces.** Our broadest growing-cache comparison uses one rolling certificate to skip value refinements on three BF16 decoders at nominal 16K, 32K and 64K. It certified 179,520 sampled head outputs within 5% weighted value RMS. Against the cheapest tested complete encoding per tile, it saved 5.78% across the 22 sampled queries per history and all charged construction, appends and seals. All 396 sampled stack positions improved. Lean links the directed scan to the issued group bounds and charges the same tile decisions in the ordinary byte ledger. [Cited proof draft (PDF)](drafts/certified-value-refinement-for-growing-kv-caches-directed-v2.pdf) · [Lean formalization](lean/KVReads/RollingValue/DirectedSnapshotOverview.md) · [Three-model result](records/85e4e1f5-9dd9-4370-9764-53820b9e2d16.md) · [Independent replay](records/b23b5abb-c0a3-44aa-b45b-8984102b9dca.md)\
  *[@robbiemu](https://github.com/robbiemu) (growing-cache comparison) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)*
- **[ReKV3a · Warm GQA timing](investigation/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md).** On a GB10, the immediate ReKV reader took **59% of tuned dense time** at the median over 16 paired Qwen2.5-1.5B layer replays. It won 15 cases over 64 BF16 appends each. Charging cache installation and graph setup gave 84% and 13 wins. Layer 27 accounted for 96.6% of the measured saving with setup. Layer 0’s median favored the arm that ran first. Including first-use runs made ReKV slower overall. Both readers passed the 5% output check against the largest visible value norm. This measures layers 0 and 27 near 32K, with a different reader from the one that settled K. [Engineering note](drafts/rekv-warm-gqa.note.md) · [Paired replay](artifacts/kh-sprint-2026-12-19/k/README.md) · [Independent check](records/591cb0bf-ab7b-4260-aa78-34bcb7095fe6.md)\
  *OpenAI Codex (GPT-6.3 Astra)*
- **K3.** A growing layer-13 reader left 7–32 whole 128-row exact key tiles unread per routed warm transfer call. Across two panels its largest issued ordinary missed-mass bound was below 0.884%, and every head certified 5% weighted value RMS. It saved 899.6 MB of lifetime traffic against matched packed static across 24 histories. Paired p95 also fell at 32K on both transfer workloads and at RULER 24K. Both 16K transfer tails and PG-19 24K remained positive. The same route lost the joint paired tail at three other layers. A conditional index gives ordinary-mass guarantees and adaptive sample retrieval when it can maintain sufficiently tight query caps. [Regional result](records/960edff5-716b-41d3-89d3-c0157599889d.md) · [Independent review](records/e0bf06bd-2844-4634-bdfe-5faedda94333.md) · [Cross-layer transfer](records/b30f833c-5253-424d-8b74-756f3eb8ede3.md) · [Ordinary mass](records/cc069123-1b81-4e9b-a39b-1b280ae5a48e.md) · [Shared samples](records/0e12e8fa-f953-436a-a9ea-071ad000d09e.md) · [Paid index tests on three decoders](records/46165cec-6cf0-4277-9123-92f7efc92916.md)\
  *[@robbiemu](https://github.com/robbiemu) (regional output test) · OpenAI Codex (GPT-6.2 Astra)*
- **K4a.** At layer 0, immutable staged BF16 keys and centered value selection beat the matched full exact-key reader on all 770 calls in two 385-call histories. Each history crossed three seals. Their joint savings were 33.02 MB after writing and appending the representation. Every head certified 5% weighted value RMS. Paired p95 fell by 5,376 B on PG-19 and 17,280 B on RULER. [Repeated-seal result](records/7e83eb54-6f89-4afd-8aa6-d70e4fbcb5f9.md) · [Independent review](records/49769be0-6265-4445-bea7-88a3dffd091e.md)\
  *[@robbiemu](https://github.com/robbiemu) (investigation direction) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)*
- **K4f.** With both first passes packed, the shared-mark reader used 2.04% fewer bytes than split over six separate SmolLM3 layer-17 histories and 4.88% fewer over one continuous history. Both totals include fused writers and dense exits. Query p95 fell in all nine windows, yet PG-19 at 64K cost 2,696,576 B more over its lifetime. Split received the reached thresholds and completed marks for free. On one Qwen history, the eight-bit cap beat an appendable full-key scan at all 32 three-layer positions but had higher p95 across individual layer calls. [SmolLM3 lifetime totals](artifacts/kv-cache-reuse/paid-comparisons/packing.md#construction-plus-the-entire-walk) · [Independent review](records/938d7d80-b3e2-45b9-a40f-6fcf9d1ecf01.md) · [Qwen comparison](artifacts/kv-cache-reuse/paid-comparisons/qwen.md) · [Independent replay](records/35349bb0-7d1f-4c04-8b08-3eadd3e9303c.md)\
  *[@robbiemu](https://github.com/robbiemu) (comparison design) · ChatGPT 6 Pro (review and direct contributions to the reader controls) · OpenAI Codex (GPT-6 and GPT-6.3 Astra)*
- **K1b.** On twelve new layer-13 histories, the frozen selective coded reader certified outputs within 5% weighted-RMS error at pooled KV-group p95 reads below a full coded scan. With the prior-query feature disabled, modeled group p95 reads fell to 53.97% of dense K+V on PG-19 and 55.66% on RULER. [Held-out test and static comparison](records/f7cb91d6-c057-47a1-8360-308e4c4b16c4.md)\
  *ChatGPT 6 Pro (review and experiment proposal) · OpenAI Codex (GPT-6.2 Astra)*
- **K2.** With only public bounds and whole-pair reads, a deterministic single-head reader may need at least 95% of the pairs to guarantee error within 5% of the allowed value norm, even at equal scores. [Read lower bound](records/432bd29a-e978-4884-a364-d687394bd3c7.md)\
  *OpenAI Codex (GPT-6, GPT-6.2 Astra)*
- **K4a1.** The fixed staged reader fit 7,110 of 7,168 pinned 16K groups within 44% of dense reads under the packed-offset line model. Selecting a successful policy retrospectively covered 7,166 groups at 44% on logical bytes. [Fixed-policy replay](records/7697b28c-157f-4341-beeb-c184a265bbe7.md) · [Portfolio](records/643732cf-3302-4e0d-9f79-a0308d89015d.md)\
  *[Robert Thomas Collins (@robbiemu)](https://github.com/robbiemu) (direction) · OpenAI Codex (GPT-6, GPT-6.2 Sol)*
- **ReKV.** One refresh of RefineKV’s original scores saved 17.5% in mean charged bytes on four constructed caches against the best common fixed order on the same grid. The original box certificate required full expansion on the tested decoder checkpoint grid. [Resolved question](investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md) · [Proof and replay](records/e2dcfe08-a282-491c-8740-42e5d0f6e109.md) · [Decoder comparison](records/01c69cc2-2f07-4024-b069-c7d04c00fd0b.md)\
  *[@robbiemu](https://github.com/robbiemu) (re-scoring follow-up) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)*
- **C2a.** A five-scalar-per-column summary certified all 81,936 fixed-order rounding codes on a paired full-rank control. The shortest certified prefix was one column on each of six Qwen traces, including in the exact-input audit. [Result and replay](records/53c8ecc3-1096-432a-b245-dff778d6c1c6.md)\
  *OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)*
- **C3a.** Coarse BF16 summaries with exact refinement recovered the histogram's best scale in all 108 comparisons on each device. Finer cells certified more winners in one pass. Coarser cells used less accumulator storage and often needed a second pass. On a public WikiText stream with a separately calibrated fine scale bank, the exact histogram won all 40 paired A100 rounds when striped refinement needed a full reread. [Deferred-scale replay](records/11860bb4-bcce-4e98-aa5b-4ff295ec0dc8.md) · [Charged refinement](records/b4cd67b3-e485-4480-98ad-b0ddfa8b3553.md)\
  *OpenAI Codex (GPT-6, GPT-6.2 Sol)*
- **[H1b · Rectangular trades](investigation/d059178c-2f64-42ed-b2c8-b2a1e282de47.md).** A three-cycle at order four gives a valid Hadamard change outside the binary span of the legal rectangles at the starting table. Even allowing successive legal switches leaves two order-twenty tables disconnected. [Paper (PDF)](drafts/rectangular-trades-in-real-hadamard-matrices.pdf) · [Order-four Lean proof](lean/WalshSigns/Research/RectangularTrades.lean) · [Review](records/cec6cb30-8d9f-4b34-be52-0a31fb534399.md)\
  *OpenAI Codex (GPT-6.3 Astra)*
- **[H1c · One mask before the edits](investigation/2661f81e-190a-408f-9eec-c4645830b102.md).** For the all-ones input, one mask meets the peak bound for every sign Hadamard within $\Theta(d\sqrt{\log d})$ changed entries of Walsh. This order is sharp even with the first row and column fixed. A selector that reads the changes may choose a different mask. [Proof and example](artifacts/kh-sprint-2026-12-19/h1/cube.md) · [Review](records/423403a1-1fe2-4632-a51b-6e182d166b6a.md)\
  *OpenAI Codex (GPT-6.3 Astra)*
- **[H2 · Shared INT4 masks](investigation/c75afd13-1451-47a0-9fdb-85c52ca1ef92.md).** At Qwen4’s first shared down projection, we froze one mask per table and coded both operands at four bits. In a post hoc check, Walsh and the Paley product each reduced squared output error on all 768 held-out documents versus plain rotation. Across six domains, total squared error fell 18.1–30.7% versus plain and 1.52–5.84% versus the best cost-matched search winner per domain. A third table passed the peak test and failed the comparative error tests in all six domains. On Qwen2.5, a shared mask passed four full MLP tests. Plain Walsh had lower total squared error in all four, and 7 of 20 post hoc subgroup tests exceeded the comparative p99 limit. [Qwen4 tests and failures](artifacts/h1-qwen4/layer-error.md) · [Independent replay](records/6b0b4336-715b-4e2c-80bf-784b15c5b827.md) · [Qwen2.5 cohorts](artifacts/kh-sprint-2026-12-19/h2/exposure.md) · [Shared-mask replay](artifacts/kh-sprint-2026-12-19/h2/README.md) · [Earlier replay](records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md)\
  *OpenAI Codex (GPT-6 and GPT-6.3 Astra) · ChatGPT 6 Pro (comparison proposal) · ChatGPT 6.3 Pro (post hoc analysis)*
- **T2a.** On tested Qwen and GPT-2 bundles, staged class-block screening beat the fastest tested dense scorer in four of 16 cases at tuned cutoffs and in zero of 16 at cutoff zero. [Shared-pivot replay](records/d9afdea2-9872-456c-acba-c515310bd8e6.md)\
  *OpenAI Codex (GPT-6, GPT-6.2 Astra)*

## Progress graphs

[![K has the only solid gold check. Only H1 has a dashed outline. The GF1 and T1c2 results reach the ends of their own spokes.](artifacts/research-coverings/research-coverings.svg)](artifacts/research-coverings/research-coverings.svg)

Read each spoke from **0% at the center** to **100% at its own target**. Colors show overlapping results. Distances are editorial estimates of how much of each target the evidence covers. A point at the edge can answer a narrow question while the rest of the branch stays open.

| Graph | What the evidence covers | Where work remains |
| --- | --- | --- |
| **K · Solid gold check** | The [adopted resolution](records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) uses the integer halfspace reader. | Minimum reads, unopened attention mass and serving latency. |
| **C · Individual results** | [Shared ternary weight](lean/SharedAxes/README.md) marks the exact test for reaching two error floors. [W4A8 information](lean/CalibrationInformation/README.md) reaches the fixed-bank storage target. [W4A8 decisions](artifacts/pr22-cost/README.md) adds a separate cost comparison. | A way to predict savings before a new calibration job and a general finite-rate invariant. |
| **H · Dashed H1** | [Full-table scan](artifacts/h1-qwen4/README.md) meets the peak goal for a known bank with $m\ge d$. | Arbitrary tables with much smaller banks and [held-out layer error](artifacts/h1-qwen4/layer-error.md). |
| **T · Individual results** | [Sharp probe limits](lean/ProbeLimits/README.md) cover four diagnostics and the additional direction coverage requirement on 64 candidates. | Prospective update-direction prediction and measured costs of resuming a backward pass. |

[Graph data and evidence](artifacts/research-coverings/coverings.json) · [How the graphs are drawn](docs/research-coverings.md) · [All questions and dependencies](investigation/DIAGRAM.md)

## Open Questions

The [research map](investigation/README.md) lists **63 open questions** including the [root question R](investigation/R.md), three main questions and 59 subquestions. The [criterion audit](docs/tc-criteria.md) distinguishes a proof under stated conditions from an adopted resolution. In particular, [C4 and C4a are ready for resolution review](docs/tc-criteria.md#resolution-queue). T1c2 and GF1 have matching proofs for their stated questions. All four remain formally open.

Expand a branch for individual questions, evidence and remaining tests.

<details>
<summary>K · Follow-up questions on certified KV-cache reads</summary>

On the output axis, the gold boundary follows the 98% estimate for the integer halfspace result. Rolling value refinement independently reaches 99%. The minimum read cost, a serving-time advantage and [K3’s question](investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) about ordinary attention mass on unopened keys remain open.

Recovering every [sampled row](records/70de6069-78be-4940-b330-5423a47c2ecb.md) can still leave most of that mass unread. At two PG-19 64K queries, the [SmolLM3 reader](records/2a268ccf-fba5-41a0-8eec-9a139b9d6afe.md) skipped 1,882 and 561 whole regions before reading row prefixes. After [extra reads](artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/ordinary.md) to certify at most 2.5% ordinary unopened mass, 410 and 2 whole regions remained unopened. The K4f output comparison excludes these extra reads.

The [native shared-mark reader](records/a31bd680-e72c-49c3-aa81-a3148162da32.md) targets 5% weighted value RMS with at most 5% failure probability per four-head call under fresh independent bits. Its growth proof assumes a uniformly bounded ratio of paid upper and lower weight estimates. The trace results leave that assumption open at longer lengths. The [CPU and Metal pilot](artifacts/kv-cache-reuse/rolling-pilots/README.md#device-timing) saved bytes without a consistent latency gain. Serving under approximate feedback remains open.

[Index and device pilots](artifacts/kv-cache-reuse/rolling-pilots/README.md) · [Growing-cache synthesis](artifacts/kv-cache-reuse/growing-sprint.md) · [Paid comparisons](artifacts/kv-cache-reuse/paid-comparisons/README.md)

K4f has a descriptive answer on one pinned history and remains open pending maintainer acceptance.

- [K is resolved](records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md). What is the least work a growing cache requires, and when can a reader beat certified dense in serving time?
  - [K1](investigation/1d48e13f-6d1f-4412-97b6-c9caf50d4070.md) How much key–value association must a page summary retain to replace raw reads under a stated output tolerance?
    - [K1a](investigation/2f86ab1f-4fe5-4a17-a2ca-7eb7e9899b1a.md) How many metadata bits per page are needed to read at most half the pages when one public key class is upweighted?
    - [K1b](investigation/f0247384-8ea4-4c67-8838-c8d20451306c.md) When do first- or second-degree score–value moments beat dense reads once metadata and append work are accounted for?
      - [K1b3](investigation/d06a6722-40fc-4e3e-95fc-e533001e1ee5.md) Which score features preserve the most value information at the same number of summary vectors?
      - [K1b2](investigation/b7586bd9-adb8-49fa-8a8b-1e2288f169b1.md) Can a streaming reader with up to four pages of lookahead recover the savings of global selection?
      - [K1b1](investigation/dc564b62-7a89-406d-ba42-b9a8fa821d73.md) Which shared value-page sets can certify the remaining groups within 48% of dense reads?
      - Follow-ups to [ReKV](investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md)
        - [ReKV1](investigation/ee3fa03a-c7b4-4872-a1bf-7e8d23bb5917.md) Can a refresh beat feedback that switches among initial rankings?
        - [ReKV2](investigation/b722ab1b-e9bc-4962-afe3-10dbc6d6cbd9.md) How often do refreshed rankings save exact work on decoder states?
        - [ReKV3](investigation/233e72d4-6c93-4e55-b961-cad8b7223d64.md) Can feedback repay its device execution costs?
          - [ReKV3a](investigation/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) Does certified compact attention pay during growing-cache decode? [Warm GQA layer tests](drafts/rekv-warm-gqa.note.md)
  - [K2](investigation/265b8204-fb91-4604-9d94-8c483145970e.md) What are the sharp read budgets with only public bounds, including randomized readers and separate key and value accesses?
    - [K2a](investigation/5b015514-8f1a-47da-b4d2-267a80b4a701.md) How early can an adaptive sampler stop on a flat cache while remaining accurate with high probability on every admissible cache?
    - [K2b](investigation/68eda7bf-19a5-4766-892f-561aac875c07.md) How do separate caps on key and value reads trade off as the allowed score spread grows?
      - [K2b1](investigation/25430c3f-da34-43eb-a0b6-62f8f7270aa3.md) At a fixed value-read cap, how many key reads become necessary near the boundary of the zero-key regime?
  - [K3](investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) Can the layer-13 guarantee on ordinary mass in unopened regions and the key-side p95 saving persist across layers and growing lengths?
  - [K4](investigation/655f7c95-d8c8-4345-ba06-c03bf711e926.md) Which read budgets meet a stated output tolerance on held-out decoder traces?
    - [K4a](investigation/7461a2a8-ef42-45f8-835d-0510f1ce557c.md) Can certified key retrieval beat a full BF16 key scan at p95 on both workloads with the same value policy?
      - [K4a2](investigation/84f5b5fd-08c2-4309-a81d-15ac965df9a1.md) Can mixed-radix BF16 key records recover the original 46% misses with the value choices held fixed?
      - [K4a1](investigation/f550fc5f-0ca7-40db-8cc3-f02ddb02107f.md) Can selectively opening exact keys preserve the savings from certified lattice values after charging rereads and completion?
    - [K4b](investigation/93448af4-8554-4638-9990-e8fc20e06f10.md) Do selective 32-token reads still save bytes when they can fetch entire 128-token packed records?
    - [K4c](investigation/a38c6a72-33c6-4328-a737-1945c2c6a49d.md) Do value centers and radii lower p95 reads enough to repay their metadata in both workloads?
      - [K4c1](investigation/51989f3b-366b-45fd-876b-9afb579867e7.md) How much can a finite-precision certificate save by retaining directions that let page contributions cancel?
    - [K4d](investigation/a80c8950-568f-4503-9c30-443017642a57.md) Does scanning all exact keys and fetching values selectively cut device traffic and decode time at matched error?
      - [K4d1](investigation/42d9af46-702d-4957-a1dc-a7d807b44415.md) Can a four-candidate E8 search or scale refit avoid more raw pages in the same 66-byte format and repay its append work?
      - [K4d2](investigation/729285c2-9c37-4383-9298-8cc3f481be4c.md) Which parts of lattice encoding or decoding can a different basis speed up while preserving the represented points?
    - [K4e](investigation/c7a638d4-3632-4f34-9ce2-5c767287fdf5.md) What byte cap lets each selector meet tolerance on all six heads of at least 95% of groups in every workload and context stratum?
    - [K4f](investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) With routing and the query unit fixed in advance, do the lifetime and p95 advantages persist on independent histories? What does it cost to certify both targets at the same stop?
  - Follow-up to [Li](investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md) · The [block reader](drafts/certified-candidate-generation-for-li.pdf#page=4) and the [geometric reader](artifacts/kv-cache-reuse/li-k-search/shallow-sampling/proof.md#a-paid-one-level-threshold-and-fp32-output) each pay for one starting threshold per head. When can a reader also pay for adaptive stopping and dense recovery across several levels while retaining sublinear expected work?

</details>

<details>
<summary>C · Deterministic sketches for quantization calibration</summary>

- [C](investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) Can deterministic sketches preserve a specified calibration loss or decision at lower total cost than full-data calibration?
  - The [tiled W4A8 proof](drafts/information-cost-of-tiled-calibration.pdf) answers the storage question. The [three-model follow-up](docs/tc-criteria.md#total-calibration-cost-under-c) charges setup, verification, optimization, fallback and reuse. When can a caller predict savings from the workload before running calibration?
  - [C1](investigation/08066a75-d0df-4c1e-bcc3-255b45902e0a.md) When does Frequent Directions beat exact Gram or direct scoring for a fixed candidate bank at a certified regret or winner guarantee?
    - [C1a](investigation/2dbc4fcf-ff4c-4819-a053-ce87a57a4d1a.md) Can a basis fitted once on pilot data replace repeated factorizations and still certify winners at matched state?
  - [C2](investigation/6750bb57-7218-4663-887e-8d6c189ef682.md) Can sketch intervals and exact fallback recover every full-Gram decision in sequential weight rounding at lower total cost?
    - [C2a](investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md) Which finer covariance summaries certify a longer prefix of the same sequential rounding path?
  - [C3](investigation/e3d781c3-9286-4798-9297-3328c593925c.md) What state suffices to select activation scales before or after seeing the candidate grid?
    - [C3a](investigation/2284ad62-ae84-4518-8bea-feb36bcd84a7.md) When can coarse BF16 moments certify the winner for a later scale bank more cheaply than counted histograms?
  - [C4](investigation/c6996cc8-c36b-422c-881b-dab42beecb1e.md) What is the smallest squared error attainable for a scalar contraction on fixed codebooks? [Supplement for arbitrary books](records/07691b9e-45c7-4d84-a774-78454dcf3d62.md)
    - [C4a](investigation/5000eda7-4ed3-44b1-927f-15741c4fd991.md) When is the nearest fixed-grid matrix product attainable? [Combined manuscript](drafts/fixed-grid-contraction-quantization.pdf)
      - [GF](investigation/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md) What information governs finite-rate product distortion across the models of [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10)?
        - [GF1](investigation/8b7b8fb5-a9b5-46a6-b0b1-938dbf3b70b6.md) When can two products sharing a rounded factor attain both individual nuclear floors? [Common axes](drafts/when-two-products-share-a-quantized-factor.pdf)

</details>

<details>
<summary>H · Deterministic Hadamard sign selection</summary>

- [H](investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) Can one shared mask control actual low-bit layer error, and can near-linear selection meet the peak guarantee for arbitrary supplied Hadamard matrices?
  - [H1a](investigation/068b1c63-d838-4d70-9789-ab8253dd52e7.md) Can a finite-arithmetic Walsh implementation select and verify a shared mask at competitive time and memory cost?
  - [H1](investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) Can the arbitrary-matrix peak guarantee be attained in near-linear time after accounting for matrix access and preprocessing?
    - **Any supplied sign table.** The [full scan](drafts/shared-signs-from-a-table-or-circuit-v3.pdf) costs $\widetilde O(d^2+md)$ including setup. [Tests on products from Sao et al. and Qwen4](artifacts/h1-qwen4/README.md) · [H1 results and limits](artifacts/kh-sprint-2026-12-19/h1/README.md)
    - **Walsh at any bank size.** [Deterministic sign selection (PDF)](drafts/deterministic-walsh-sign-selection.pdf) · [Lean formalization](lean/README.md#walsh-sign-selection-in-lean)
    - **Hadamards near a hidden Walsh table.** Let $A$ be a sign Hadamard of order $d=2^k$ and $C$ a signed, permuted Walsh table. Within $ad$ changed entries, the [real rank of $A-C$](artifacts/kh-sprint-2026-12-19/h1/trade_rank.md) is bounded in terms of $a$ alone. At exactly $d$ changes the [sharp maximum](artifacts/kh-sprint-2026-12-19/h1/minimum.md) is $\min(d,8)$. Given a polylogarithmic bound $a$, [reconstruction and signing](drafts/reconstructing-hadamards-near-walsh.pdf) meet the near-linear target even for one vector. Arbitrary sign edits can give full rank. [Scope and counterexample](artifacts/kh-sprint-2026-12-19/h1/scope.md) · [Rank review](records/5c847934-a782-48f6-a3b8-4fb37d9c283c.md) · [Reconstruction review](records/729f9523-dc36-41cd-b306-90d030664029.md)
    - [H1b](investigation/d059178c-2f64-42ed-b2c8-b2a1e282de47.md) Can rectangular trades generate every real Hadamard trade?
    - [H1c](investigation/2661f81e-190a-408f-9eec-c4645830b102.md) How far from Walsh can one mask work without seeing the edits? [Sharp radius and example](artifacts/kh-sprint-2026-12-19/h1/cube.md)
  - [H2](investigation/c75afd13-1451-47a0-9fdb-85c52ca1ef92.md) Can one mask reliably control held-out layer error and its tails at the same calibration cost as random seed search?
  - [H2a](investigation/cb9fc5ac-2045-4eef-9178-3a6cf8594631.md) Can a fast deterministic selector match the expected clipped-grid loss of a random shared mask up to a stated additive tolerance?
  - [H2b](investigation/ed8eaa41-5305-43aa-80b7-9de1b4adb832.md) What worst-case reconstruction and layer-output error can adaptive four-bit scaling guarantee?
  - [H2c](investigation/79813252-b561-485c-bcbb-273c83140b4a.md) Can fitting the worst document regressions protect INT4 attention outputs?

</details>

<details>
<summary>T · Deterministic training-data selection</summary>

- [T](investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) When can a cheap gradient summary certify which examples cross a cutoff with fewer full score evaluations?
  - The [replayed full-gradient scan](artifacts/tc-followup/progressive/README.md) and [prepared affine scores](records/0dfc1a71-53e4-4366-9a95-97ffe1251bf3.md) answer different cutoff questions. [Unseen tasks and actual reverse-pass costs](docs/tc-criteria.md#t-and-lesser-6) remain separate tests.
  - [T1](investigation/2e927923-1d2b-4fd9-b4ff-840597589515.md) At what rank, score margin, and reuse count does screening against a validation direction beat exact batched scoring?
    - [T1a](investigation/bd4a1ea4-9e51-4ee2-861b-ae2299412628.md) When does adding a label-aware range bound reduce fallback enough to pay for its work?
    - [T1b](investigation/d454ffa1-a8bd-4a5a-b8ac-a623e7e78fb0.md) Can the mean validation gradient give a tighter shared interval that saves time while preserving strict decisions?
    - [T1c](investigation/7176d152-6714-4b3a-91ec-f008325c9add.md) When do output-layer scores recover the full-gradient top-k given separate candidate and validation gradient Grams?
      - [T1c1](investigation/5976515e-c00f-4a15-b71a-8b791824b963.md) When do partial gradient observations determine the top set or its update?
      - [T1c2](investigation/7328b7a0-341f-4db8-b2e8-e821f0497d46.md) How many full gradients must a diagnostic inspect to approve a ranking, a top set or its update? [Sharp probe limits](drafts/sharp-probe-limits-for-gradient-selection.pdf)
  - [T2](investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md) Can class-block summaries certify exact cutoff decisions before computing all logits at a wide frozen head?
    - [T2a](investigation/d06bfa1c-cd00-40df-8936-39b4f2ac29be.md) When does a common screen for several directions shrink the union of rows needing exact fallback?
    - [T2b](investigation/d12fd8dd-6690-4556-bb77-945a4f6e8d53.md) Which retained summaries or probes suffice to certify a cutoff without reading the full head?
    - [T2c](investigation/e65f8699-49ff-4c10-a873-50b0712ca5fd.md) Can low-dimensional moments certify bounds on the softmax partition sum after accounting for residuals outside the fitted basis?
    - [T2d](investigation/fb1b77f6-13da-4d19-9342-60b74adb781a.md) Can a faster head matrix product preserve strict decisions near ties with checked arithmetic and exact fallback?
  - [T3](investigation/99bac845-f277-4b27-a29a-ff307af8481c.md) When does a partial backward pass beat an exact batched pass for per-example gradient norm cutoffs after charging setup and compaction?
    - [T3a](investigation/6dff740b-dd0d-44be-bf30-596f94b5c0b2.md) How long do bounds from an earlier reverse pass remain useful as training updates the weights?
    - [T3b](investigation/b9990649-739d-41de-8740-80983067f20f.md) Does staged reverse work save time against a fused exact cosine top-k pass?

</details>

## Contribute

- [Open a research issue](https://github.com/robbiemu/sufficient-work/issues/new?template=research.yml&node=R&title=%5BR%5D+) to propose a subquestion, share an attempt or result, or review existing work.
- [Contribute with a pull request](CONTRIBUTING.md#contribute-with-a-pull-request) to add a versioned research record. The [contributor guide](CONTRIBUTING.md) explains evidence, attribution, and review.

[CC BY 4.0 writing and MIT code](LICENSE.md)

## Other Accomplishments

### Selection, calibration and shared weights

The [three working papers](docs/tc-manuscripts.md) have Lean proofs, exact replays and [internal reviews of accuracy, correctness and elegance](docs/tc-manuscripts.md#proof-revisions-reviewed). The [statement checks](lean/CheckTCStatements.lean) require the main conclusions with the hypotheses given in each paper. The [workload measurements](docs/tc-manuscripts.md#selection) have separate evidence.

- **[How many gradients does a selection diagnostic need?](drafts/sharp-probe-limits-for-gradient-selection.pdf)** Swapping a single adjacent pair at the cutoff can leave Kendall correlation at $1007/1008$ and reverse the centered update. This explains why certifying direction can require as many probes as exact membership. [Lean proves the four minima](lean/ProbeLimits/Limits.lean) from the gradient observations, including both numerical ranking certificates. Under those original promises, if a test refuses after using its full allowance, completing the scores takes 50 more rows for ranking, 33 for partial recovery or 2 for exact recovery or direction. [Proof guide](lean/ProbeLimits/README.md) · [Uniform coverage theorem](lean/ProbeLimits/Coverage.lean) · [Separate 32-row guarantee](lean/ProbeLimits/Pilot.lean)
- **[What must an exact calibration service remember?](drafts/information-cost-of-tiled-calibration.pdf)** On one fixed bank, with nonzero BF16 activation magnitudes in $[2^{-14},16)$, the exact retained widths are **15,928 bits** for every loss or a priced optimal mask and **15,559 bits** for the optimal value alone. Two columns can share every A8 code and the scale while only one meets the range condition. [Proof guide](lean/CalibrationInformation/README.md) · [Boundary example](lean/CalibrationInformation/README.md#a-boundary-of-the-guarantee) · [Equal values, different switch counts](records/f3646430-c080-45a9-9ea0-312637f9f4b4.md) · [Decision proofs and trained-model comparison](records/04a0e1e0-1cea-455b-96b7-08251a0101ff.md)
- **[When two products share a quantized factor](drafts/when-two-products-share-a-quantized-factor.pdf)** At its floor, each product uses output axes along its left singular vectors. Commuting output Grams permit one such basis for both. When the combined output rank is at most two, the paper gives the least first error for every feasible second-error budget, separately for a fixed design and for conditional mixtures. [Proof guide](lean/SharedAxes/README.md) · [Shared design](lean/SharedAxes/Attainment.lean) · [Fixed designs on reducing planes](records/7d8e9530-9a2a-4d6c-ad8b-2efd14b36ea2.md)

The [criterion audit](docs/tc-criteria.md) explains the remaining gaps to [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) and [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). Both published questions remain open. The [second review and replays](artifacts/pr22-review/README.md) distinguish the new formal result from the written supplements and the saved ranking measurements.

A separate [seven-bit decoder](artifacts/tc-followup/cover/decoder.md) uses [Lluis Eriksson’s 32-cap theorem](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/ARR-2026-18YK5FEZFS9CXAM0-v1.pdf) for the sharp sphere budget and its equality case. The [credit notes](docs/tc-manuscripts.md#sources-and-credit) trace the proof method, two other AIRR leads and proposals from the PR discussion.

*[@robbiemu](https://github.com/robbiemu) (research directions) · OpenAI Codex · GPT-6.3 Astra (manuscripts and integration) · GPT-6.2 Astra (Lean and internal proof checks) · GPT-6.2 Sol (driver checks). Earlier contributions are recorded with the [source editions](docs/tc-manuscripts.md#edition-history).*

### Fixed-grid contractions

- **[C4 · Scalar optimum](records/07691b9e-45c7-4d84-a774-78454dcf3d62.md).** The written supplement extends the [original Lean result](lean/FixedGridQuantization/Scalar/Attainment.lean) to arbitrary nonempty finite books. Whether each input is zero matters. With two zero vectors of length two and books $\{-2,1\}$, the unconstrained loss is 1 but the attainable minimum is 4. [Exact example and check](artifacts/tc-overnight/c4/independent/review.md)
- **[C4a · Matrix obstruction](records/9962c8ed-f52e-4638-8a2b-e294cefb29c5.md).** The [combined paper](drafts/fixed-grid-contraction-quantization.pdf) already gives an open family where the nearest ternary product is unreachable. In one in-range example the alphabet loss is $197/200$ and the attainable minimum is $217/200$. [Lean box proof](lean/FixedGridQuantization/Coupled/Box.lean) · [Equal-Gram comparison](lean/FixedGridQuantization/Coupled/Gram.lean)

### Attention and shared signs

- ⭐ **[Li · Certified sublinear candidate generation for sparse attention](investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md).** [Runguo Li asks](https://arxiv.org/html/2610.24991v1#A6.SS2) whether an index can replace the linear key scan while certifying recall. For 128-dimensional rational keys and queries, the index returns exactly the row IDs a full scan would sample across a supplied grid of positive rational thresholds. Each row gets a fresh independent uniform mark shared across heads and levels. The [missed sample weight](https://arxiv.org/html/2610.24991v1#A1.SS9) is zero almost surely.\
  Following [Li’s idea for choosing the starting level](https://arxiv.org/html/2610.24991v1#A6.SS3), the reader buys a maximum per block and head before sampling. It skips local tests in blocks without proposals and reads values only in the window and at sampled IDs. With one paid level per head, $m^2$ blocks of $m$ rows, fixed head count, a bounded window and polylogarithmic input widths, expected bit work and aligned 128-byte reads are sublinear.\
  For finite BF16 values and the paid level, the probability is **above 95% per call** that every emitted FP32 vector has Euclidean error at most **5% of its head’s original attention-weighted value RMS** against dense attention. An arbitrary supplied level can select every row and carries no such error guarantee. [Paper (PDF)](drafts/certified-candidate-generation-for-li.pdf) · [TeX](drafts/certified-candidate-generation-for-li.tex) · [Lean proof](lean/KVReads/Li.lean) · [Proof guide and replays](lean/KVReads/Li.md) · [Independent review](records/d1d9da6e-8e0e-4d28-bf77-5d5679bd97c4.md) · [Resolution](records/c9d1f63d-bf11-484f-8c61-2b18aa0b6910.md)\
  *[@robbiemu](https://github.com/robbiemu) (research direction) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, block index, paper, Lean proof and independent checks) · ChatGPT 6 Pro (direct research contributions and review of the reporting criterion) · GPT-6.2 Astra (earlier geometric construction and proof)*

- **Fast deterministic Walsh sign selection for quantization.** A quantization pipeline can bound activation peaks across a fixed calibration bank with one shared sign mask. Selecting the mask and transforming the bank take the same order of arithmetic work as one fast transform per row. This answers the Sylvester–Walsh case of Sao et al.’s near-linear flattening question. [Working manuscript (PDF)](drafts/deterministic-walsh-sign-selection.pdf) · [Lean formalization](lean/README.md#walsh-sign-selection-in-lean) · [INT4 replay](records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md) · [Sao et al., Open Problem 2](https://arxiv.org/html/2609.05641v1#S10)\
  *[Robert Thomas Collins (@robbiemu)](https://github.com/robbiemu) (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra, ChatGPT 6 Pro (review)*

- **Exact retrieval for Li’s shared samples on a BF16 grid.** At every completed sparse check, the reader recovers the same rows as a full scan using its fresh continuous marks, shared across heads and levels. The missed Horvitz–Thompson weight in [Li’s Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) is therefore zero. For each call fixed before drawing the marks, the probability that any head’s FP32 error exceeds 5% of its original attention-weighted value RMS is at most the chosen failure budget.\
  For fixed dimensions, head and level counts, and confidence, assume the ratio of paid upper and lower weight estimates stays uniformly bounded as the cache grows. Expected original-row reads are constant and expected bit work is polylogarithmic, including dense fallback. With the paper’s displayed settings, the reader starts dense at every replayed length. [Paper, Theorem 1 and §8 (PDF)](drafts/shared-mark-retrieval-fixed-bf16-v3.pdf) · [Lean proof](lean/KVReads/SharedMarks/ChargedFixedBF16-v3.md) · [Independent review](records/ae4cecfa-8a4b-4474-90c1-fe883387c270.md)\
  *[@robbiemu](https://github.com/robbiemu) (research direction) · OpenAI Codex (GPT-6.2 Astra and Sol, proof, replay and review)*

- **A geometric construction and finite marks for Li’s question.** The [earlier geometric index](artifacts/kv-cache-reuse/li-k-search/shallow-sampling/proof.md) pays for the levels a controller actually reaches. For 128-dimensional rational keys and queries, an index enumerates every sampled row at each reached threshold. It uses independent marks across rows and shares each mark across heads and levels. With a fixed head count, supported thresholds, polylogarithmic input widths and polylogarithmically many levels, expected retrieval work is sublinear when the window size plus the expected number of distinct hits is $O(n^{1-\epsilon})$ for fixed $\epsilon>0$. [Enumeration proof](records/70de6069-78be-4940-b330-5423a47c2ecb.md) · [Paid one-level construction](artifacts/kv-cache-reuse/li-k-search/shallow-sampling/proof.md#a-paid-one-level-threshold-and-fp32-output) · [Independent review](records/abb7d6ae-c8d5-4b42-bcb0-33ef2c8678ad.md)\
  The [finite-mark extension](artifacts/kv-cache-reuse/li-k-search/rational-inputs/finite-marks.md) uses independent uniform $B$-bit marks with $2^B \ge n$. Its one-level reader accounts for the bias from rounding sampling probabilities. For finite BF16 values it bounds FP32 error by 4.9% of original weighted value RMS with less than 4.5% call-wide failure probability. The [written argument and replay](artifacts/kv-cache-reuse/li-k-search/rational-inputs/finite-marks.md#reproduction) have an [independent review](records/ffcb4aa5-46ce-4ef7-b196-cf8cff7105fa.md). [Proof status](artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status)\
  *[@robbiemu](https://github.com/robbiemu) (research direction) · ChatGPT 6 Pro and GPT-6.2 Astra (construction, proof and review) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, scope and independent checks)*

- **Certified KV-cache reads for long-context decoding.** A decoder can selectively refine keys and values while bounding its output error against dense attention. On 16K Qwen2.5 traces, a fixed reader stayed within 44% of dense modeled cache-line reads on 7,110 of 7,168 groups at a per-head tolerance of 5% of the largest value norm. The reader uses a compact key scan, the step Li’s missed-mass question asks a sublinear index to replace. [Working manuscript (PDF)](drafts/certifying-attention-refinement.pdf) · [Lean formalization](lean/KVReads/AttentionRefinement/README.md) · [Packed-layout replay](records/7697b28c-157f-4341-beeb-c184a265bbe7.md) · [Li’s original question, §7](https://arxiv.org/html/2610.24991v1#S7)\
  *[@robbiemu](https://github.com/robbiemu) (lattice idea) · ChatGPT 6 Pro (assessment, initial value suggestions) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra (audit)*

- **When does refining attention save work?** RefineKV asks how to cheaply update the scores of the remaining cache pages after reading some in full. [Open question, §7](https://arxiv.org/html/2611.28171v1#S7)

  **Modeled read cost.** On four constructed BF16 caches, refreshing the scores once cut the mean byte cost by 17.5% relative to the best fixed order shared by all four. Both readers used the same checkpoints and per-head error test.\
  [Working manuscript (PDF)](drafts/refinekv-mixed-state-rescoring.pdf) · [Illustrated guide](drafts/refinekv-mixed-state-rescoring-guide.md) · [Proof and replay](records/e2dcfe08-a282-491c-8740-42e5d0f6e109.md) · [Lean formalization](lean/KVReads/RefineKV/Feedback/README.md)

  **Measured latency.** The compact reader chooses repairs once per query, executes them in parallel and rechecks each head. With immediate reuse on NVIDIA GB10, it was slower than lossless packed attention on each KV group alone and faster on both together in all 32 held-out Qwen2.5-1.5B-Instruct layer cases near 32K tokens.\
  [Engineering note (PDF)](drafts/rekv-certified-compact-attention.pdf) · [Companion guide](drafts/rekv-certified-compact-attention-guide.md)

  *[@robbiemu](https://github.com/robbiemu) (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra (manuscript)*

### Related manuscripts

- **Certifying gradient top-k and update alignment.** Separate cohort Grams give a sharp test for agreement between output-layer and full-gradient selection. With a known validation direction, sparse residual correlations can certify cosine comparisons that separate bounds leave ambiguous. Partial Gram data can also certify alignment conditioned on the winning set. [Combined manuscript (PDF)](drafts/certifying-gradient-selection.pdf) · [Lean proofs](lean/GradientSelection/README.md) · [Manuscript history](drafts/head-to-full-cosine-certifying-gradient-selection.note.md) · [Cohort-Gram result](records/a3e61e6b-f580-43f8-b40d-e7a48623ff4c.md) · [Sparse-observation result](records/28a5fa46-d39c-4cab-832d-c9556cebd6de.md) · [LESSER, §6](https://arxiv.org/html/2610.03702v1#S6)\
  *[@robbiemu](https://github.com/robbiemu) (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (review, counterexample)*

- **Sharp fixed-grid error for scalar and matrix contractions.** With a freely chosen inner basis, a scalar contraction attains its nearest decoded sum for two fixed finite codebooks, each containing zero and a nonzero point. For square matrix outputs, shared inner channels can make the nearest decoded product unreachable even on in-range ternary targets. The combined draft gives exact losses and reachability examples. [Combined manuscript (PDF)](drafts/fixed-grid-contraction-quantization.pdf) · [Lean proofs](lean/FixedGridQuantization/README.md) · [Manuscript history](drafts/scalar-matrix-fixed-grid-contraction-quantization.note.md) · [Scalar result](records/b1d6efdb-b98d-4098-ade7-bac0da903949.md) · [Arbitrary-book supplement](records/07691b9e-45c7-4d84-a774-78454dcf3d62.md) · [Matrix result](records/9962c8ed-f52e-4638-8a2b-e294cefb29c5.md) · [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10)\
  *[@robbiemu](https://github.com/robbiemu) (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (review, exact witnesses)*

- **GaugeFloors.** This open continuation of C4a explores free outer rotations and clipped stochastic rounding on fixed grids. [Draft manuscript (PDF)](drafts/gauge-floors.pdf) · [Lean proofs](lean/GaugeFloors/README.md) · [Research records](investigation/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md)\
  *[@robbiemu](https://github.com/robbiemu) (direction, seed examples) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (search plan, review)*
