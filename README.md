# Sufficient Work

<a name="research-question"></a>

**When can an ML algorithm do less work while still giving us a checkable guarantee about the result?**

We compare methods on the same inputs, including setup, verification and fallback. Fewer reads or score evaluations can still take longer, so we report elapsed time separately.

[Closed questions](#closed-questions) · [Open questions](#open-questions) · [Results](#results-at-a-glance) · [Papers and proofs](#other-accomplishments)\
[Research map](investigation/README.md) · [Dependency diagram](investigation/DIAGRAM.md)

## How to Contribute

- [Open a research issue](https://github.com/robbiemu/sufficient-work/issues/new?template=research.yml&node=R&title=%5BR%5D+) to propose a question, share an attempt or review a result.
- [Submit a pull request](CONTRIBUTING.md#contribute-with-a-pull-request) to add a research record. The [contributor guide](CONTRIBUTING.md) covers evidence, credit and [earlier question labels](CONTRIBUTING.md#map-and-editorial-review).
- [Review a proposed resolution](docs/tc-criteria.md#resolution-queue) for LT, GF1, C4 or C4a. Closing a question requires a review against its criterion by someone outside the author group and a [maintainer decision](catalog/investigation.json).

## Closed Questions

- **[K · Certified KV-cache reads](investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md).** A decoder can certify its attention output with **sublinear reads** of a growing cache.

An append-only index keeps counts and signed value sums for rows the decoder skips. With 128-dimensional finite BF16 inputs and a fixed head count, the Euclidean error of each FP32 output against dense attention is at most **1.439% of the original attention-weighted value RMS**. The bound holds for all heads together with zero failure probability.

The proof counts metadata and aligned 128-byte reads. At both native 64K checks, the index still cost about 193 KB more than dense attention.

[Decision](records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) · [Certified Attention from Integer Halfspace Sums (PDF)](drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) · [Lean proof and replays](lean/KVReads/Halfspace.md) · [Reader’s note](drafts/certified-attention-from-integer-halfspace-sums-v2.md) · [Independent review](records/c897d6f7-5758-4b34-837c-68e7ec259327.md) · [Rounding review](records/9a0090ad-f80c-41fc-9f3e-b07b9d3a791c.md)

<details>
<summary>29 subquestions under K, including the Li and ReKV resolutions</summary>

Minimum read cost, control of unread attention mass and faster serving remain open. Li and ReKV have [separate decisions and papers](#attention-and-retrieval).

- [K1](investigation/1d48e13f-6d1f-4412-97b6-c9caf50d4070.md) When can cache summaries certify fewer reads?
  - [K1a](investigation/2f86ab1f-4fe5-4a17-a2ca-7eb7e9899b1a.md) How many raw page reads can association metadata save?
  - [K1b](investigation/f0247384-8ea4-4c67-8838-c8d20451306c.md) When do mixed moments pay for their reads?
    - [ReKV](investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md) Can mixed-state RefineKV re-scoring repay its cost? · **Resolved**
      - [ReKV3](investigation/233e72d4-6c93-4e55-b961-cad8b7223d64.md) Can mixed-state feedback pay for its execution on device?
        - [ReKV3a](investigation/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) Does certified compact attention pay during growing-cache decode?
      - [ReKV2](investigation/b722ab1b-e9bc-4962-afe3-10dbc6d6cbd9.md) When do refreshed rankings save exact work on natural decoder states?
      - [ReKV1](investigation/ee3fa03a-c7b4-4872-a1bf-7e8d23bb5917.md) Can refreshing scores beat feedback that switches initial rankings?
    - [K1b2](investigation/b7586bd9-adb8-49fa-8a8b-1e2288f169b1.md) Can bounded page lookahead retain the savings of global page selection?
    - [K1b3](investigation/d06a6722-40fc-4e3e-95fc-e533001e1ee5.md) Which score features preserve the most about the values at a fixed summary size?
    - [K1b1](investigation/dc564b62-7a89-406d-ba42-b9a8fa821d73.md) Which shared value-page selections fit the remaining 48% read budget?
- [K2](investigation/265b8204-fb91-4604-9d94-8c483145970e.md) How many raw KV reads are necessary without metadata?
  - [K2a](investigation/5b015514-8f1a-47da-b4d2-267a80b4a701.md) How early can a safe sampler stop on a flat cache?
  - [K2b](investigation/68eda7bf-19a5-4766-892f-561aac875c07.md) What is the key and value read tradeoff?
    - [K2b1](investigation/25430c3f-da34-43eb-a0b6-62f8f7270aa3.md) How sharp is the transition out of zero key reads?
- [K3](investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) Can we certify the attention mass of unopened index regions?
- [K4](investigation/655f7c95-d8c8-4345-ba06-c03bf711e926.md) What read budgets suffice on decoder traces?
  - [K4a](investigation/7461a2a8-ef42-45f8-835d-0510f1ce557c.md) Can certified key retrieval read fewer bytes than a full key scan?
    - [K4a2](investigation/84f5b5fd-08c2-4309-a81d-15ac965df9a1.md) Can mixed-radix BF16 key ranks close 46% backing-read gaps?
    - [K4a1](investigation/f550fc5f-0ca7-40db-8cc3-f02ddb02107f.md) Can selective key refinement retain the savings of certified lattice values?
  - [K4b](investigation/93448af4-8554-4638-9990-e8fc20e06f10.md) When does packing preserve selective read savings?
  - [K4c](investigation/a38c6a72-33c6-4328-a737-1945c2c6a49d.md) Do value summaries save bytes at a certified tolerance?
    - [K4c1](investigation/51989f3b-366b-45fd-876b-9afb579867e7.md) Can vector page certificates exploit cancellation?
  - [K4d](investigation/a80c8950-568f-4503-9c30-443017642a57.md) Do exact key scans with certified value reads cut decode traffic?
    - [K4d1](investigation/42d9af46-702d-4957-a1dc-a7d807b44415.md) Does four-candidate E8 encoding save certified value-page reads?
    - [K4d2](investigation/729285c2-9c37-4383-9298-8cc3f481be4c.md) When can a different lattice basis speed the certified value codec?
  - [K4e](investigation/c7a638d4-3632-4f34-9ce2-5c767287fdf5.md) Which selectors meet a group tolerance at fixed budgets?
  - [K4f](investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) Can selective reads beat a compressed scan over a growing cache’s lifetime?
- [Li](investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md) When can an index recover coordinated sample hits with sublinear work? · **Resolved**

</details>

<details>
<summary>Earlier editions and extensions of the K guarantee</summary>

The index also handles keys and queries on a fixed integer lattice with polylogarithmic bit widths. A [written extension to rational keys and queries](records/10f83de3-ebc0-4548-87c6-de39ffb5a9fb.md) gives a 1.9% bound on the same scale with finite BF16 values. [Proof status](artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status) · [Earlier 3.6% paper](drafts/certified-attention-from-integer-halfspace-sums.pdf) · [First edition](artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/archive/e0c0c0d/certified-attention-from-integer-halfspace-sums.pdf)

</details>

## Open Questions

<a name="progress-graphs"></a>

[![Four progress graphs. K has the only solid gold check. HS has a dashed outline for banks with at least as many vectors as coordinates. C and T remain open.](artifacts/research-coverings/research-coverings.svg?v=9bc777bd)](artifacts/research-coverings/research-coverings.svg)

Each spoke runs from **0% at the center to 100% at its own target**. The colors show overlapping results. Distances are editorial estimates. A result can reach the edge on one spoke while the broader question stays open.

| Graph | How to read it |
| --- | --- |
| **K · Solid gold** | The integer index settled the output question. Faster serving remains a separate goal. |
| **C** | The shared-weight test and the W4A8 storage bounds reach different targets. Calibration time has its own spoke. |
| **H · Dashed gold** | HS meets the peak goal for a large bank. A smaller peak can still give worse layer error. |
| **T** | LT reaches the probe target. Its count stops at approval or refusal, before any fallback. |

[Full-size graph](artifacts/research-coverings/research-coverings.svg) · [Data and evidence](artifacts/research-coverings/coverings.json) · [Drawing method](docs/research-coverings.md)

**63 questions remain open**, including the [root question](investigation/R.md), three main questions and 59 subquestions. Expand a branch for its questions and evidence.

- **[C · Quantization calibration](investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)** — **Partial.** A compact table preserves exact losses for a tiled quantizer. Given the requested outputs and how often inputs change, can we predict when calibration will take less time?

<details>
<summary>10 subquestions under C</summary>

- [C1](investigation/08066a75-d0df-4c1e-bcc3-255b45902e0a.md) When does Frequent Directions pay for calibration?
  - [C1a](investigation/2dbc4fcf-ff4c-4819-a053-ce87a57a4d1a.md) Can a fixed pilot basis avoid repeated sketch factorizations?
- [C2](investigation/6750bb57-7218-4663-887e-8d6c189ef682.md) Can sketch intervals certify actual rounding decisions?
  - [C2a](investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md) What retained covariance information extends the rounding prefix?
- [C4](investigation/c6996cc8-c36b-422c-881b-dab42beecb1e.md) What is the sharp finite-rate error of a scalar contraction on fixed grids?
  - [C4a](investigation/5000eda7-4ed3-44b1-927f-15741c4fd991.md) When does the nearest fixed-grid matrix product fail to be attainable?
    - [GF](investigation/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md) GaugeFloors for finite-rate matrix products
      - [GF1](investigation/8b7b8fb5-a9b5-46a6-b0b1-938dbf3b70b6.md) When can two products sharing one quantized factor attain both nuclear error floors?
- [C3](investigation/e3d781c3-9286-4798-9297-3328c593925c.md) What information suffices for activation scale choice?
  - [C3a](investigation/2284ad62-ae84-4518-8bea-feb36bcd84a7.md) When do coarse BF16 moments certify a deferred scale winner?

</details>

- **[H · Hadamard sign selection](investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md)** — **Peak goal met for large banks.** HS works for any supplied Hadamard when the bank has at least as many vectors as coordinates. Can we match that efficiency on smaller banks? When does one mask reliably reduce low-bit layer error?

<details>
<summary>8 subquestions under H</summary>

- [H1a](investigation/068b1c63-d838-4d70-9789-ab8253dd52e7.md) Can finite arithmetic preserve fast shared signs?
- [HS](investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) Can sign selection be near-linear for any supplied Hadamard?
  - [H1c](investigation/2661f81e-190a-408f-9eec-c4645830b102.md) How far from Walsh can one mask work without seeing the edits?
  - [RT](investigation/d059178c-2f64-42ed-b2c8-b2a1e282de47.md) Can rectangular trades generate every real Hadamard trade?
- [H2](investigation/c75afd13-1451-47a0-9fdb-85c52ca1ef92.md) Can one shared mask reliably control low-bit layer-output error?
  - [H2c](investigation/79813252-b561-485c-bcbb-273c83140b4a.md) Can fitting the worst document regressions protect INT4 attention outputs?
- [H2a](investigation/cb9fc5ac-2045-4eef-9178-3a6cf8594631.md) Can fast shared signs target clipped loss directly?
- [H2b](investigation/ed8eaa41-5305-43aa-80b7-9de1b4adb832.md) How much can adaptive four-bit scaling limit rounding error?

</details>

- **[T · Training-data selection](investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md)** — **Two partial answers.** We can certify a cutoff with prepared affine scores or by screening a first query. When does that save time on a live backward pass? When do cheap scores predict the update direction?

<details>
<summary>14 subquestions under T</summary>

- [T1](investigation/2e927923-1d2b-4fd9-b4ff-840597589515.md) When does a low-rank direction repay cutoff checks?
  - [T1c](investigation/7176d152-6714-4b3a-91ec-f008325c9add.md) When do output-layer scores recover the full-gradient top-k?
    - [T1c1](investigation/5976515e-c00f-4a15-b71a-8b791824b963.md) What can a read gradient prefix certify about full cosine selection?
    - [LT](investigation/7328b7a0-341f-4db8-b2e8-e821f0497d46.md) How many full gradients must a diagnostic inspect to approve a ranking, a top set or its update?
  - [T1a](investigation/bd4a1ea4-9e51-4ee2-861b-ae2299412628.md) Can a label-aware range bound repay cutoff checks?
  - [T1b](investigation/d454ffa1-a8bd-4a5a-b8ac-a623e7e78fb0.md) Can a mean validation gradient admit a tighter shared screen?
- [T2](investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md) Can class blocks certify a cutoff before full logits?
  - [T2a](investigation/d06bfa1c-cd00-40df-8936-39b4f2ac29be.md) When can class blocks save a shared fallback pass?
  - [T2b](investigation/d12fd8dd-6690-4556-bb77-945a4f6e8d53.md) Which summaries can certify a cutoff without reading the full head?
  - [T2c](investigation/e65f8699-49ff-4c10-a873-50b0712ca5fd.md) When can low-dimensional moments certify the joint partition?
  - [T2d](investigation/fb1b77f6-13da-4d19-9342-60b74adb781a.md) When does a faster head product preserve strict decisions?
- [T3](investigation/99bac845-f277-4b27-a29a-ff307af8481c.md) When do partial backward passes save time?
  - [T3a](investigation/6dff740b-dd0d-44be-bf30-596f94b5c0b2.md) Can a prior reverse pass certify cutoff decisions after training updates?
  - [T3b](investigation/b9990649-739d-41de-8740-80983067f20f.md) When does staged reverse work repay an exact cosine top-k certificate?

</details>

## Results at a Glance

### K · Reading less of the cache

- **[Growing caches](records/85e4e1f5-9dd9-4370-9764-53820b9e2d16.md).** Across three BF16 decoders at 16K–64K, a rolling reader used **5.78% fewer bytes** than the cheapest tested complete encoding per tile, including construction and appends. All 179,520 sampled head outputs met the 5% weighted-RMS tolerance.
- **[ReKV3a · Warm inference](artifacts/kh-sprint-2026-12-19/k/README.md).** Across 16 paired GB10 layer replays near 32K, median time was **59% of tuned dense time**, or 84% with setup. Layer 27 drove almost all the saving with setup. Including first use made ReKV slower overall.
- **[K2 · Why summaries matter](records/432bd29a-e978-4884-a364-d687394bd3c7.md).** With only public bounds and whole-pair reads, a deterministic single-head reader may need at least 95% of the pairs even at equal scores to guarantee 5% error relative to the allowed value norm.

<details>
<summary>Read budgets, growth and limits on other layers</summary>

- **[K1b · Selective reads](records/f7cb91d6-c057-47a1-8360-308e4c4b16c4.md).** On 12 held-out layer-13 histories, modeled group p95 reads fell to 53.97% of dense on PG-19 and 55.66% on RULER with the prior-query feature off.
- **[K3 · Unread regions](records/960edff5-716b-41d3-89d3-c0157599889d.md).** A layer-13 index saved 899.6 MB across 24 histories while bounding unread attention mass below 0.884% on the tested panels. [Three other layers](records/b30f833c-5253-424d-8b74-756f3eb8ede3.md) lost the joint p95 advantage.
- **[K4a · Staged keys](records/7e83eb54-6f89-4afd-8aa6-d70e4fbcb5f9.md).** At layer 0, the reader beat a full exact-key scan on all 770 calls in two histories. It saved 33.02 MB after writes and appends.
- **[K4a1 · Fixed policy](records/7697b28c-157f-4341-beeb-c184a265bbe7.md).** At 16K, 7,110 of 7,168 groups fit within 44% of dense modeled cache-line reads. A [retrospective choice](records/643732cf-3302-4e0d-9f79-a0308d89015d.md) covered 7,166 on a different measure, logical bytes.
- **[K4f · Shared marks](artifacts/kv-cache-reuse/paid-comparisons/packing.md#construction-plus-the-entire-walk).** With both first passes packed, the shared reader used 2.04% fewer bytes than the split reader on six SmolLM3 histories and 4.88% fewer on one continuous history. PG-19 at 64K cost an extra 2.7 MB. On [one Qwen history](artifacts/kv-cache-reuse/paid-comparisons/qwen.md), p95 improved per position and worsened per layer call.
- **[Sampling and missed mass](artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/ordinary.md).** At two 64K queries, certifying at most 2.5% unread mass cut the number of unopened regions from 1,882 and 561 to 410 and 2. K4f excludes those extra reads. [CPU and Metal tests](artifacts/kv-cache-reuse/rolling-pilots/README.md#device-timing) found no consistent latency gain.

</details>

### C · Quantization calibration

- **[Exact storage](records/9afbc65c-b984-40b1-8c1f-63b855b48a90.md).** For a 4,864 × 896 tiled W4A8 projection, returning an optimal mask and its minimum loss for any budget can require **76,622 bits**. **83,792 bits** suffice for both losses of every mask. The lower bound uses extreme exponents. Building the table still requires pricing both choices.
- **[Calibration time](records/04a0e1e0-1cea-455b-96b7-08251a0101ff.md).** On Qwen2.5-7B, screening matched all 65 mask choices per projection. Measured times summed to 482.69 s on average, **4.78% below** the fastest fixed direct method. The [retrospective test](artifacts/pr22-cost/menu/RESULTS.md) included capture, fallback and disposal. Returning exact losses or changing reuse can reverse the saving.
- **[When one mask is enough](records/e9aac4a6-6bd6-44ed-9d83-a4fb493733a1.md).** One mask served every feasible second-batch error ceiling on **135 of 376** projections at the first-batch optimum. Allowing 1% extra squared reconstruction error on the first batch raised that to **357**. Model accuracy was outside this test.

<details>
<summary>Space savings, pricing, rounding and scale choice</summary>

- **[Retained bytes](artifacts/tc-overnight/reports/calibration.md).** On 168 Qwen2.5-0.5B projections, the tables occupied 115,420 bytes, about 1/201 of the original BF16 inputs. A [dimensions-only check](artifacts/pr22-cost/RESULTS.md#a-check-using-dimensions-alone) predicted a space saving on all 256 tested banks across three models.
- **[Multiple budgets](artifacts/pr22-cost/menu/README.md).** Bounds alone certified 374 of the 376 sets of 65 masks. Two 7B projections needed exact second-batch losses. Simpler screens ran slightly faster on the two smaller models.
- **[Refresh cost](artifacts/pr22-cost/README.md).** For masks alone, one screen beat five direct methods on each model’s total from 1 through 64 requests. Pricing erased the gain on both smaller models. On 7B, the mean saving through delivery fell from 16.30 s to 2.77 s in a [rerun with stronger controls](artifacts/pr22-cost/wide/RESULTS.md#does-the-stopping-point-matter) and a different run order.
- **[C2a · Sequential rounding](records/53c8ecc3-1096-432a-b245-dff778d6c1c6.md).** Five numbers per column certified all 81,936 codes on a full-rank control. On six Qwen traces the shortest certified prefix was one column each.
- **[C3a · Scale choice](records/11860bb4-bcce-4e98-aa5b-4ff295ec0dc8.md).** Coarse BF16 summaries with exact refinement recovered the best scale in 108 comparisons per device. When refinement needed a full reread, the [exact histogram](records/b4cd67b3-e485-4480-98ad-b0ddfa8b3553.md) won all 40 paired A100 rounds.

</details>

### H · Hadamard signs

- **[HS · A practical size condition](artifacts/h1-qwen4/README.md).** For $m \ge d$ vectors of width $d$, a deterministic algorithm finds one mask meeting the peak bound in near-linear exact-real work including setup. The certified early exit passed **1,048 of 1,048 Qwen4 table–bank pairs** and both tables for each of 199 instances regenerated from Sao et al.’s experiments. The worst-case construction remains costly.
- **[H2 · Four-bit layer error](artifacts/h1-qwen4/layer-error.md).** On one Qwen4 projection, two tables cut squared output error by **18.1–30.7%** across six domains versus plain rotation in a post hoc check. A third met the peak bound and failed the error comparisons in every domain. [Plain Walsh](artifacts/kh-sprint-2026-12-19/h2/exposure.md) beat the shared mask on all four Qwen2.5 MLP totals.
- **[H1c · One mask before edits](artifacts/kh-sprint-2026-12-19/h1/cube.md).** For the all-ones input, a single mask works for every sign Hadamard within $\Theta(d\sqrt{\log d})$ changed entries of Walsh. This order is sharp even with the first row and column fixed.

### T · Training-data selection

- **[First-query cutoff](artifacts/tc-followup/progressive/README.md).** For a strict cosine cutoff of ¼, screening skipped **5,576 of 6,656 full evaluations (83.8%)** and retained all 912 positives across 104 Pythia requests. At zero it skipped none. The [replay](artifacts/tc-followup/reviews/cutoff-counts/review.md) counted 28,196 candidate blocks with resumption, 50,464 with restarts and 47,616 for direct scoring.
- **[Prepared cutoff](records/0dfc1a71-53e4-4366-9a95-97ffe1251bf3.md).** After sorting the crossings of 64 known affine score functions, **at most seven probes** recover the exact mask. Direct scoring won every original one-use comparison with setup charged. [Endpoint rounding](artifacts/tc-followup/affine/README.md) matters.
- **[LT · Ranking and direction](records/a9af9efb-5253-47e9-9053-dc5706852cfa.md).** Under the [5% false-approval rule](#selection-and-lesser) with guaranteed approval of perfect top sets, certifying 12 of 16 winners needs **31 of 64** full gradients in the worst case. A centered update cosine of at least 0.8 needs **62**, as many as exact membership.

<details>
<summary>Held-out rankings and timed cutoff tests</summary>

- **[Eight fresh requests](artifacts/tc-followup/reports/measurements.md).** Readout alone met the ranking target on 3/8 and the direction target on 1/8. Choosing depth from the query raised these to 8/8 and 7/8. A 32-row pilot approved seven of the eight good rankings. Including fallback, resident CPU time fell 9.96% at 70M and 12.47% at 160M.
- **[70M GSM8K](artifacts/pr22-review/pilot/README.md).** The pilot refused the saved draw. Across all uniform samples it would approve the ranking **47.33%** of the time despite a centered cosine of **0.766**. Using that approval for direction would break the 5% risk limit. On a separate readout test the pilot refused all 63 bad rankings and the one good ranking.
- **[T1b · Mean validation gradient](records/a8714f86-1f02-4030-89f5-ebd8e24758ac.md).** Including planning, grouped screening beat the fastest tested full-head scorer at 16/16 tuned settings and 0/16 zero cuts on two held-out panels. Feature extraction was excluded.
- **[T2a · Class blocks](records/d9afdea2-9872-456c-acba-c515310bd8e6.md).** On Qwen and GPT-2 bundles, screening beat the fastest tested dense scorer at 4/16 tuned settings and 0/16 zero cuts. FP32 fallback can reject a true positive near the boundary.

</details>

## Other Accomplishments

[Manuscripts and Lean coverage](lean/Manuscripts.md) · [What remains open in LESSER §6 and Sao et al.’s Open Problem 4](docs/tc-criteria.md)

### A Walsh counterexample in matroid theory

Can a path alternating between two disjoint bases always cover every circuit in their union? A path covers a circuit when two labels from that circuit sit side by side. We found a **counterexample to [Bérczi and Schwarcz’s all-circuits conjecture](https://arxiv.org/pdf/2302.01445#page=12)** while asking which entries of a Hadamard table to inspect.

For every rank of **1,609 or more**, we construct two disjoint bases of real vectors. Any graph that joins only opposite bases and covers all circuits must give some label in the first basis at least three neighbors. A path allows at most two. [Hadamard signing](records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remains open.

- [Illustrated guide and New Year’s timeline](drafts/walsh-circuit-covers-guide.md) · [Guide PDF](drafts/walsh-circuit-covers-guide.pdf) · [Small examples](artifacts/walsh-cover/README.md)
- [Paper · Two bases with no alternating path covering all circuits](drafts/walsh-circuit-covers.pdf) · [TeX](drafts/walsh-circuit-covers.tex)
- [Lean proof](lean/WalshCover.lean) · [Match each step of the paper to its Lean declarations](lean/WalshCover/README.md#read-the-proof-in-paper-order) · [Verification and independent reviews](records/1f5c0f22-2957-4c53-967a-989d6887c948.md)

### Selection and LESSER

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks when output-layer scores can predict full-gradient selection and why the updates can agree. One adjacent swap can preserve **15 of 16 winners** and Kendall correlation **1007/1008** yet reverse our centered update. The [ranking and centering conventions](docs/tc-manuscripts.md#selection) differ from LESSER’s.

- **[LT · How many gradients does a selection diagnostic need?](drafts/sharp-probe-limits-for-gradient-selection.pdf)** Requiring even 10% approval on every excellent update panel can force a full scan. [Lean proof](lean/ProbeLimits/Limits.lean) · [Guide](lean/ProbeLimits/README.md) · [Uniform coverage](lean/ProbeLimits/Coverage.lean) · [32-row pilot guarantee](lean/ProbeLimits/Pilot.lean)
- **[T1c and T1c1 · Certifying gradient top-k and update alignment](drafts/certifying-gradient-selection.pdf).** Separate gradient Gram matrices can certify the [winning set](records/a3e61e6b-f580-43f8-b40d-e7a48623ff4c.md). [Partial observations](records/28a5fa46-d39c-4cab-832d-c9556cebd6de.md) can also certify alignment given that set. [Lean proofs](lean/GradientSelection/README.md) · [History](drafts/head-to-full-cosine-certifying-gradient-selection.note.md)

<details>
<summary>How many probes does each approval rule require?</summary>

The query gradient, readout projections, lengths and tie order are public. On each fixed failing panel of 64, the probability of approval must be at most 5%. The count ends at the decision.

| Target | Required approval | Least worst-case probes |
| --- | --- | ---: |
| Kendall correlation ≥ ½ | Every identical order | 14 |
| At least 12 of 16 winners | Every identical top set | 31 |
| Exact top set | Every identical top set | 62 |
| Centered cosine ≥ 0.8 | Every identical top set with defined cosine | 62 |
| Same direction target | At least 10% on each panel with cosine above 0.999 | [64](records/9f9aa35a-b848-46c5-8769-7ccdaa01594c.md) |

The last row holds even with the full order supplied. A refusal can still require paying for the remaining gradients. [Unseen tasks and backward-pass costs](docs/tc-criteria.md#t-and-lesser-6)

</details>

### Calibration and shared weights

- **[C · What must an exact calibration service remember?](drafts/information-cost-of-tiled-calibration.pdf)** For a fixed bank with all nonzero BF16 activation magnitudes in $[2^{-14},16)$, an optimal mask and its price require exactly **15,928 bits**. The value alone needs 15,559. [Lean proofs and guide](lean/CalibrationInformation/README.md) · [Equal values, different switch counts](records/f3646430-c080-45a9-9ea0-312637f9f4b4.md) · [Decision proofs](artifacts/pr22-cost/lean/README.md)
- **[GF1 · When two products share a quantized factor](drafts/when-two-products-share-a-quantized-factor.pdf).** In the joint ternary model with free axes, two products can reach their nuclear error floors together exactly when their **output Gram matrices commute**. One output basis then works for both. The paper gives the full tradeoff for combined output rank at most two. [Lean proof](lean/SharedAxes/Attainment.lean) · [Guide](lean/SharedAxes/README.md) · [Plane tradeoff](lean/SharedAxes/Plane.lean) · [Fixed designs](records/7d8e9530-9a2a-4d6c-ad8b-2efd14b36ea2.md)
- **[C4 and C4a · Sharp error and attainable products on fixed grids](drafts/fixed-grid-contraction-quantization.pdf).** The [scalar result](records/b1d6efdb-b98d-4098-ade7-bac0da903949.md) gives the least error under a free change of inner basis. Its [Lean proof](lean/FixedGridQuantization/Scalar/Attainment.lean) assumes both codebooks contain zero and a nonzero point. A [written supplement](records/07691b9e-45c7-4d84-a774-78454dcf3d62.md) handles arbitrary nonempty finite books. For [matrices](records/9962c8ed-f52e-4638-8a2b-e294cefb29c5.md), the nearest ternary product can be unreachable even for in-range inputs. [Lean guide](lean/FixedGridQuantization/README.md) · [Box proof](lean/FixedGridQuantization/Coupled/Box.lean) · [Equal-Gram comparison](lean/FixedGridQuantization/Coupled/Gram.lean) · [History](drafts/scalar-matrix-fixed-grid-contraction-quantization.note.md)
- **[GF · GaugeFloors](drafts/gauge-floors.pdf).** The project studies free outer rotations and clipped stochastic rounding as special cases of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). With [one shared bit](records/1a48d32c-1c2b-4bf6-a09b-3b5f8c299911.md), two sources can match moments through any prescribed finite order and still have different optimal distortions. [Lean scope](lean/GaugeFloors/README.md) · [Written counterexample](artifacts/tc-overnight/shared/theory/one-bit-moments.md)

<details>
<summary>Which assumptions make the shared-factor result possible?</summary>

Both products have operator norm at most one. A joint sender uses free real axes and in-range adjacent ternary rounding. Each design preserves scalar and product means. For two perpendicular unit vectors the best equal error is zero. At 45° it rises to 0.30656. One bit selecting between two designs lowers the expected error to 0.20711. [Model and examples](records/e9c78104-76f1-4c8d-9702-1e87ac33faa6.md)

A separate [seven-bit decoder](artifacts/tc-followup/cover/decoder.md) uses [Lluis Eriksson’s 32-cap theorem](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/ARR-2026-18YK5FEZFS9CXAM0-v1.pdf) for the sharp sphere budget and equality case. The [credit notes](docs/tc-manuscripts.md#sources-and-credit) trace this application, two other AIRR leads and the PR discussion.

</details>

### Hadamard signs and rectangular trades

- **[HS · Shared signs from a table or a linear circuit](drafts/shared-signs-from-a-table-or-circuit-v3.pdf).** For [Sao et al., Open Problem 2](https://arxiv.org/html/2609.05641v1#S10), the large-bank condition for a matrix product is $M+N \ge K$, with inner dimension $K$. Arbitrary tables with much smaller banks remain open. [Illustrated guide](drafts/shared-signs-from-a-table-or-circuit-guide.md) · [Lean proof](lean/WalshSigns/Scan/README.md) · [Review](records/c7f03a22-5ca7-434b-a25c-574c456eafae.md) · [Independent replay](records/cdf9a7a5-1458-4c9e-ac5a-5ba2f179ef5c.md)
- **[Fast deterministic Walsh sign selection](drafts/deterministic-walsh-sign-selection.pdf).** The Sylvester–Walsh case covers every bank size at the arithmetic cost of a fast transform per vector, up to a constant factor. [Lean proof](lean/README.md#walsh-sign-selection-in-lean) · [INT4 replay](records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md)
- **[RT · Rectangular trades in real Hadamard matrices](drafts/rectangular-trades-in-real-hadamard-matrices.pdf).** For [Ó Catháin and Wanless, Question 3](https://arxiv.org/pdf/1502.02353#page=8), an order-four trade lies outside the binary span of legal rectangles. Even successive switches leave two order-twenty tables disconnected. [Order-four Lean proof](lean/WalshSigns/Research/RectangularTrades.lean) · [Written argument](records/1d19217b-a352-48aa-9315-694343d46bd0.md) · [Review](records/cec6cb30-8d9f-4b34-be52-0a31fb534399.md)
- **[Reconstructing Hadamards near a hidden Walsh table](drafts/reconstructing-hadamards-near-walsh.pdf).** For a power-of-two order $d$ and exactly $d$ edits, the [sharp maximum rank](artifacts/kh-sprint-2026-12-19/h1/minimum.md) of the difference is $\min(d,8)$. Given an edit bound of $d$ times a polylogarithmic factor, reconstruction and signing are near-linear even for one vector. [Scope](artifacts/kh-sprint-2026-12-19/h1/scope.md) · [Rank review](records/5c847934-a782-48f6-a3b8-4fb37d9c283c.md) · [Reconstruction review](records/729f9523-dc36-41cd-b306-90d030664029.md)

The related papers on [learning hidden structure](drafts/learning-hidden-hadamard-structure.pdf) and [lossless rank dispersers](drafts/rank-dispersers-and-hadamard-signing-v2.pdf) give written constructions and [finite checks](artifacts/kh-sprint-2026-12-19/h1/README.md).

### Attention and retrieval

- **Li · Resolved subquestion.** For [Runguo Li’s sampling question](https://arxiv.org/html/2610.24991v1#A6.SS2), the [geometric index](artifacts/kv-cache-reuse/li-k-search/shallow-sampling/proof.md) recovers exactly the row IDs a scan would sample on a supplied threshold grid. Sparse expected hits and the stated growth conditions give sublinear expected work. Paying for adaptive stopping and dense fallback remains open. [Decision](records/c9d1f63d-bf11-484f-8c61-2b18aa0b6910.md) · [Review](records/abb7d6ae-c8d5-4b42-bcb0-33ef2c8678ad.md) · [Finite marks](artifacts/kv-cache-reuse/li-k-search/rational-inputs/finite-marks.md)
- **ReKV · Resolved subquestion.** [When feedback saves reads in RefineKV](drafts/refinekv-mixed-state-rescoring.pdf) answers the [re-scoring question](https://arxiv.org/html/2611.28171v1#S7) on four constructed caches. One refresh saved **17.5%** in mean charged bytes versus the best common fixed order. The original certificate required full expansion on the [decoder test](records/01c69cc2-2f07-4024-b069-c7d04c00fd0b.md). [Decision](records/22e419bf-f35b-49b4-820b-1a69f97fa4e3.md) · [Lean proof](lean/KVReads/RefineKV/Feedback/README.md) · [Illustrated guide](drafts/refinekv-mixed-state-rescoring-guide.md) · [Replay](records/e2dcfe08-a282-491c-8740-42e5d0f6e109.md)
- **[Certified candidate generation for Li’s sparse attention sample](drafts/certified-candidate-generation-for-li.pdf).** With one [paid starting level](https://arxiv.org/html/2610.24991v1#A6.SS3) per head and finite BF16 values, the block reader meets the 5% weighted-RMS error target on all heads with probability above 95% per call. [TeX](drafts/certified-candidate-generation-for-li.tex) · [Lean proof](lean/KVReads/Li.lean) · [Guide and replays](lean/KVReads/Li.md) · [Review](records/d1d9da6e-8e0e-4d28-bf77-5d5679bd97c4.md)
- **[Exact shared-mark retrieval on a BF16 grid](drafts/shared-mark-retrieval-fixed-bf16-v3.pdf).** A bounded ratio of weight estimates gives polylogarithmic expected bit work including fallback. At the displayed settings the reader started dense at every replayed length. [Lean proof](lean/KVReads/SharedMarks/ChargedFixedBF16-v3.md) · [Review](records/ae4cecfa-8a4b-4474-90c1-fe883387c270.md)
- **[Certified value refinement for growing KV caches](drafts/certified-value-refinement-for-growing-kv-caches-directed-v2.pdf).** The directed scan checks which value refinements a decoder can skip and charges those same decisions in bytes. [Lean proof](lean/KVReads/RollingValue/DirectedSnapshotOverview.md) · [Independent replay](records/b23b5abb-c0a3-44aa-b45b-8984102b9dca.md)
- **[Certifying attention while refining keys and values](drafts/certifying-attention-refinement.pdf).** A compact key scan and selective refinement bound error against dense attention. [Lean proof](lean/KVReads/AttentionRefinement/README.md)
- **[Auditing RefineKV’s certificate](drafts/refinekv-rescoring-certificate-audit.pdf).** A lower bound shows when no ordering can avoid opening all the pages. [Lean proof](lean/KVReads/VerifyRefineKV.lean)
- **[Certified compact attention at decode time](drafts/rekv-certified-compact-attention.pdf).** In 32 held-out GB10 layer cases, immediate reuse beat lossless packed attention on two KV groups together and lost on either group alone. [Engineering guide](drafts/rekv-certified-compact-attention-guide.md) · [Warm GQA note](drafts/rekv-warm-gqa.note.md) · [Independent check](records/591cb0bf-ab7b-4260-aa78-34bcb7095fe6.md)

<details>
<summary>Contributors, reviews and edition history</summary>

[Robert Thomas Collins (@robbiemu)](https://github.com/robbiemu) set the research scope. Each question in the research map links to the original records with roles, methods and checks. For the selection, calibration and shared-factor papers, see the [claim-by-claim evidence](docs/tc-manuscripts.md), [Lean statement checks](lean/CheckTCStatements.lean), [internal reviews](docs/tc-manuscripts.md#proof-revisions-reviewed) and [second review and replays](artifacts/pr22-review/README.md).

- **K · Integer index** · @robbiemu (research direction) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, original integer reader, Lean and independent checks) · ChatGPT 6 Pro (review, direct proof and manuscript contributions) · GPT-6.2 Astra (growing precision and relative counts in ChatGPT)
- **K · Rolling refinement** · @robbiemu (growing-cache comparison) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)
- **[K3 · Unread regions](records/e0bf06bd-2844-4634-bdfe-5faedda94333.md)** · @robbiemu (regional output test) · OpenAI Codex (GPT-6.2 Astra)
- **[K4a · Staged keys](records/49769be0-6265-4445-bea7-88a3dffd091e.md)** · @robbiemu (investigation direction) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)
- **K4a1 · Fixed policy** · @robbiemu (direction) · OpenAI Codex (GPT-6, GPT-6.2 Sol)
- **[K4f · Shared marks](records/938d7d80-b3e2-45b9-a40f-6fcf9d1ecf01.md)** · @robbiemu (comparison design) · ChatGPT 6 Pro (review and direct contributions to the reader controls) · OpenAI Codex (GPT-6 and GPT-6.3 Astra)
- **K1b · Selective reads** · ChatGPT 6 Pro (review and experiment proposal) · OpenAI Codex (GPT-6.2 Astra)
- **K2 · Lower bound** · OpenAI Codex (GPT-6, GPT-6.2 Astra)
- **Attention refinement** · @robbiemu (lattice idea) · ChatGPT 6 Pro (assessment, initial value suggestions) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra (audit)
- **Li · Block index** · @robbiemu (research direction) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, block index, paper, Lean proof and independent checks) · ChatGPT 6 Pro (direct research contributions and review of the reporting criterion) · GPT-6.2 Astra (earlier geometric construction and proof)
- **Li · BF16 grid** · @robbiemu (research direction) · OpenAI Codex (GPT-6.2 Astra and Sol, proof, replay and review)
- **Li · Geometric index and finite marks** · @robbiemu (research direction) · ChatGPT 6 Pro and GPT-6.2 Astra (construction, proof and review) · OpenAI Codex (GPT-6 and GPT-6.3 Astra, scope and independent checks)
- **ReKV · Refresh comparison** · @robbiemu (re-scoring follow-up) · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)
- **RefineKV manuscripts** · @robbiemu (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra (manuscript)
- **ReKV3a · Warm GQA** · OpenAI Codex (GPT-6.3 Astra)
- **HS · Large banks** · OpenAI Codex (GPT-6.3 Astra)
- **Walsh signing** · @robbiemu (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6.2 Astra, ChatGPT 6 Pro (review)
- **RT · Rectangular trades** · OpenAI Codex (GPT-6.3 Astra)
- **[H1c · Unknown edits](records/423403a1-1fe2-4632-a51b-6e182d166b6a.md)** · OpenAI Codex (GPT-6.3 Astra)
- **[H2 · Layer error](records/6b0b4336-715b-4e2c-80bf-784b15c5b827.md)** · OpenAI Codex (GPT-6 and GPT-6.3 Astra) · ChatGPT 6 Pro (comparison proposal) · ChatGPT 6.3 Pro (post hoc analysis)
- **LT, C and GF1 · Three papers** · @robbiemu (research directions) · OpenAI Codex · GPT-6.3 Astra (manuscripts and integration) · GPT-6.2 Astra (Lean and internal proof checks) · GPT-6.2 Sol (driver checks). Earlier contributions are recorded with the [source editions](docs/tc-manuscripts.md#edition-history).
- **T2a · Class blocks** · OpenAI Codex (GPT-6, GPT-6.2 Astra)
- **T1c and T1c1 · Selection** · @robbiemu (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (review, counterexample)
- **C2a · Rounding** · OpenAI Codex (GPT-6, GPT-6.2 Sol and Astra)
- **C3a · Scale choice** · OpenAI Codex (GPT-6, GPT-6.2 Sol)
- **C4 and C4a · Fixed grids** · @robbiemu (direction) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (review, exact witnesses)
- **GF · GaugeFloors** · @robbiemu (direction, seed examples) · GPT-6, GPT-6.2 Sol and Astra (research) · GPT-6 and Astra (Lean) · ChatGPT 6 Pro (search plan, review)

</details>

## License

Original writing and research records use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Original software uses the [MIT License](LICENSES/MIT.txt). Third-party material retains its own terms. [Licensing and attribution](LICENSE.md)
