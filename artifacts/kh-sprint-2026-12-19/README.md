# Can certified reads save time, and how far does sign selection go?

**K saved time on warm, matched GQA layer replays. H2 met its frozen MLP error gates. H1 met the full-scan milestone. [H remains open](../../records/d336fd98-12cb-4c76-bc4c-04066172c4a8.md)** because arbitrary supplied Hadamards with small banks still lack a deterministic near-linear selector with all setup charged.

This sprint started in the local checkout on srvmini3 at `4808d79ab987e3a0b5bb4c2d07a90c15a832b96b`. The [opening decision](start.md), [frozen H2 plan](h2/plan.md), [assignment log](assignments.md), [H1 proof index](h1/README.md) and [formalization](formalization.md) give the sequence of experiments, proofs and independent checks.

The [continuation and its open directions](continuation.md#position-at-the-end-of-the-continuation) compares the live routes and links five working papers. The [table scan](../../drafts/shared-signs-from-a-table-or-circuit-v2.pdf) now has a [Lean proof and reproduction guide](../../lean/WalshSigns/Scan/README.md). The [structure theorem](../../drafts/learning-hidden-hadamard-structure.pdf) covers dephased binary rank at most $k+2$ at order $2^k$. The [reconstruction theorem](../../drafts/reconstructing-hadamards-near-walsh.pdf) covers $ad$ changes around a hidden Walsh table even for polylogarithmic $a$, including setup.

## Results

### K went ahead

The [warm comparison](k/README.md) used existing Qwen2.5-1.5B-Instruct operands, immediate ReKV and tuned raw split-K. The [paired driver](../rekv-engineering/serving/paired_gqa.py) ran both arms in alternating order on identical BF16 requests over 64 appends, layers 0 and 27 separately, eight histories near 32K, 12 heads and two KV groups. Every walk included staging, appends, promotions, guards, repairs, dense fallback and output assembly. [Result](../../records/03b0eece-a305-4405-968a-171cc4616ceb.md) · [Review](../../records/591cb0bf-ab7b-4260-aa78-34bcb7095fe6.md)

| Accounting | Compact versus raw |
| --- | --- |
| Warm walk, paired median within case then across cases | **0.590** of raw time, faster in 15 of 16 cases |
| Each warm installation, graph setup and walk | **0.840**, faster in 13 of 16 cases. Order-specific medians 0.922 and 0.776 |
| Sum over measured runs including setup | 1.434 s versus 1.615 s |
| Sum also charging the observed priming pairs | **9.856 s versus 1.836 s**. The measured saving did not recover first-use costs |

All 12,288 distinct head outputs per arm were checked against the correct causal prefixes. Maximum relative error upper bounds were 0.925% compact and 0.194% raw under the 5% request relative to the **largest visible value norm**. Compact used more live memory. The 89 dense head completions per panel pass were all on layer 0. The only warm loss had 27 completions.

This concerns a fixed-input warm layer on a shared GB10. The [K-closing reader](../../records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md), the 9.79% Qwen3 charged-byte difference on one history with a weighted RMS request, and the earlier staged Metal pilot have separate endpoints. The [setup and baseline check](start.md) explains why the layer test was viable. [ReKV3a](../../records/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) still requires a full decoder, fixed memory and changing cohorts. The unit of measurement here was the complete walk.

### H2 measured projection error

The [current criterion](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) allows a specified input class. One frozen vector of 128 signs was used across both layers 4 and 12, both domains and all groups within each projection bank of Qwen2.5-1.5B. The two banks had separate fits. Groupwise INT4 used a stored FP32 step at 90% of rotated peak divided by seven, with signed codes from −7 to 7. The [measurement](h2/README.md) scored actual projected output squared error on 1,213 parents disjoint from 48 calibration parents. [Result](../../records/10aa31b6-e270-49f8-9b3c-c2dbc6232c8f.md) · [Review](../../records/d4dff009-d9fb-4c80-83d8-663c943f9323.md)

* **MLP down passed all four layer/domain cells**, including absolute, p99 and parent-tail gates against plain and 18 budgeted search winners. Dyadic took 3.178–3.182 s median, bracketed by plain plus two draws at 3.011 s and plain plus three at 3.936 s. Construction, scoring and verification counted. Plain alone took 1.173 s and had lower held-out SSE in every cell. All 15 distinct evaluated MLP masks passed. The gates demonstrate control for this class and give no evidence that paying for this search improves it.
* **Attention output failed all four cells** on the parent regression criterion. Layer 4 code improved on every search in aggregate SSE and still failed that gate. A changed quantizer or selection objective needs its own frozen test.
* The [plan](h2/plan.md) was informed by earlier work and has no independent timestamp. Removing the 192 previously studied evaluation parents preserved the MLP result. One MLP token still regressed 41.3% against a search winner. The gates allow individual regressions.
* The [independent projection replay](h2/all_outputs.json) checked all 669,576 held-out scores, all candidate calibration scores and the 36 search winners on the same captured arrays. After the initial [spot check](h2/projection.json), the separate [calibration audit](h2/calibration.md) checked all 1,320,192 mask/group crests and all 240 dyadic prefix decisions under its arithmetic assumptions. These post-fit checks were outside measured selector time. [Calibration result](../../records/b19223f8-0dcc-4f74-ab74-5fd125df4013.md) · [Review](../../records/6d3c9c99-d1bf-4925-ae98-5c82c4dad583.md)

The H2 measurements concern local activation quantization. They use different layers and inputs from K. Combining these numbers would give no end-to-end latency or error estimate.

### H1 reached the scan milestone

The [charged scan](h1/scan.md) selects one shared mask meeting $\|H\operatorname{diag}(s)x_i\|_\infty\le\|x_i\|_2\sqrt{2\ln(4md)/d}$ for **any** supplied sign table divided by $\sqrt d$ in $\widetilde O(d^2+md)$ exact-real operations. This reaches the [full time target](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) when $m\ge d$. It does not include returning every transform. [Result](../../records/1f80562e-1a18-446e-b1c0-4a3eb017d276.md) · [Review](../../records/24dc8f35-ae9a-436f-a171-cba91252912b.md)

The walk bounds a capped polynomial charge, then compares the true weighted energies of the two directions. An excess bound keeps the polynomial valid before evaluating it. The [Lean proof](../../lean/WalshSigns/Scan/README.md) constructs the rough signs, checks both walks, builds the packed replies, verifies the final mask and bounds the work of the charged passes. Translating each pass allowance into elementary operations remains a written argument. The [Chinese remainder refinement](h1/crt.md) reduces the generated integer code size from $md\,\mathrm{polylog}(4md)$ to $\min(m,d)\,\mathrm{polylog}(4md)$ in the scan. Arithmetic remains unit-cost on unbounded exact registers, without a bit-time or practical performance claim.

The [proof index](h1/README.md) links the H1 results and their reviews. A non-Walsh fixed union of affine pieces, a polylogarithmic number of translation orbits on either axis, a known column hierarchy and an efficient supplied circuit each give narrower ways around the scan. None is promised for arbitrary raw entries. The [permutation lower bound](h1/permutations.md) shows even a mask alone needs $d\log_2 d-O(d)$ probes with probability $1-O(d^{-2})$ over a **uniform zero-fixing hidden column permutation**, for each deterministic selector correct on every such input with the given ramp. This fixes the leading read cost for that family. It is compatible with the requested near-linear time.

### What a nearby Walsh table buys

The [distance and access results](h1/README.md#how-much-can-change-around-a-hidden-walsh-table) distinguish three questions.

* **Can one mask cover every nearby matrix?** For a single all-ones input at the Walsh center, the [sharp order](h1/cube.md) of the largest radius is $\Theta(d\sqrt{\log d})$ changed entries. At order 256 three switches take a particular peak from 16 to 64 while leaving 192 rows and 32 columns intact. This does not give a lower bound against arbitrary adaptive queries.
* **Can we find the changes?** With polylogarithmically many unknown exceptional rows and columns together, [deterministic recovery and signing](h1/outliers.md) meet H1, even for some families whose binary rank grows quadratically in $\log d$. The order-1,024 check found 3,328 provisional errors on five rows and four columns and recovered the whole matrix. It used 1,473,536 calls to 891,580 distinct addresses. A cached implementation could reuse those addresses. This is a correctness check.
* **What if changes are spread out?** For any fixed $a$, at most $ad$ sign changes preserving Hadamard orthogonality at a Walsh center give a [bounded real rank difference](h1/trade_rank.md). At exactly $d$ changes the [sharp bound](h1/minimum.md) is $\min(d,8)$. A skew Hadamard center allows full rank at the same distance. The [deterministic learner](h1/area.md) first finds a center in $d\,\mathrm{poly}_a(\log d)$ operations. The [continuation](h1/dispersers.md) now locates all remaining pivots within that same setup bound, even for one input. The [translated grids argument](h1/polynomial.md) and [hidden-coordinate step](h1/fibers.md) now reach polylogarithmic $a$ deterministically.

## Branches at the first checkpoint

See the [current comparison](continuation.md#what-remains-worth-testing) for the later outcomes. The opening branches tested representation, charged work on arbitrary entries and obstructions separately. Their combination exposed the choice below. A known tree defeats any fixed number of probe batches yet admits a [fast adaptive algorithm](h1/tree.md). Likewise, [very reliable cell predictions](h1/majority.md) can leave no common mask. Thus an access lower bound must handle adaptive queries and actual mutually compatible Hadamards. A positive result has to pay for finding any representation it needs.

| Aim | Evidence in hand | Smallest useful next test and failure condition |
| --- | --- | --- |
| Full H1 by direct selection | The [scalar reduction](h1/score.md) only needs bounded exponential means with inverse-polylogarithmic additive error. [Fixed batches](h1/hidden.md) already fail for the simpler linear score. | Start with $m=1$ and the last section's linear $F(A)$. Distinguish $F\le1$ from $2\le F\le4$ adaptively at near-linear total cost on raw entries, or keep an exact pair of indistinguishable completions through such a transcript. The two-case test is a prerequisite for this oracle route. A full solution still needs the block statistics and required precision, or a proof that the walk avoids them. |
| Full H1 by learning, or a genuine access obstruction | [Local counting](h1/cofactors.md) gives a quadratic dependence on radius. [Hidden grids](h1/grids.md) and [universal cancellations](h1/pair-cancellation.md) have far less entropy. [Known-hole decoding](h1/barriers.md) presently starts with a supplied complement. | For a family outside these promises, try to charge $O(r\,\mathrm{polylog}\,d)$ bits for the $rd$ deviations, or exhibit a ball with larger log count. A universal linear estimate would imply near-linear identification probes. Then find the splitting probe and sign without exhaustive enumeration. A negative result also has to force incompatible masks. |
| Deterministic H1 beyond the two promised classes | The [rank disperser](h1/dispersers.md) settles both generation costs in the [parameter comparison](h1/README.md#how-the-rank-setup-was-resolved). | At dephased rank $k+2$, test a collision-free prediction. If it is nonorthogonal, a Walsh convolution finds a mismatching line. If it is Hadamard, does any residual still supply an affine witness of codimension $k+O(\log k)$? |
| Broader H2 reliability | The measured calibration peaks are controlled in both banks, yet none of eight evaluated attention masks clears all error gates. | Decide whether the quantizer must stay fixed. If it does, freeze a parent-tail-aware calibration objective and the same measured search budget before using genuinely new evaluation parents. Retain both layers, plain and every comparator. Stop on any failed cell. This would require Spark again and does not settle H1. |

**Continuation.** The [handoff](continuation.md) records the further work on unrestricted H1. The [formalization](formalization.md) covers the scan and circuit selectors, with the product application when $M+N\ge K$. The [attention follow-up](../../investigation/79813252-b561-485c-bcbb-273c83140b4a.md) is parked. The [K engineering note](../../drafts/rekv-warm-gqa.note.md) explains the warm-layer endpoint.

## Checks and restart

From the checkout root, run the following lightweight checks. The Python driver uses only the standard library, with assertions enabled. It runs a fixed list sequentially and does not import the measurement stack.

```sh
python3 -B artifacts/kh-sprint-2026-12-19/check.py
python3 -B artifacts/kh-sprint-2026-12-19/formalization/certificate_boundary.py
ruby scripts/build_map.rb --check
python3 -B scripts/check_manuscript_coverage.py
shasum -a 256 -c lean/SCAN-SHA256SUMS
python3 -B scripts/test_research_coverings.py
python3 -B scripts/render_research_coverings.py --check
git diff --check
```

* Python 3.15.2 and 3.11.15 each passed five receipt checks and 94 finite H1 checks. Use Python 3.11 or later. The system 3.9 interpreter lacks `int.bit_count`. The finite replays illustrate identities and edge cases. They do not run the full asymptotic walk, load weights or remeasure timing. An early two-axis Fourier cross-check on a larger fixture was stopped for excessive runtime. [The saved test](h1/slices_check.py) checks both one-axis orientations against direct answers on all six cases and the older two-axis method on four smaller ones.
* Before formalization, `ruby scripts/build_map.rb` regenerated the map, diagram and five affected question pages. Its `--check` passed for 63 questions, 38 cross-links and 539 contribution records. That checkpoint included 45 new results, 45 new reviews and two new questions. No catalogue decision changed. The three graph tests and the covering render check passed. All 250 artifact references across the new records matched their digests. The [revision note](assignments.md#evidence-revisions) lists three Markdown spacing corrections.
* Ruff 0.15.22 passed on H1 and `check.py`. The optional wider check reported nine E402 findings in the pinned measurement and replay sources, where imports follow module-path or runtime setup. These files retain the measured and reviewed revisions. No lint rule was disabled.
* At the first checkpoint a clean Spark build with `lake --wfail build WalshSigns.Research.CappedEnergy` and `lake env lean -DwarningAsError=true CheckCappedEnergyAxioms.lean` from `lean/` passed under the pinned Lean 4.36.0 toolchain. The audit inspected 104 declarations and the seven named results used only `propext`, `Classical.choice` and `Quot.sound`. For that intermediate result see [formal scope](../../lean/WalshSigns/Research/README.md).
* The [manuscript inventory](../../lean/Manuscripts.md) now includes the second edition and its [reproduction guide](../../lean/WalshSigns/Scan/README.md#reproduction). The coverage check uses tracked sources. Two historical rolling-value editions still lack adjacent PDFs, as documented in the inventory. The [formalization handoff](formalization.md) records the clean build, audits and limits of the verification. [Result](../../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) · [Blind review](../../records/f5ac818b-1940-4906-adf8-17d76708489a.md)
* The [assignment log](assignments.md) and [continuation](continuation.md#coordination) record the actual models, efforts and substantive findings. The desktop environment reported GPT-6.3 Astra Persistent. A verified GPT-6.3 Astra Max agent coordinated the research. Reviews were in fresh Astra contexts. Project adoption still requires the [outside-author and maintainer process](../../CONTRIBUTING.md#map-and-editorial-review).

**Initial experiments on Spark.** Heavy runs used `ssh robbie@spark-885a.local`, isolated caches and read-only source operands. We checked available memory, pressure, load, active compute processes and GPU utilization at launch. The initial guards used more than 20 GiB available, one-minute load below 4, memory PSI avg10 below 0.1 and GPU utilization below 5%. A capture was deferred until pressure cleared after the smoke test. Heavy jobs ran serially. No heavy step ran on srvmini3.

After the jobs, nine saved data and receipt hashes matched the Spark originals. The private experiment directory was removed after checking ownership, identity and use. Production inference was active with the same process after cleanup. The [K](k/README.md#reproduction) and [H2](h2/README.md#checks-and-reproduction) instructions are for a fresh private Spark directory if a new run is warranted. Recheck headroom then. Defer if unsafe. No service or privilege change is required for these checks.
