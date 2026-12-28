# Lean formalizations

The proofs use one pinned Lake project. Each formalized manuscript listed below has a build target and proof guide. The [manuscript inventory](Manuscripts.md) traces both directions, including older editions, research targets and exceptions. The [K proof-status table](../artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status) distinguishes Lean theorems from written proofs and replay evidence.

| Manuscript | Lake target | Proof guide |
| --- | --- | --- |
| Fast deterministic Walsh sign selection | `WalshSigns` | [Walsh sign selection](#walsh-sign-selection-in-lean) |
| [Shared signs for Hadamard transforms from a table or a linear circuit](../drafts/shared-signs-from-a-table-or-circuit-v3.pdf) | `WalshSigns.Scan.Product` | [Selection, costs, certificate and exact fixtures](WalshSigns/Scan/README.md) · [Editions and proof scope](Manuscripts.md) |
| Certifying Attention While Refining Keys and Values | `KVReads.AttentionRefinement` | [Attention refinement](KVReads/AttentionRefinement/README.md) |
| Certified value refinement for growing KV caches | `KVReads.RollingValue` | [Rolling certificate](KVReads/RollingValue/README.md) · [Directed scan and issued vectors](KVReads/RollingValue/DirectedSnapshotOverview.md) |
| Incremental re-scoring and read-budget bounds for RefineKV | `KVReads.RefineKV` | [RefineKV certificate](KVReads/RefineKV/README.md) |
| When Feedback Saves Reads in RefineKV | `KVReads.RefineKV.Feedback` | [RefineKV feedback](KVReads/RefineKV/Feedback/README.md) |
| Sharp error and attainable products in fixed-grid contraction quantization | `FixedGridQuantization` | [Fixed-grid quantization](FixedGridQuantization/README.md) |
| Certifying gradient top-k and update alignment from partial observations | `GradientSelection` | [Gradient selection](GradientSelection/README.md) |
| GaugeFloors for rotated and correlated matrix quantization | `GaugeFloors` | [GaugeFloors](GaugeFloors/README.md) |
| Exact Shared-Mark Retrieval on a Length-Scaled BF16 Grid | `KVReads.SharedMarks` | [Shared-mark retrieval](KVReads/SharedMarks/README.md) |
| Charged bounded-envelope retrieval with actual FP32 words | `KVReads.SharedMarks.ChargedFixedBF16` | [Fixed-BF16 theorem and v3 manuscript](KVReads/SharedMarks/ChargedFixedBF16-v3.md) |
| Certified attention from integer halfspace sums | `KVReads.Halfspace` | [Append-only writer, query bill and FP32 output](KVReads/Halfspace.md) |
| [Certified candidate generation for Li’s sparse attention sample](../drafts/certified-candidate-generation-for-li.pdf) | [`KVReads.Li`](KVReads/Li.lean) | [Exact sample IDs, skipped rows, paid work and simultaneous FP32 error](KVReads/Li.md) |
| [How many gradients does a selection diagnostic need?](../drafts/sharp-probe-limits-for-gradient-selection.pdf) | `ProbeLimits`, `ProbeLimits.Replay` | [Four sharp caps, coverage of excellent updates and fallback costs](ProbeLimits/README.md) |
| [What must an exact calibration service remember?](../drafts/information-cost-of-tiled-calibration.pdf) | `CalibrationInformation` | [BF16 losses, recovery and exact bit counts](CalibrationInformation/README.md) |
| [When two products share a quantized factor](../drafts/when-two-products-share-a-quantized-factor.pdf) | `SharedAxes` | [Joint floors, gap, endpoint and plane tradeoff](SharedAxes/README.md) |

The last three entries use [tc-manuscripts.toml](tc-manuscripts.toml) with the same toolchain and dependency manifest. Earlier editions pin the original Lake file by digest. Build the three targets and the shared audit from `lean/` with the [edition commands](../docs/tc-manuscripts.md#lean-verification).

## Research proofs

The [capped direction](WalshSigns/Research/README.md) is still available as a separate target, `WalshSigns.Research.CappedEnergy`. Its rough-signing hypothesis is discharged in the [complete selection proof](WalshSigns/Scan/README.md).

The separate `KVReads.Research.ScoreFeatures` target retains a finite-duality proof for studying alternatives to polynomial moments. [Score-feature proof guide](KVReads/Research/README.md)

The `KVReads.RefineKV.Switching` target checks the newer separation against free switches among the initial scores. [Initial-list switching proof](KVReads/RefineKV/Switching/README.md)

## Walsh sign selection in Lean

This package checks the deterministic construction in *Fast deterministic Walsh sign selection for low-bit quantization*, manuscript revision `d426bd17fe910c4fd6619d364b43b1b64c8772a4`. The TeX SHA-256 is `2496738b5de80563a107f83983ad98ada52fc09dc961887ff5cc736a1e7f4ee5`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/d426bd17fe910c4fd6619d364b43b1b64c8772a4/drafts/deterministic-walsh-sign-selection.tex)

`WalshSigns.sharedWalshSigns` is the main statement. The bank has type `Fin m → Bits k → ℝ`, with `Bits k = Fin k → ZMod 2` and $d=2^k$. One call to `runWalsh` returns the common mask and every signed transform of the original rows. Bit zero decodes to $+1$, and bit one to $-1$. The theorem includes zero rows and $d=1$. [Main theorem](WalshSigns/Theorem.lean) · [Representation](WalshSigns/Definitions.lean)

### Manuscript correspondence

| Manuscript step | Checked declarations | Source |
| --- | --- | --- |
| Adjacent-block butterfly and right-mask character shift | `signedWalsh_cons`, `signedWalsh_translate`, `Selected.merge_transforms`, `energy_signedWalsh` | [Walsh](WalshSigns/Walsh.lean) · [Merge](WalshSigns/Selection/Merge.lean) |
| Uniform suffix averaging and greedy prefix choice | `Prefix.avg_scoreAt`, `chooseShift_score_le`, `chooseShift_treeAndRunOps` | [Frontier](WalshSigns/Prefix/Frontier.lean) · [Prefix](WalshSigns/Prefix.lean) |
| Outside factors and nonincreasing potential | `outside_weight_eq`, `selectPrepared_spec`, `runWalshWith_moment_le` | [Selection](WalshSigns/Selection.lean) · [Theorem](WalshSigns/Theorem.lean) |
| Original-row outputs and simultaneous crest bound | `runWalshWith_output`, `squaredCrest_normalizedWalsh`, `runWalsh_peak_le`, `sharedWalshSigns` | [Run](WalshSigns/Run.lean) · [Quantization](WalshSigns/Quantization.lean) · [Theorem](WalshSigns/Theorem.lean) |
| Exact-real work and output-inclusive space | `runWalsh_work_le`, `Space.postorder_runWalsh`, `Space.runWalshSlots_le` | [Work](WalshSigns/Cost.lean) · [Working slots](WalshSigns/Space/Run.lean) |
| Worst-case bank and factor-two comparison | `worstCaseLowerBound`, `upperBound_le_twice_lowerBound` | [Lower bound](WalshSigns/LowerBound.lean) · [Comparison](WalshSigns/BoundComparison.lean) |
| Rowwise and energy-weighted absmax error | `absmax_walsh_relative_error_le`, `runWalshWith_weightedPeak_le`, `runWalshWith_absmaxBank_le` | [Quantization](WalshSigns/Quantization.lean) · [Weighted run](WalshSigns/WeightedRun.lean) |
| Uniform-mask tail and expected two draws at the looser threshold | `avg_exp_signedWalsh`, `randomMask_bank_tail`, `randomMask_expectedDraws_le_two` | [Random masks](WalshSigns/Moments/RandomMask.lean) |
| Exact motivating example, rounding counterexample and certificate | `ExactReplay.motivatingExample`, `ExactReplay.int4AbsmaxRealErrors`, `ExactReplay.int4FixedClipErrors`, `ExactReplay.within_iff_crest` | [Exact fixtures](WalshSigns/ExactReplay.lean) · [Certificate](WalshSigns/ExactReplay/Walsh.lean) |
| Executable fixture for the full selector | `normalizedInput_eq`, `ExactReplay.Selector.four_fixture`, `ExactReplay.Selector.zero_width_one` | [Run](WalshSigns/Run.lean) · [Full-run fixtures](WalshSigns/ExactReplay/Selector.lean) |

The selector visits dyadic blocks in postorder. Both child products are cached, so each child run receives the correct outside weight. The prefix procedure compares two scores from cached means and chooses zero on equality. A zero-norm row gets a zero normalization factor without division. The lower-bound bank uses the origin and coordinate basis to fix the affine signs, then puts one row in the bank for each assignment of the remaining support signs. [Selection](WalshSigns/Selection.lean) · [Lower-bound construction](WalshSigns/LowerBound/Matching.lean)

For $m>0$, the checked work allowance is $35md(k+1)$ unit-cost real operations, including comparisons, `cosh` evaluations, normalization, temperature setup, and restoration of the output. The checked working-space allowance is $452md$ slots in a postorder buffer model. Slots cover scalar values, bits, indices, tags, and references. The input and output bank count toward the allowance. These bounds concern the exact-real operation and buffer models. The archived Python implementation uses level-order merges and floating-point score arithmetic, so its selected mask can differ. The Qwen results and wall-clock timings come from the recorded experiments. [Work model](WalshSigns/Cost.lean) · [Space model](WalshSigns/Space.lean) · [Archived selector](../scripts/replay_hadamard_signs.py)

### Reproduce the checks

`lean-toolchain` pins Lean 4.36.0. The Lake manifest pins Mathlib 4.36.0 at `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` and locks its dependencies. From this directory, `lake exe cache get` can fetch the dependency build cache before running these commands.

```bash
set -o pipefail
lake --wfail build WalshSigns WalshSigns.Prefix.Replay WalshSigns.ExactReplay.Main
lake env lean -DwarningAsError=true CheckAxioms.lean
lake env lean -DwarningAsError=true WalshSigns/Prefix/Replay.lean
lake env lean --run WalshSigns/ExactReplay/Main.lean \
  | python3 WalshSigns/ExactReplay/reference.py --check
```

The prefix replay checks exact candidate scores, shared weighting, ties, an empty bank, and depth zero. The independent Python `Fraction` replay checks ten output lines covering the full selector, the four-coordinate spectra, the errors $0$, $1/49$, $19/100$, and $163/784$, a one-coordinate row, a zero row, and certificate equality. In the full-run fixture the temperature is $2\log 2$. On the visited inputs the square roots and hyperbolic cosines have exact rational values, so the same `runWalshWith` program can use a rational oracle. The oracle checks integrality on each cosh call and squares each proposed rational root back to the input. The executable exits if either check fails. [Prefix replay](WalshSigns/Prefix/Replay.lean) · [Exact oracle](WalshSigns/ExactReplay/Selector.lean) · [Independent replay](WalshSigns/ExactReplay/reference.py)

The Lean verification workflow runs these commands for changes to the Lean package or its workflow. The axiom audit fails if a declaration in the imported project modules depends on anything outside `propext`, `Classical.choice`, and `Quot.sound`. The named audit prints dependencies for the declarations cited in the result record. [Workflow](../.github/workflows/lean.yml) · [Strict audit](CheckAxioms.lean) · [Named audit](Verify.lean)
