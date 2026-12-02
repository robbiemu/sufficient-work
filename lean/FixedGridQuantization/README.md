# Fixed-grid contraction quantization in Lean

The proof target follows *Sharp Error and Attainable Products in Fixed-Grid Contraction Quantization* at revision `6e04a9d0ab313ec307bc9a7481a211474a6972f3`. The TeX SHA-256 is `05f183973c5c5f2450d5d3657bd506e9ab2e9baa3569de82800e5a0c90762d80`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6e04a9d0ab313ec307bc9a7481a211474a6972f3/drafts/fixed-grid-contraction-quantization.tex) · [Target](../FixedGridQuantization.lean)

| Manuscript claim | Lean declarations and hypotheses |
| --- | --- |
| Scalar sumset attainment | `Scalar.scalar_sumset_attainment` quantifies over positive inner width, two finite real codebooks each containing zero and a nonzero point, all input row and column vectors, and arbitrary nearest-point tie rules. The minimum uses actual invertible real matrices. [Proof](Scalar/Attainment.lean) |
| Uniform grids and signed copies | `Scalar.signed_uniform_grids` proves the largest consecutive gap and the optimized in-range and saturated worst errors for positive grid steps and integer half-widths at least one. `Scalar.signed_copies` and `Scalar.scaled_copies` give the Frobenius formula with odd or scale-compatible quantization. [Uniform grids](Scalar/Uniform.lean) · [Copies](Scalar/Copies.lean) |
| Positive diagonal changes | `Scalar.unit_ternary_diagonal` and `Scalar.unit_ternary_diagonal_minimum` identify the full reachable integer interval and its exact attained loss with ties rounded to zero. [Proof](Scalar/Diagonal.lean) |
| Matched absmax factors | `Scalar.matched_absmax_diagonal` verifies the two matched ternary losses for every $0\le\varepsilon<1/2$, both over positive diagonal gauges and their unit-absmax-preserving subset. `Scalar.matched_absmax_multilevel` gives the common real product, the absmax ranges, and both supplied-factor losses for every integer $L\ge1$ under arbitrary nearest tie rules. `Scalar.matched_ternary_geometry` and `Scalar.matched_multilevel_geometry` verify the common right Gram and signed row multisets. [Ternary pair](Scalar/TernaryAbsmax.lean) · [Multilevel pair](Scalar/MultilevelAbsmax.lean) |
| Exact square factor orbit and endpoint thresholds | `attainable_iff_gauge` requires an invertible square target. `endpointProduct_iff` uses strictly open positive endpoint thresholds. `allMaximum_iff_channelFloor` normalizes the channel signs for the positive saturated ternary symbol. [Orbit](Ternary.lean) · [Thresholds](Channels.lean) |
| Positive rank-one decompositions and fixed-axis box | `Coupled.positive_rankOne_decompositions` gives the greatest channel floor for two positive matrices of rank one. `Coupled.allMaximum_iff_gamma` and `Coupled.fixed_endpoint_thresholds` carry that floor to the stated endpoint rules. `Coupled.four_dimensional_box` gives the algebraic and attained minima in the full box, and `Coupled.seed_gap` checks the rational seed. [Target](Coupled.lean) |
| Equal right Grams, adjacent-code obstruction, and saturated ray | `Coupled.gram_matched_geometry` and `Coupled.gram_matched_losses` check the Gram identity and the different attainable errors. `Coupled.adjacent_entrywise_unique` and `Coupled.adjacent_distortion` give the unique entrywise optimum, its exclusion, and the exact attained loss on the adjacent-code family. `Coupled.saturated_ray` checks all branches of the symmetric ray, including the threshold equalities. [Target](Coupled.lean) |
| Constant row sums in arbitrary dimension | `constantRows_channel_bound` applies to every positive real factorization of a constant-row-sum target in dimension at least two. `symmetric_exact_floor` proves the attained sharp value for the positive symmetric two-level family. [Bound](Determinant/ConstantRows.lean) · [Attainment](Determinant/Symmetric.lean) |
| Depressed diagonals | `Depressed.exact_floor` gives the attained channel floor. `Depressed.rounded_endpoint_iff` decides actual all-maximum attainability for signed grids when at least one endpoint cell is open and the product of the thresholds is below $q/n$. `Depressed.ternary_iff` uses the specialized hypothesis $1/4<q/n$. [Thresholds](Depressed/Threshold.lean) · [Signed endpoint rules](Coupled/EndpointSigns.lean) |
| Ternary alphabet inequality | `ternary_rankOne_alphabet_inequality` applies to a single channel, and `ternary_product_alphabet_inequality` applies to every product in the square ternary alphabet. `Depressed.inRangeFamily_unreachable` and `Depressed.inRangeFamily_gap` give the explicit in-range family and its $7n/150$ gap. [Proof](AlphabetInequality.lean) |
| Near-threshold exact losses | `Depressed.localTarget_range` verifies invertibility and strict range. `Depressed.localTarget_alphabet_isLeast` and `Depressed.localTarget_attainable_isLeast` give both exact losses at $K_\epsilon$ in dimension at least three. `Depressed.localTarget_strict_cells` realizes each row or column drop in strict cells. `Depressed.localTarget_runner_iff` proves that the only products at the runner-up loss are the single-row and single-column drops. [Point optimum](Depressed/LocalMinimum.lean) · [Cells](Depressed/LocalCells.lean) |

The open-neighborhood extension, the determinant equality classification, and the rational Gram-matched family in higher dimensions remain in the manuscript argument.

The common matrix model uses deterministic ternary rounding, unbounded endpoint cells, and ties at magnitude one half assigned to zero. The arithmetic loss is measured against the unrounded product.

## Reproduce the checks

From the Lake project root, build and audit the manuscript.

```sh
lake --wfail build FixedGridQuantization ManuscriptAudit
lake env lean -DwarningAsError=true CheckFixedGridQuantizationAxioms.lean
```

The [exact replay](ExactReplay.lean) compares the ordered product for each of the 6,561 planar ternary factor pairs against the Python reference and counts 313 distinct products. It checks both half-step ties and compares the algebraic squared loss $197/200$ and the attaining witness loss $217/200$ at the rational seed. The [shared runner](../ReplayTC.lean) and [independent reference](../replay_tc_reference.py) reproduce the comparison together with the other manuscripts.

Run the joint executable replay from the Lake project root with Python 3.10 or later.

```sh
set -o pipefail
lake --wfail build \
  FixedGridQuantization.ExactReplay \
  GradientSelection.ExactReplay \
  GaugeFloors.ExactReplay
lake env lean --run ReplayTC.lean | python3 -B replay_tc_reference.py
```

The strict axiom check rejects any transitive dependency outside `propext`, `Classical.choice`, and `Quot.sound`. It also checks that every Lean source module in the manuscript is represented in the import graph. [Audit implementation](../ManuscriptAudit.lean)
