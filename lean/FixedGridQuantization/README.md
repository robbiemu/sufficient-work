# Fixed-grid contraction quantization in Lean

The proof target follows *Sharp Error and Attainable Products in Fixed-Grid Contraction Quantization* at revision `6e04a9d0ab313ec307bc9a7481a211474a6972f3`. The TeX SHA-256 is `05f183973c5c5f2450d5d3657bd506e9ab2e9baa3569de82800e5a0c90762d80`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6e04a9d0ab313ec307bc9a7481a211474a6972f3/drafts/fixed-grid-contraction-quantization.tex) · [Target](../FixedGridQuantization.lean)

| Manuscript claim | Lean declarations and hypotheses |
| --- | --- |
| Scalar sumset attainment | `Scalar.scalar_sumset_attainment` quantifies over positive inner width, two finite real codebooks each containing zero and a nonzero point, all input row and column vectors, and arbitrary nearest-point tie rules. The minimum uses actual invertible real matrices. [Proof](Scalar/Attainment.lean) |
| Uniform grids and signed copies | `Scalar.signed_uniform_grids` proves the largest consecutive gap and the optimized in-range and saturated worst errors for positive grid steps and integer half-widths at least one. `Scalar.signed_copies` and `Scalar.scaled_copies` give the Frobenius formula with odd or scale-compatible quantization. [Uniform grids](Scalar/Uniform.lean) · [Copies](Scalar/Copies.lean) |
| Positive diagonal changes | `Scalar.unit_ternary_diagonal` and `Scalar.unit_ternary_diagonal_minimum` identify the full reachable integer interval and its exact attained loss with ties rounded to zero. [Proof](Scalar/Diagonal.lean) |
| Exact square factor orbit and endpoint thresholds | `attainable_iff_gauge` requires an invertible square target. `endpointProduct_iff` uses strictly open positive endpoint thresholds. `allMaximum_iff_channelFloor` normalizes the channel signs for the positive saturated ternary symbol. [Orbit](Ternary.lean) · [Thresholds](Channels.lean) |
| Positive rank-one decompositions and fixed-axis box | `Coupled.positive_rankOne_decompositions` gives the greatest channel floor for two positive matrices of rank one. `Coupled.allMaximum_iff_gamma` and `Coupled.fixed_endpoint_thresholds` carry that floor to the stated endpoint rules. `Coupled.four_dimensional_box` gives the algebraic and attained minima in the full box, and `Coupled.seed_gap` checks the rational seed. [Target](Coupled.lean) |
| Equal right Grams, adjacent-code obstruction, and saturated ray | `Coupled.gram_matched_geometry` and `Coupled.gram_matched_losses` check the Gram identity and the different attainable errors. `Coupled.adjacent_entrywise_unique` and `Coupled.adjacent_distortion` give the unique entrywise optimum, its exclusion, and the exact attained loss on the adjacent-code family. `Coupled.saturated_ray` checks all branches of the symmetric ray, including the threshold equalities. [Target](Coupled.lean) |
| Constant row sums in arbitrary dimension | `constantRows_channel_bound` applies to every positive real factorization of a constant-row-sum target in dimension at least two. `symmetric_exact_floor` proves the attained sharp value for the positive symmetric two-level family. [Bound](Determinant/ConstantRows.lean) · [Attainment](Determinant/Symmetric.lean) |
| Depressed diagonals | `Depressed.exact_floor` and `Depressed.ternary_iff` verify the exact maximum channel floor and strict reachability threshold throughout the positive depressed-diagonal family. The normalization keeps the actual real factor product and the witness realizes the floor. [Threshold](Depressed/Threshold.lean) · [Witness](Depressed/Witness.lean) |
| Ternary alphabet inequality | `ternary_rankOne_alphabet_inequality` applies to a single channel, and `ternary_product_alphabet_inequality` applies to every product in the square ternary alphabet. `Depressed.inRangeFamily_unreachable` and `Depressed.inRangeFamily_gap` give the explicit in-range family and its $7n/150$ gap. [Proof](AlphabetInequality.lean) |
| Near-threshold exact losses | `Depressed.localTarget_alphabet_isLeast` and `Depressed.localTarget_attainable_isLeast` give both exact losses at $K_\epsilon$ in every dimension at least three. `Depressed.localTarget_strict_cells` realizes each row or column drop in strict cells. `Depressed.localTarget_runner_lower` compares the witness with every alphabet alternative to the excluded maximum. [Point optimum](Depressed/LocalMinimum.lean) · [Cells](Depressed/LocalCells.lean) |

The open-neighborhood extension and the rational Gram-matched family in higher dimensions remain covered by the manuscript arguments.

The common matrix model uses deterministic ternary rounding, unbounded endpoint cells, and ties at magnitude one half assigned to zero. The arithmetic loss is measured against the unrounded product.

## Reproduce the checks

From the Lake project root, build and audit the manuscript.

```sh
lake --wfail build FixedGridQuantization ManuscriptAudit
lake env lean -DwarningAsError=true CheckFixedGridQuantizationAxioms.lean
```

The [exact replay](ExactReplay.lean) checks all 6,561 factor pairs and 313 distinct products in two dimensions. It also evaluates the algebraic squared loss $197/200$ and the explicit witness loss $217/200$ at the rational seed. The [shared runner](../ReplayTC.lean) and [independent reference](../replay_tc_reference.py) reproduce the comparison together with the other manuscripts.

Run the joint executable replay from the Lake project root with Python 3.10 or later.

```sh
set -o pipefail
lake env lean --run ReplayTC.lean | python3 -B replay_tc_reference.py
```

The strict axiom check rejects any transitive dependency outside `propext`, `Classical.choice`, and `Quot.sound`. It also checks that every Lean source module in the manuscript is represented in the import graph. [Audit implementation](../ManuscriptAudit.lean)
