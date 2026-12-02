# GaugeFloors in Lean

The proof target follows *GaugeFloors for Rotated and Correlated Matrix Quantization* at revision `6e04a9d0ab313ec307bc9a7481a211474a6972f3`. The TeX SHA-256 is `652857e98bb1559eb45b589e069f762b0c1748a104cbb2262a99b7c417166df2`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6e04a9d0ab313ec307bc9a7481a211474a6972f3/drafts/gauge-floors.tex) · [Target](../GaugeFloors.lean)

| Manuscript claim | Lean declarations and hypotheses |
| --- | --- |
| Determinant bounds without prescribed row sums | `determinantChannelFloor` bounds every exact positive square factorization using the average row sum and then the Euclidean operator norm. `operatorNorm_eq_leadingSingularValue` identifies that norm with Mathlib's first singular value. `determinantSpectrumFloorUpper` uses the geometric mean of the remaining singular values for dimensions at least two. [Determinant bound](DeterminantFloor.lean) · [Spectral bound](SpectralFloor.lean) |
| In-range all-maximum attainment | `NestedDeterministic.nested_square_root` constructs actual symmetric square-root factors using the uniform leading vector. `NestedDeterministic.rotated_allMaximum_of_spectral_gap` constructs both outer rotations and a rounded product at the aligned loss whenever the square-root gap is greater than half the dimension. `NestedDeterministic.in_range_allMaximum` proves that gap from the original entry bound and spectral nearness, including ties, for every invertible square target of dimension at least two. [Construction](NestedDeterministic.lean) |
| Two-dimensional outer rotations | `singular_decomposition` gives an explicit orthogonal decomposition for every real order-two matrix. `outerOrbit_iff_spectrum` identifies the allowed outer orbit. `orbit_spectral_lower_bound` and `spectral_alignment` prove the lower bound and its aligned witness at any given code spectrum. [Target](Rotations.lean) |
| Saturated profile and exact ternary alphabet | `maximum_spectrum_iff_gap` proves the exact all-maximum reachability threshold, including exclusion at equality and every signed copy. `product_alphabet_profile` and `profile_mem_iff` identify the actual ternary factor-product alphabet with the fifteen profiles. [Threshold](Rotations/Saturated.lean) · [Profiles](Rotations/Profiles.lean) |
| Filtered spectral minimum | `filtered_spectral_minimum` identifies both attained minima. `nearest_retained_aligned` includes each tied nearest profile. `Atlas.left_margin` and `Atlas.right_margin` verify the manuscript's cell margins using the exact factor representatives and rational radical bounds. [Atlas](Atlas.lean) · [Right-factor inequalities](Atlas/Rounding.lean) |
| Canonical three-dimensional runner-up | `runner3_canonical_iff` gives the exact threshold at the stated representative for offsets at least six. `runner3_canonical_loss` checks its exact squared distance and `runner3_canonical_exclusion_near16` certifies the positive-block obstruction under the stated perturbation. [Witness and obstruction](RunnerUp3.lean) |
| Finite marginal certificates | `marginal_dual_certifies_minimum` checks a matching law and dual bound on the same atoms, which encode code-factor pairs. `correlated_ray_exact_minimum` proves the attained correlated optimum for the fixed-axis ray with $0<t<1/2$. `ray_deterministic_exact_minimum` verifies the algebraic and nearest-rounding optima on that ray. [Dual certificates](MarginalDuality.lean) · [Ray optima](CorrelatedRay.lean) |
| Maximum-product probability | `maximum_product_probability` constructs a finite coupling attaining $\min(1,\sqrt{\gamma})$ at a greatest positive floor. `EndpointCoupling.maximumProbability_upper` bounds every coupling, and `EndpointCoupling.independentMaximumProbability_upper` gives $\min(1,\gamma)$ under independence of the two factors. `maximum_product_loss_penalty` gives the corresponding expected loss bound. [Probability and loss](MaximumProbability.lean) |
| Robust fixed-axis separation | `Stochastic.identityProbability_rayBox_upper` proves the identity-event estimate throughout the stated entrywise box. `Stochastic.identityProbability_ray_attained` attains the sharp probability on the central ray, and `Stochastic.ray_independent_separation` gives the risk bound even with arbitrary dependence among each factor's entries. [Proof](RaySeparation.lean) |
| Clipped independent risk | `Stochastic.clippedIndependentLower` proves the stated general lower bound. `Stochastic.clippedIndependentInfimum` gives the exact infimum and strict nonattainment on the stated interval for both factor independence and full coefficient independence. `Stochastic.Nested.attainableRisk` uses the reviewed nested law at $t=7/16$. [Target](Stochastic.lean) |
| Clipping-free independent risk | `Stochastic.independent_noClip_risk_lower` proves mean preservation and the integer variance floor, which `Stochastic.independent_noClip_risk_attained` attains at every in-range fixed target. `Stochastic.rotated_noClip_risk_minimum` gives the attained nuclear norm minus squared Frobenius norm on the full square orthogonal orbit when the leading singular value is at most one. [Fixed axes](Unclipped.lean) · [Outer rotations](Unclipped/Rotated.lean) |
| Fixed-target rectangular inner orbits | `rectangular_inner_orbit_iff` uses the common exact product, the image of the first factor, and the kernel of the second. A finite-dimensional inner space suffices, including the singular cases. [Proof](RectangularOrbit.lean) |

The deterministic theorems quantify over exact refactorizations. For invertible square targets these agree with the inner gauge orbit. The rectangular orbit theorem describes the extra image and kernel constraints for a supplied singular factorization. The stochastic loss uses the original real target and distinguishes independent factor matrices from independence of every coefficient.

The general determinant equality classification and the rectangular square-root gap obstruction remain in the manuscript argument. In three dimensions, the checked obstruction is for the canonical runner-up block. The complete spectral census and the global excess bound use the manuscript proof and the archived exact census. [Three-dimensional census](../../scripts/exact_gf_ternary_spectra_n3.py)

## Reproduce the checks

```sh
lake --wfail build GaugeFloors ManuscriptAudit
lake env lean -DwarningAsError=true CheckGaugeFloorsAxioms.lean
```

The kernel checks that all 6,561 ternary pairs map to the fifteen profiles, including witnesses for every profile. The [rational replay](ExactReplay.lean) checks the nested law at $t=7/16$, its clipping marginals, and the strict comparison between $91/95$ and $553/576$. The [shared runner](../ReplayTC.lean) and [independent reference](../replay_tc_reference.py) reproduce the comparison.

Run the joint executable replay from the Lake project root with Python 3.10 or later.

```sh
set -o pipefail
lake env lean --run ReplayTC.lean | python3 -B replay_tc_reference.py
```

The strict axiom check rejects any transitive dependency outside `propext`, `Classical.choice`, and `Quot.sound`. It also checks that every Lean source module in the manuscript is represented in the import graph. [Audit implementation](../ManuscriptAudit.lean)
