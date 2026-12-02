# GaugeFloors in Lean

The proof target follows *GaugeFloors for Rotated and Correlated Matrix Quantization* at revision `6e04a9d0ab313ec307bc9a7481a211474a6972f3`. The TeX SHA-256 is `652857e98bb1559eb45b589e069f762b0c1748a104cbb2262a99b7c417166df2`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6e04a9d0ab313ec307bc9a7481a211474a6972f3/drafts/gauge-floors.tex) · [Target](../GaugeFloors.lean)

| Manuscript claim | Lean declarations and hypotheses |
| --- | --- |
| Determinant bounds without prescribed row sums | `determinantChannelFloor` bounds every exact positive square factorization using the average row sum and then the Euclidean operator norm. `operatorNorm_eq_leadingSingularValue` identifies that norm with Mathlib's first singular value. `determinantSpectrumFloorUpper` uses the geometric mean of the remaining singular values for dimensions at least two. [Determinant bound](DeterminantFloor.lean) · [Spectral bound](SpectralFloor.lean) |
| In-range all-maximum attainment | `NestedDeterministic.nested_square_root` constructs actual symmetric square-root factors using the uniform leading vector. `NestedDeterministic.rotated_allMaximum_of_spectral_gap` constructs both outer rotations and a rounded product at the aligned loss whenever the square-root gap is greater than half the dimension. `NestedDeterministic.in_range_allMaximum` proves that gap from the original entry bound and spectral nearness, including ties, for every invertible square target of dimension at least two. [Construction](NestedDeterministic.lean) |
| Two-dimensional outer rotations | `planar_singular_values` equates the two planar spectral coordinates to Mathlib's singular values. `singular_decomposition` specializes the general orthogonal decomposition, including singular matrices. `outerOrbit_iff_spectrum` identifies the outer orbit, and `orbit_spectral_lower_bound` and `spectral_alignment` prove the lower bound and its aligned witness for any code spectrum. [Alignment](Rotations/Alignment.lean) |
| Saturated profile and exact ternary alphabet | `maximum_spectrum_iff_gap` proves the exact all-maximum reachability threshold, including exclusion at equality and every signed copy. `product_alphabet_profile` and `profile_mem_iff` identify the actual ternary factor-product alphabet with the fifteen profiles. [Threshold](Rotations/Saturated.lean) · [Profiles](Rotations/Profiles.lean) |
| Filtered spectral minimum | `filtered_spectral_minimum` identifies both attained minima, including ties through `nearest_retained_aligned`. `Atlas.left_margin` and `Atlas.right_margin` verify the cell margins from exact factor representatives. `in_range_spectral_minimum` uses the full alphabet for every target in the order-two entry cube in the exact-factorization model. [Atlas](Atlas.lean) · [In-range result](Atlas/InRange.lean) |
| Canonical three-dimensional runner-up | `runner3_canonical_iff` gives the exact threshold at the stated representative for offsets at least six. `runner3_canonical_loss` checks its exact squared distance and `runner3_canonical_exclusion_near16` certifies the positive-block obstruction under the stated perturbation. [Witness and obstruction](RunnerUp3.lean) |
| Finite marginal certificates | `Stochastic.fixed_factor_marginal_dual_certifies_minimum` checks a matching law and a dual valid on every adjacent pair of code factors, with saturated coefficients fixed to their forced endpoints. It minimizes over all finite couplings of two fixed factors of any compatible finite matrix shapes. `correlated_ray_exact_minimum` gives the attained correlated optimum on the fixed-axis ray with $0<t<1/2$. `ray_deterministic_exact_minimum` gives the algebraic and nearest-rounding optima on that ray. [Fixed-factor certificate](MarginalDuality/FixedFactor.lean) · [Ray optima](CorrelatedRay.lean) |
| Maximum-product probability | `maximum_product_probability` constructs a finite coupling attaining $\min(1,\sqrt{\gamma})$ at a greatest positive floor. `EndpointCoupling.maximumProbability_upper` bounds every coupling, and `EndpointCoupling.independentMaximumProbability_upper` bounds the probability by $\min(1,\gamma)$ under independence of the two factors. `maximum_product_loss_penalty` gives the corresponding expected loss bound. [Probability and loss](MaximumProbability.lean) |
| Robust fixed-axis separation | `Stochastic.identityProbability_rayBox_upper` gives the identity-event estimate across the box. `Stochastic.rayBox_independent_lower` bounds every independent-factor risk. `Stochastic.rayBox_coupled_upper` constructs a joint law for each target and `Stochastic.rayBox_infimum_gap` gives a uniform gap of at least $277/4096$ between the optimized risks throughout the radius-$1/128$ box. `Stochastic.rayBox_open_region` verifies a nonempty open region of such targets. [Risk comparison](RayBox.lean) · [Marginal repair](RayBox/MarginalRepair.lean) |
| Clipped independent risk | `Stochastic.clippedIndependentLower` proves the stated general lower bound. `Stochastic.clippedIndependentInfimum` gives the exact infimum and strict nonattainment on the stated interval for both factor independence and full coefficient independence. `Stochastic.Nested.attainableRisk` uses the reviewed nested law at $t=7/16$. [Target](Stochastic.lean) |
| Clipping-free independent risk | `Stochastic.independent_noClip_risk_lower` proves mean preservation and the integer variance floor, which `Stochastic.independent_noClip_risk_attained` attains at every in-range fixed target. `Stochastic.rotated_noClip_risk_minimum` gives the attained nuclear norm minus squared Frobenius norm on the full square orthogonal orbit when the leading singular value is at most one. [Fixed axes](Unclipped.lean) · [Outer rotations](Unclipped/Rotated.lean) |
| Singular supplied pairs | `Singular.supplied_spectral_minimum` gives the attained full-alphabet spectral optimum over actual outer orthogonal and invertible inner gauges of the supplied pair whenever its product is singular. `Singular.nearest_profile_realized` includes every nearest tie and the zero-product case. [Singular optimum](Singular.lean) |
| Fixed-target rectangular inner orbits | `rectangular_inner_orbit_iff` uses the common exact product, the image of the first factor, and the kernel of the second. A finite-dimensional inner space suffices, including the singular cases. [Proof](RectangularOrbit.lean) |

`Profile` stores $(\lVert Z\rVert_F^2, |\det Z|)$. The maximum profile $(16,0)$ has singular values $(4,0)$, and profile $(4,0)$ has singular values $(2,0)$.

The planar atlas first minimizes over exact refactorizations. For invertible square targets these agree with the inner gauge orbit. For singular planar targets the separate supplied-factor theorem realizes the spectral optimum in every supplied gauge orbit. The rectangular orbit theorem gives the image and kernel constraints behind that construction. The stochastic loss uses the original real target and distinguishes independent factor matrices from independence of every coefficient.

The general determinant equality classification and the rectangular square-root gap obstruction remain in the manuscript argument. In three dimensions, the checked obstruction and exact loss are for the displayed canonical runner-up block. The manuscript establishes its spectral alignment, the complete census, and the global excess bound. The clipped example with free outer rotations in the final ray comparison also remains in the manuscript. [Three-dimensional census](../../scripts/exact_gf_ternary_spectra_n3.py)

## Reproduce the checks

```sh
lake --wfail build GaugeFloors ManuscriptAudit
lake env lean -DwarningAsError=true CheckGaugeFloorsAxioms.lean
```

The kernel checks that all 6,561 ternary pairs map to the fifteen profiles, including witnesses for every profile. The [rational replay](ExactReplay.lean) checks the nested law at $t=7/16$, including its adjacent support and clipped marginals, and the comparison $91/95<553/576$. A counterexample fixture checks that the same means with invalid support are rejected. The [shared runner](../ReplayTC.lean) and [independent reference](../replay_tc_reference.py) reproduce the comparison.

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
