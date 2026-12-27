# When two products share a quantized factor

For supplied products $C_1=AB_1$ and $C_2=AB_2$ of Euclidean operator norm at most one, both individual minima can be attained together exactly when $C_1C_1^\top$ and $C_2C_2^\top$ commute. Each minimum is the sum of the product’s singular values less its squared Frobenius norm. The Lean proof constructs one invertible inner gauge at the supplied width, one common output basis, two private input bases and one joint rounding law. [Manuscript](../../drafts/when-two-products-share-a-quantized-factor.tex) · [PDF](../../drafts/when-two-products-share-a-quantized-factor.pdf) · [Main theorem](Attainment.lean)

## Model

`Policy A B D` stores the supplied factor equations. The columns of the Lean matrices $P,Q_i$ are basis vectors in the original coordinates. The paper's $L,R_i$ are $P^\top,Q_i^\top$. The decoder uses the same integer weight draw in both products. All three real centers satisfy the range bound, each scalar follows its adjacent ternary law, and both products have the required means. The conditional code law is a normalized, nonnegative finite mass function. A finite ternary array has finitely many possible codes even when an implementation obtains its randomness from a continuous source. [Policy](Policy.lean) · [Finite-law and rounding definitions](../GaugeFloors/Stochastic/Law.lean)

The loss sums squared errors in rotated coordinates. `matrixLoss_decode` proves equality with the error after reversing the rotations. `nuclearNorm` sums Mathlib's ordered singular values over the input dimension, including any zeros. `contraction_iff_opNorm` identifies the squared-length condition with an operator norm bound of one on the corresponding continuous Euclidean linear map. [Decoder loss](Floors.lean) · [Dual pairing](Dual.lean) · [Singular values](Nuclear.lean)

The [field proof](Fields.lean) derives the paper's two scalar probabilities from adjacency and the mean. `Fields.exact_on_positive_mass` handles deterministic endpoints. The packet contains a pair of Booleans per entry across the three matrices, including any deterministic or unused entry. `Fields.products_encode` checks both decoded products using the same weight. `packet_card` and `mode_packet_card` give exactly $2k(m+n_1+n_2)$ bits of fixed fields and one more bit to distinguish two supplied designs. This prices the stated format. It does not minimize message length or price a real change of coordinates.

[`pairing_singular`](Nuclear.lean) identifies the squared Frobenius norm with the sum of squared singular values. [`nuclearFloor_formula`](Floors.lean) gives the paper's sum of $\sigma(1-\sigma)$, including zero singular values.

## Theorem 1 and Lemmas 2–3

Each declaration below belongs to the `SharedAxes` namespace.

| Manuscript step | Lean declarations and source |
|---|---|
| Integer products of the prescribed mean give the entrywise variance bound under any joint coupling. | `entryFloor_le_coupledRisk` reuses the scalar integer variance inequality. [Rounding](Rounding.lean) · [Scalar proof](../GaugeFloors/Unclipped/MeanVariance.lean) |
| Equality requires the support to meet each row and column at most once. That support also certifies equality. | `matching_of_pairing_eq`, `nuclearNorm_isGreatest` and `entrySum_eq_nuclear_iff` give both directions using an actual dual contraction. [Matching](Matching.lean) · [Nuclear norm](Nuclear.lean) |
| Common output axes and private right axes put both targets on matchings exactly at commutation. | `common_diagonal_iff_commuting_grams`, `align_orthogonal_rows` and `matching_axes_iff_commuting_grams`. [Joint eigenspaces](Bases.lean) · [Private bases](PrivateAxes.lean) |
| The common axes can make the range of the supplied $A$ coordinate. Each active coordinate lifts through the rotated $A$. | `common_image_axes` includes the orthogonal range projector in the joint eigenbasis. `lift_to_selector` applies the existing rectangular orbit theorem to obtain the change of basis. [Range projector](ImageAxes.lean) · [Inner gauge](SelectorLift.lean) · [Rectangular orbit theorem](../GaugeFloors/RectangularOrbit.lean) |
| One finite multiplier brings both sets of kernel coefficients into range. | `scale_kernel_rows` uses one plus the sums of absolute entries of both input matrices before scaling. The active rows are already target rows. [Kernel scaling](KernelScale.lean) |
| A rectangular partial identity attains both entrywise bounds with the original supplied factors. | `shared_selector_attains` constructs one joint law on both full input arrays. `realize_entry_floors` supplies the actual policy and proves each loss. [`lift_coordinate_image`](Coordinate.lean) takes the coordinate-subspace hypothesis in the lemma and constructs the preimages internally. [Joint law](Rounding.lean) · [Supplied-factor realization](Realization.lean) |
| Each separate minimum is attained. Simultaneous attainment is equivalent to commutation. A second-task budget is feasible from the second floor onwards, and the first floor is optimal throughout that range for commuting Grams. | `individual_minima`, `simultaneous_floors_iff`, `budget_feasible_iff` and `commuting_budget_minimum`. [Floor identities](Floors.lean) · [Attainment and budgets](Attainment.lean) |
| A common random mode selecting the axes preserves the floor criterion under conditional product unbiasedness. | `finite_mixture_floors_iff` handles a finite public mode. `conditional_mixture_floors_iff` handles any probability law over modes with integrable conditional losses. Almost every mode attains both floors when their averages do. [Finite modes](FiniteModes.lean) · [General probability laws](ConditionalModes.lean) |

## Theorem 4. Price of noncommutation

The operator norm is that of the Euclidean map. The spectral width subtracts the smallest eigenvalue of the output Gram over **all** output coordinates from the square of that norm. Its definition assumes a positive output dimension, as does the paper. [Norm](Gap/Operator.lean) · [Full spectrum](Gap/Width.lean)

| Step | Declaration and source in `SharedAxes.Gap` |
| --- | --- |
| Bound the nuclear cost of deleting the diagonal of a rank-one outer product. Weighted Cauchy–Schwarz bounds the one possible positive eigenvalue by the squared absolute sum divided by four. | [`half_bound`](Gap/Length.lean), [`one_positive`](Gap/Single.lean), [`three_bounds`, `column_estimate`](Gap/OffDiagonal.lean) |
| Apply this to all columns. Subtract the spectral midpoint from each Gram in the commutator. | [`off_excess`](Gap/Excess.lean), [`centered_gram`](Gap/Width.lean), [`commutator`](Gap/Commutator.lean) |
| Bound the operator norm of a skew matrix by its Frobenius norm divided by $\sqrt{2}$. Use the attained nuclear dual for the second inequality. | [`skew_nuclear`](Gap/Skew.lean) and [nuclear identities](Geometry/Nuclear.lean) |
| Apply both inequalities to actual policies, integrate over modes, and solve for a lower bound at a second-task budget. | [`fixed_price`, `conditional_price`, `fixed_at_budget` and `conditional_at_budget`](Gap/Price.lean) |
| Neither universal constant can be raised. | [`sharp_constants`](Gap.lean) proves both greatest-element statements using [one pair of unit lines](Gap/Sharp.lean). |

## Theorem 5. The second floor

[`Endpoint.proj`](Endpoint/Projectors.lean) indexes the eigenspaces of the second output Gram by its distinct eigenvalues, including zero when present. [Coordinate blocks](Endpoint/Blocks.lean) split the first entrywise sum once the second product reaches its floor. [`block_bound` and `block_eq_iff`](Endpoint/Private.lean) identify equality with a matching in every block using the same private basis.

Sufficiency requires one output basis respecting the supplied image. [`compatible_output`](Endpoint/Alignment.lean) diagonalizes the range projector, the second Gram and the [rays](Endpoint/Rays.lean) of the projected first columns at the same time. [`private_basis_iff`](Endpoint/Equality.lean) realizes both costs. When the private Grams fail to commute, [compactness](Endpoint/Gap.lean) gives a uniform positive excess over the block sum. [`conditional_lower`, `conditional_gap` and `conditional_iff`](Endpoint.lean) apply these statements almost everywhere in a mixture.

## Theorem 6. Every budget in a plane

[`Plane.all_budgets` and `plane_tradeoff`](Plane.lean) start from the supplied contractions and the dimension of the joint output range. Commutation gives the common minimum at every feasible budget. When the Grams fail to commute, the proof constructs the frame, both ordered spectra and a strictly positive angle. The two functions are the explicit `d` in the paper. [`of_coordinates`](Plane.lean) also works with any choice of those frames.

| Step | Declaration and source in `SharedAxes.Plane` |
| --- | --- |
| Extract the joint plane. Ranks zero and one imply commutation. A repeated eigenvalue on the plane would also imply commutation. | [`frame`, `commute_low` and `strict_spectra`](Plane/Joint.lean), [`spectrum`](Plane/Spectrum.lean), [isometries](Plane/Spectrum/Isometry.lean) |
| Restrict to two output coordinates for both products at once. Extend plane axes back through the range of the weight. | [Three-row reflection](Plane/Compression/Reflection.lean), [`compress_columns`](Plane/Compression.lean) and [`extend_axes`](Plane/Extend.lean) |
| After compression in private coordinates, bound the dot product and area of two rows. Attain the bound by aligning the longer row and the orthogonal residual, including when the residual vanishes. | [`Private.planar_bound`](Plane/Private/Planar.lean), [`Private.align`](Plane/Private/Alignment.lean), [`private_minimum`](Plane/Private.lean), [`oriented_minimum`](Plane/Oriented.lean) |
| Use distance between pairs of perpendicular axes with either ordering. Control the derivative at all singular ratios including rank one. | [`gap_triangle`, `gap_split`](Plane/Angles.lean), [costs](Plane/Cost/Definitions.lean), [derivative](Plane/Cost/Derivative.lean), [`d_increasing` and `d_concave`](Plane/Cost.lean) |
| Identify the eigenvectors and angle in the ambient output space. Compare every policy and lift every split. | [`eigen_frame`, `leading_angle`, `compress_policy` and `extend_policy`](Plane/Embedding.lean) · [`fixed_frontier`](Plane/Fixed.lean) |
| A deterministic interior point lies strictly above the segment. Any conditional mixture obeys its supporting inequality. Two fixed endpoint designs, selected by one Boolean, suffice at every parameter. | [`strict_chord` and `chord_bound`](Plane/Chord.lean) · [`conditional_chord`, `two_modes` and `mixed_frontier`](Plane/Mixture.lean) |

The [frontier theorem](Plane/Frontier.lean) uses a relation on the two attainable losses. `Frontier.efficient_iff` characterizes its whole efficient boundary. `feasible_iff` handles infeasibility. `interior` gives a unique split and an attained minimum at an inclusive ceiling. `saturated` gives the first floor for every larger ceiling. These apply to both [fixed policies](Plane/Fixed.lean) and [mixtures](Plane/Mixture.lean). The mixture parameter is a probability. It is constant across a draw and budgets apply to the average.

## Exact replay

The three-coordinate example uses $A=I_3$, $C_1=(1,0,-1)^\top/4$ and $C_2=\operatorname{diag}(1,1/2,1/4)$. The first Gram has entry $-1/16$ in row 1, column 3. Multiplying on the right by the second Gram scales that entry by $1/16$, while multiplying on the left scales it by $1$. Their difference is $15/256$. The replay compares all nine rational commutator coefficients with the hand-computed matrix. A separate real theorem uses the nonzero coefficient to rule out simultaneous floor attainment. The width-zero fixture proves existence of a policy with two exact zero losses. [Replay cases](Replay.lean)

[`Endpoint.three_individual` and `three_minimum`](Endpoint/Example.lean) prove the individual first floor is $\sqrt{2}/4-1/8$ and the constrained minimum is $3/8$. The scalar [complementary draws](Boundary.lean) have the correct marginal laws, fail the required product mean, and give $1/16$ in place of the $3/16$ floor. In the opening figure [`Plane.Example.equal_errors`](Plane/Example.lean) gives the two equal-error optima at $\cos(\pi/8)+\sin(\pi/8)-1$ and $(\sqrt{2}-1)/2$. [`Fields.opening_packet_cards`](Fields.lean) checks their 16 and 17 bits.

From the checkout's `lean` directory, run the pinned Lean and Mathlib v4.36.0 build and the module audit.

```sh
lake -f tc-manuscripts.toml --wfail build SharedAxes ManuscriptAudit
lake -f tc-manuscripts.toml env lean -DwarningAsError=true CheckSharedAxesAxioms.lean
```

The audit loads every source module, checks transitive axiom dependencies, prints those of the cited declarations, and evaluates the rational matrix. The local check reported 622 declarations in 68 source modules and only `propext`, `Classical.choice` and `Quot.sound`. The matrix printed as `[[0, 0, 15 / 256], [0, 0, 0], [-15 / 256, 0, 0]]`. The matrix equality itself is a kernel-checked theorem. [Audit command](../CheckSharedAxesAxioms.lean)

## Evidence and scope

The local research archive accompanies base `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. Its saved research note states the model and Theorem 1 in sections 1 and 2 and has SHA-256 `d87848f5b83b4bafe59c1b5abbf2b1ca117ce1d1efe5bedc54077f92c798eba8`. The foundational note has SHA-256 `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f`. The existing internal proof audit identifies that note by its digest. [Source manuscript](../../artifacts/tc-followup/papers/shared.md) · [Foundational note](../../artifacts/tc-overnight/shared/theory/nuclear-axes.md) · [Earlier proof audit](../../artifacts/tc-followup/reviews/stability/review.md)

The further models in the discussion have their own written or computational evidence. The checks here do not establish the all-width dependence results, the charged covering theorem, the extension beyond a plane or a trained-weight speedup. [GF1](../../records/8b7b8fb5-a9b5-46a6-b0b1-938dbf3b70b6.md) concerns simultaneous optimality under the stated law and free real axes. [GaugeFloors](../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) retains its broader criterion.
