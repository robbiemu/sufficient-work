# Gradient selection and update alignment in Lean

The proof target follows *Certifying Gradient Top-k and Update Alignment from Partial Observations* at revision `6e04a9d0ab313ec307bc9a7481a211474a6972f3`. The TeX SHA-256 is `d3b0686e465c11f873a30564e1c6bb2ca8cb3471d408f8b6f76ee12080fa7abe`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6e04a9d0ab313ec307bc9a7481a211474a6972f3/drafts/certifying-gradient-selection.tex) · [Target](../GradientSelection.lean)

| Manuscript claim | Lean declarations and hypotheses |
| --- | --- |
| Separate cohort Grams and subspace information | `sharpCohortGap` starts from feasible Gram realizations and permits every pair of compatible panels. `strictCohortCutoff_iff` uses strict separation across the cutoff, and the tie-aware version checks the relevant weak or strict lower endpoint. `sharpProjectedCohortDot` fixes the observed projection and keeps every validation projection under the witnessing isometry. [Proofs](Cohort.lean) |
| Sharp norm information and exact queries | `directional_norm_range_nonzero` and `directional_norm_range_zero` characterize every squared norm after a directional observation. `normQueriesCertify_iff_required_subset` and `minimumNormQueries` use independent positive norm floors and smaller-ID ties. [Norms](DirectionalNorm.lean) · [Queries](NormQueries.lean) |
| Joint score envelopes | `sharpJointEnvelope`, `sharpUnboundedJointEnvelope`, and `sharpZeroHeadEnvelope` give attained finite-cap endpoints, the unbounded supremum, and the zero-visible-vector endpoints when a nonzero residual is permitted. [Finite caps](JointEnvelope.lean) · [Other cases](JointEnvelope/Unbounded.lean) |
| Sharp pairwise cosine gap | `Pairwise.sharp_pairwise_cosine_gap` keeps distinct isometric embeddings, separate positive normalizers, and an arbitrary specified set of latent Gram entries. One common orthogonal map witnesses each endpoint and preserves the observations. `Pairwise.angularSupport_max_on_interval` verifies the exact clamp for an interval of feasible latent cosines. `Pairwise.opposite_embedding_regression` checks the shared-image case with opposite pullbacks. [Pairwise proof](Pairwise.lean) · [Regression](Pairwise/SharedEmbedding.lean) |
| Sparse raw-dot observations on a forest | `Forest.cap_boundary_iff` proves the strict and weak cap tests for a nonnegative margin, dimension at least three, and arbitrary specified sets of allowed measured dots on a finite forest. `Forest.exists_boundary_witness` realizes the boundary in an actual affine panel. `Forest.path_endpoint_interval` proves the spherical angle recurrence for prescribed edge intervals. [Proof](Forest.lean) |
| Independent caps | `Centered.actual_cap_dot_minimum` computes and attains the dot minimum in an actual finite panel with a nonzero unread space. `Centered.actual_cap_cosine_bound` proves the positive cosine certificate from the same minimum and the squared half-difference cap. [Dot](Centered/Caps.lean) · [Cosine](Centered/CapCosine.lean) |
| Selection-conditioned Gram certificate | `Conditioned.exists_gram_iff` realizes exactly the positive semidefinite matrices under the residual rank budget. `Conditioned.certificate_iff_actual` preserves the signed score and ID comparisons. `Conditioned.conditionedDotInfimum` identifies the actual infimum. `Conditioned.closedProgramInfimum` uses the large-dimension threshold and an actual feasible witness for the closure step. `Conditioned.positive_cosine_perspective_optimum` attains the normalized semidefinite maximum and proves that its reciprocal is the actual winning-set cosine infimum under positivity. [Gram certificate](Conditioned.lean) · [Perspective optimum](Conditioned/Perspective/Optimum.lean) |
| Independent annuli and the three-aggregate optimum | `Centered.sum_annuli_iff` gives the full set of aggregate vectors in dimension at least two. `Centered.actual_annular_dot_minimum` gives the attained clipped dot formula. `Centered.actualCenteredCosineMinimum` constructs an admissible row panel that minimizes the positive cosine over the three-aggregate Grams and has aggregate rank at most two. `Centered.actual_annular_cosine_perspective_optimum` proves that this value is the reciprocal of the attained perspective SDP maximum with both lower and upper diagonal bounds. [Annular dot](Centered/AnnularPanel.lean) · [Cosine](Centered.lean) · [Perspective optimum](Centered/AnnularPerspective.lean) |
| Network example | `Witness.Network.gradient_represents_derivative` verifies the class-zero cross-entropy gradient along arbitrary simultaneous parameter perturbations. `Witness.Network.network_rank_reversal` fixes the $2k+2$ distinct inputs, gives the actual top-$k$ sets for both dot and signed cosine scores, and verifies the matched gradient, Jacobian, and weight-spectrum observations across the two checkpoints. [Bundled network witness](Witness/Network/Reversal.lean) · [Gradient and observations](Witness/Network.lean) · [Jacobians](Witness/Network/Jacobians.lean) |
| Centered network population alignment | `Witness.Network.centered_population_formula` computes the independent uniform-without-replacement population statistic of the two selected groups. `Witness.Network.centered_population_separation` proves alignment above $0.99$ in the first checkpoint and below $-0.99$ in the second for every positive batch size up to $k$. [Population formula and bounds](Witness/Network/Population.lean) |

The raw-dot cap theorem works on the full forest. The separate angle recurrence starts from a supplied path and angle intervals. The signed Minkowski-sum formula on a line with positive lower radii and the chordal optimization procedures remain in the manuscript argument.

The norm-query theorem certifies the needed set and its minimum cardinality in the paper's information model. The archived scripts supply the implementation and timing of the interval search and the measured checkpoint results. The Lean statements concern exact real scores and bounds. [Norm queries](NormQueries.lean) · [Exact observation replay](../../scripts/exact_tc_gradient_observations.py)

## Reproduce the checks

```sh
lake --wfail build GradientSelection ManuscriptAudit
lake env lean -DwarningAsError=true CheckGradientSelectionAxioms.lean
```

The [integer replay](ExactReplay.lean) checks the signed gap numerators $-2$ and $6$ and both rows' squared normalizers at both orientations. Each squared normalizer is $10$. The [real correspondence](ReplayBridge.lean) realizes these rows with opposite embeddings and derives the cosine gaps $-2/\sqrt{10}$ and $6/\sqrt{10}$. The [shared runner](../ReplayTC.lean) and [independent reference](../replay_tc_reference.py) reproduce the comparison.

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
