module

import DecisionCertificates
meta import ManuscriptAudit

run_cmd ManuscriptAudit.check `DecisionCertificates

#print axioms DecisionCertificates.StrictCutoff.strictCutoff
#print axioms DecisionCertificates.StrictCutoff.cutoffWord
#print axioms DecisionCertificates.Prefix.code_eq_of_strictMargin
#print axioms DecisionCertificates.Prefix.screen_certified
#print axioms DecisionCertificates.Prefix.Certified.fallback_eq_dense
#print axioms DecisionCertificates.Prefix.solve
#print axioms DecisionCertificates.Prefix.Fixtures.shared_cut
#print axioms DecisionCertificates.Prefix.Fixtures.capped_enclosure
#print axioms DecisionCertificates.Prefix.Fixtures.restart_at_cap
#print axioms DecisionCertificates.Prefix.Squared.radius_strictMargin
#print axioms DecisionCertificates.Prefix.Squared.radius_contains
#print axioms DecisionCertificates.Prefix.Squared.strictMargin_iff
#print axioms DecisionCertificates.Prefix.Squared.code_eq
#print axioms DecisionCertificates.Prefix.Squared.gap_eq
#print axioms DecisionCertificates.Prefix.Squared.packed_iff
#print axioms DecisionCertificates.Prefix.Squared.screen_certified
#print axioms DecisionCertificates.Prefix.Squared.boundaries
#print axioms DecisionCertificates.Prefix.Squared.two_columns
#print axioms DecisionCertificates.StrictCutoff.Signs.psi_antitone
#print axioms DecisionCertificates.StrictCutoff.Signs.split_bounds
#print axioms DecisionCertificates.StrictCutoff.Signs.sharp
#print axioms DecisionCertificates.StrictCutoff.Signs.flag_decisions
#print axioms DecisionCertificates.StrictCutoff.Signs.score_identity
#print axioms DecisionCertificates.StrictCutoff.Signs.gradient_decisions
#print axioms DecisionCertificates.StrictCutoff.Signs.three_classes
#print axioms DecisionCertificates.Prefix.Coefficients.cauchy_schwarz
#print axioms DecisionCertificates.Prefix.Coefficients.reader_bound
#print axioms DecisionCertificates.Prefix.Coefficients.reader_passes_iff
#print axioms DecisionCertificates.Prefix.Coefficients.sound
#print axioms DecisionCertificates.Prefix.Coefficients.screen_certified
#print axioms DecisionCertificates.Prefix.Coefficients.objective_gap
#print axioms DecisionCertificates.Prefix.Coefficients.unique_minimum
#print axioms DecisionCertificates.Prefix.Coefficients.affine_of_normal_equations
#print axioms DecisionCertificates.Prefix.Coefficients.valid_of_residual
#print axioms DecisionCertificates.Prefix.Coefficients.packed_example
#print axioms DecisionCertificates.Prefix.Coefficients.normal_energy
#print axioms DecisionCertificates.Prefix.Coefficients.denominator_pos
#print axioms DecisionCertificates.Prefix.Coefficients.normal_solve
#print axioms DecisionCertificates.Prefix.Coefficients.correction_solves
#print axioms DecisionCertificates.Prefix.Coefficients.correction_unique_minimum
#print axioms DecisionCertificates.Prefix.Coefficients.full_eq_affine
#print axioms DecisionCertificates.Prefix.Coefficients.checked_valid
#print axioms DecisionCertificates.Prefix.Coefficients.screen_certified_of_residual
#print axioms DecisionCertificates.Prefix.Coefficients.solved_example
#print axioms DecisionCertificates.Prefix.Coefficients.Table.verify_sound
#print axioms DecisionCertificates.Prefix.Coefficients.verified_screen
#print axioms DecisionCertificates.Prefix.Coefficients.verify_example
#print axioms DecisionCertificates.Prefix.Coefficients.different_matrix

#print axioms DecisionCertificates.StrictCutoff.Inflation.difference
#print axioms DecisionCertificates.StrictCutoff.Inflation.encloses
#print axioms DecisionCertificates.StrictCutoff.Inflation.checked
#print axioms DecisionCertificates.StrictCutoff.Inflation.hull
#print axioms DecisionCertificates.StrictCutoff.Inflation.crossing

#print axioms DecisionCertificates.StrictCutoff.Inflation.checked_gradient
#print axioms DecisionCertificates.StrictCutoff.Overlap.tail_bounds
#print axioms DecisionCertificates.StrictCutoff.Overlap.gradient_identity
#print axioms DecisionCertificates.StrictCutoff.Overlap.mass_identity
#print axioms DecisionCertificates.StrictCutoff.Overlap.read_eq
#print axioms DecisionCertificates.StrictCutoff.Overlap.compact_bounds
#print axioms DecisionCertificates.StrictCutoff.Overlap.gradient_reader
#print axioms DecisionCertificates.StrictCutoff.Overlap.stale_probe
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.key_decomposition
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.key_bound
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.trial_bound
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.moment_append
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.full_eq_moment
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.contains
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.suffix_certified
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.sharp_example
#print axioms DecisionCertificates.Prefix.Coefficients.Moments.moment_example

#print axioms DecisionCertificates.Prefix.Coefficients.Projected.valid_of_key
#print axioms DecisionCertificates.Prefix.Coefficients.Projected.shared_gain
#print axioms DecisionCertificates.Prefix.Coefficients.Projected.table_valid
#print axioms DecisionCertificates.Prefix.Coefficients.Projected.projected_screen
#print axioms DecisionCertificates.Prefix.Coefficients.Projected.boundary

#print axioms DecisionCertificates.Prefix.Coefficients.Split.applied_key_decomposition
#print axioms DecisionCertificates.Prefix.Coefficients.Split.applied_key_bound
#print axioms DecisionCertificates.Prefix.Coefficients.Split.split_trial_bound
#print axioms DecisionCertificates.Prefix.Coefficients.Split.split_valid
#print axioms DecisionCertificates.Prefix.Coefficients.Split.unchecked_tail
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.conversion_bounds
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.checked_of_rounding
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.key_distance_not_residual
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.projected_suffix
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.wrong_prefix
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.ends_and_ties
#print axioms DecisionCertificates.Prefix.Coefficients.Reuse.changed_sign

#print axioms DecisionCertificates.StrictCutoff.Dot.gamma_bound
#print axioms DecisionCertificates.StrictCutoff.Dot.Tree.roundoff
#print axioms DecisionCertificates.StrictCutoff.Dot.Tree.packed
#print axioms DecisionCertificates.StrictCutoff.Dot.tile_depth
#print axioms DecisionCertificates.StrictCutoff.Dot.tile_valid
#print axioms DecisionCertificates.StrictCutoff.Dot.tile_sum
#print axioms DecisionCertificates.StrictCutoff.Dot.tile_error
#print axioms DecisionCertificates.StrictCutoff.Dot.absolute_products
#print axioms DecisionCertificates.StrictCutoff.Dot.logit
#print axioms DecisionCertificates.StrictCutoff.Dot.feature
#print axioms DecisionCertificates.StrictCutoff.Dot.cancellation
#print axioms DecisionCertificates.StrictCutoff.Dot.boundary
#print axioms DecisionCertificates.StrictCutoff.Dot.reduction_error
#print axioms DecisionCertificates.StrictCutoff.Dot.feature_example
#print axioms DecisionCertificates.StrictCutoff.Dot.measured_norm
#print axioms DecisionCertificates.StrictCutoff.Dot.measured_logit
#print axioms DecisionCertificates.StrictCutoff.Dot.packing_example

#print axioms DecisionCertificates.StrictCutoff.Guard.sum_close
#print axioms DecisionCertificates.StrictCutoff.Guard.reduced
#print axioms DecisionCertificates.StrictCutoff.Guard.reduce_close
#print axioms DecisionCertificates.StrictCutoff.Guard.off_sum
#print axioms DecisionCertificates.StrictCutoff.Guard.normalized_close

#print axioms DecisionCertificates.StrictCutoff.Mass.solve
#print axioms DecisionCertificates.StrictCutoff.Mass.logit_bound
#print axioms DecisionCertificates.StrictCutoff.Mass.mass_bound
#print axioms DecisionCertificates.StrictCutoff.Mass.reciprocal_bound
#print axioms DecisionCertificates.StrictCutoff.Mass.square_bound
#print axioms DecisionCertificates.StrictCutoff.Mass.taylor
#print axioms DecisionCertificates.StrictCutoff.Mass.budget_checks
#print axioms DecisionCertificates.StrictCutoff.Mass.endpoint

#print axioms DecisionCertificates.StrictCutoff.Guard.factor_bound
#print axioms DecisionCertificates.StrictCutoff.Guard.gain_bound
#print axioms DecisionCertificates.StrictCutoff.Guard.spare

#print axioms DecisionCertificates.StrictCutoff.Guard.peak_close
#print axioms DecisionCertificates.StrictCutoff.Guard.positive_terms
#print axioms DecisionCertificates.StrictCutoff.Guard.budget

#print axioms DecisionCertificates.StrictCutoff.Guard.shift
#print axioms DecisionCertificates.StrictCutoff.Guard.logit_error
#print axioms DecisionCertificates.StrictCutoff.Guard.feature_error
#print axioms DecisionCertificates.StrictCutoff.Guard.row_bound
#print axioms DecisionCertificates.StrictCutoff.Guard.outward_corners
#print axioms DecisionCertificates.StrictCutoff.Guard.solve

#print axioms DecisionCertificates.Prefix.OneRow.quadratic
#print axioms DecisionCertificates.Prefix.OneRow.build_eq
#print axioms DecisionCertificates.Prefix.OneRow.dot_split
#print axioms DecisionCertificates.Prefix.OneRow.state_advance
#print axioms DecisionCertificates.Prefix.OneRow.run_eq
#print axioms DecisionCertificates.Prefix.OneRow.raw_grid
#print axioms DecisionCertificates.Prefix.OneRow.raw_units
#print axioms DecisionCertificates.Prefix.OneRow.enclosure
#print axioms DecisionCertificates.Prefix.OneRow.sound
#print axioms DecisionCertificates.Prefix.OneRow.solve
#print axioms DecisionCertificates.Prefix.OneRow.run_certified
#print axioms DecisionCertificates.Prefix.OneRow.raw_certified
#print axioms DecisionCertificates.Prefix.OneRow.Fixture.signs
#print axioms DecisionCertificates.Prefix.OneRow.Fixture.equality
#print axioms DecisionCertificates.Prefix.OneRow.Fixture.ties
#print axioms DecisionCertificates.Prefix.OneRow.Fixture.missing_check
#print axioms DecisionCertificates.Prefix.OneRow.Fixture.zero_row

#print axioms DecisionCertificates.StrictCutoff.Mass.Binary64.range
#print axioms DecisionCertificates.StrictCutoff.Mass.Binary64.anchor
#print axioms DecisionCertificates.StrictCutoff.Mass.Binary64.logit_bound
#print axioms DecisionCertificates.StrictCutoff.Mass.Nearest.arithmetic
#print axioms DecisionCertificates.StrictCutoff.Mass.Nearest.mass

#print axioms DecisionCertificates.StrictCutoff.Mass.Fixture.halfway
#print axioms DecisionCertificates.StrictCutoff.Mass.Fixture.span
#print axioms DecisionCertificates.StrictCutoff.Mass.Fixture.local_steps
#print axioms DecisionCertificates.StrictCutoff.Mass.Fixture.replay

#print axioms DecisionCertificates.Prefix.OneRow.Fixture.guard_collision
#print axioms DecisionCertificates.StrictCutoff.Guard.Scaled.tail
#print axioms DecisionCertificates.StrictCutoff.Guard.Witness.demonstrated

#print axioms DecisionCertificates.StrictCutoff.Mean.weighted
#print axioms DecisionCertificates.StrictCutoff.Mean.of_mean
#print axioms DecisionCertificates.StrictCutoff.Mean.equalized
#print axioms DecisionCertificates.StrictCutoff.Mean.grouped
#print axioms DecisionCertificates.StrictCutoff.Mean.cleared
#print axioms DecisionCertificates.StrictCutoff.Mean.solve
#print axioms DecisionCertificates.StrictCutoff.Mean.checked
#print axioms DecisionCertificates.StrictCutoff.Mean.mass_floor
#print axioms DecisionCertificates.StrictCutoff.Mean.convex
#print axioms DecisionCertificates.StrictCutoff.Mean.expectation
#print axioms DecisionCertificates.StrictCutoff.Mean.gain
#print axioms DecisionCertificates.StrictCutoff.Mean.equality

#print axioms DecisionCertificates.StrictCutoff.Linear.null_vector
#print axioms DecisionCertificates.StrictCutoff.Linear.unit_kernel
#print axioms DecisionCertificates.StrictCutoff.Linear.collision
#print axioms DecisionCertificates.StrictCutoff.Linear.bound
#print axioms DecisionCertificates.StrictCutoff.Linear.Reads.fiber
#print axioms DecisionCertificates.StrictCutoff.Linear.solve
#print axioms DecisionCertificates.StrictCutoff.Linear.certified
#print axioms DecisionCertificates.StrictCutoff.Linear.Reads.coordinates
#print axioms DecisionCertificates.StrictCutoff.Linear.sharp

#print axioms DecisionCertificates.StrictCutoff.Template.seven_lt_exp_two
#print axioms DecisionCertificates.StrictCutoff.Template.exp_three_halves
#print axioms DecisionCertificates.StrictCutoff.Template.solve
#print axioms DecisionCertificates.StrictCutoff.Template.candidate_tail
#print axioms DecisionCertificates.StrictCutoff.Template.validation_tail
#print axioms DecisionCertificates.StrictCutoff.Template.of_distances
#print axioms DecisionCertificates.StrictCutoff.Linear.Fixture.opposite
#print axioms DecisionCertificates.StrictCutoff.Linear.Fixture.exactly_two
#print axioms DecisionCertificates.StrictCutoff.Linear.Fixture.sum_collision
#print axioms DecisionCertificates.StrictCutoff.Linear.Fixture.axis_only

#print axioms DecisionCertificates.StrictCutoff.Curve.expand
#print axioms DecisionCertificates.StrictCutoff.Curve.fit
#print axioms DecisionCertificates.StrictCutoff.Curve.own
#print axioms DecisionCertificates.StrictCutoff.Curve.valid_bound
#print axioms DecisionCertificates.StrictCutoff.Curve.other_bound
#print axioms DecisionCertificates.StrictCutoff.Curve.of_fit
#print axioms DecisionCertificates.StrictCutoff.Curve.solve
#print axioms DecisionCertificates.StrictCutoff.Curve.answer
#print axioms DecisionCertificates.StrictCutoff.Curve.checked

#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.variation
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.face
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.original
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.flips
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.necessary

#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.embedAdd
#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.canon
#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.step
#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.layout
#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.edge
#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.exact_two_of_exp

#print axioms DecisionCertificates.StrictCutoff.Curve.Label.of_mass
#print axioms DecisionCertificates.StrictCutoff.Curve.Label.of_bounds
#print axioms DecisionCertificates.StrictCutoff.Curve.Label.of_fit
#print axioms DecisionCertificates.StrictCutoff.Curve.Label.solve
#print axioms DecisionCertificates.StrictCutoff.Curve.Label.answer
#print axioms DecisionCertificates.StrictCutoff.Curve.Label.checked
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.original_at
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.flips_at
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.necessary_at
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.necessary_fixed

#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.selected
#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.other
#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.of_fit
#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.solve
#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.answer
#print axioms DecisionCertificates.StrictCutoff.Curve.Jitter.checked
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.original_near
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.flips_near
#print axioms DecisionCertificates.StrictCutoff.Curve.Panel.necessary_near

#print axioms DecisionCertificates.StrictCutoff.Curve.Pair.exact_two_near

#print axioms DecisionCertificates.Prefix.Contracted.combine_dot
#print axioms DecisionCertificates.Prefix.Contracted.commute
#print axioms DecisionCertificates.Prefix.Contracted.fold
#print axioms DecisionCertificates.Prefix.Contracted.solve
#print axioms DecisionCertificates.Prefix.Contracted.tie
#print axioms DecisionCertificates.Prefix.Contracted.two_pivots
