import KVReads.Li
import KVReads.Li.Example

/-! Check the statements cited by the paper and the guide in paper order. -/

-- The two theorems and the growing-cache family
#print axioms KVReads.Li.joint_retrieval
#print axioms KVReads.Li.supplied_growth
#print axioms KVReads.Li.paid_start
#print axioms KVReads.Li.paid_growth
#print axioms KVReads.Li.Certified.polynomial
#print axioms KVReads.Li.OneLevel.accuracy
#print axioms KVReads.Li.OneLevel.five_percent

-- Charging the writer and recovering original maxima
#print axioms KVReads.Li.publish
#print axioms KVReads.Li.storedSlot_eq
#print axioms KVReads.Li.writer_paid
#print axioms KVReads.Li.expectedConstruction_eq
#print axioms KVReads.Li.live_publication_le
#print axioms KVReads.Li.Placement.address
#print axioms KVReads.Li.original
#print axioms KVReads.Li.Index.tagged_strict
#print axioms KVReads.Li.Index.recovered
#print axioms KVReads.Li.Index.checked_read
#print axioms KVReads.Li.Index.paid_maximum
#print axioms KVReads.Li.purchased

-- Directed exponentials and the pre-mark choice
#print axioms KVReads.Li.Weight.enclosure
#print axioms KVReads.Li.Weight.polynomial_fee
#print axioms KVReads.Li.Maxima.sound
#print axioms KVReads.Li.Sound.mass_lower
#print axioms KVReads.Li.Sound.mass_upper
#print axioms KVReads.Li.Sound.paid_range
#print axioms KVReads.Li.Grid.budget
#print axioms KVReads.Li.Grid.valid_boxes
#print axioms KVReads.Li.prepare
#print axioms KVReads.Li.ready
#print axioms KVReads.Li.Ready.requested
#print axioms KVReads.Li.Ready.paid
#print axioms KVReads.Li.Grid.cap_antitone
#print axioms KVReads.Li.Sound.raised_example
#print axioms KVReads.Li.raised_of_large
#print axioms KVReads.Li.Supplied.raised_budget
#print axioms KVReads.Li.Supplied.raised_cost

-- Finite prefixes, shared marks and retries
#print axioms KVReads.Li.fair_prefixes
#print axioms KVReads.Li.complete_preserving
#print axioms KVReads.Li.Marks.gaps_rows
#print axioms KVReads.Li.Marks.bad_mass
#print axioms KVReads.Li.Marks.paid_run
#print axioms KVReads.Li.Marks.run_preimage
#print axioms KVReads.Li.Marks.run_local
#print axioms KVReads.Li.Marks.attempt_empty
#print axioms KVReads.Li.Marks.expected_count
#print axioms KVReads.Li.retrieval

-- Exact lists, skipped rows and the addresses still needed
#print axioms KVReads.Li.query
#print axioms KVReads.Li.ExactLists.zero_missed
#print axioms KVReads.Li.ExactLists.replies
#print axioms KVReads.Li.ExactLists.all_hit
#print axioms KVReads.Li.Matched.exact
#print axioms KVReads.Li.rescore_eq
#print axioms KVReads.Li.afterSearch_eq
#print axioms KVReads.Li.access
#print axioms KVReads.Li.Completed.zero_missed
#print axioms KVReads.Li.Completed.no_tests
#print axioms KVReads.Li.Certified.skips
#print axioms KVReads.Li.observed_skip
#print axioms KVReads.Li.empty_probability
#print axioms KVReads.Li.observed_keys
#print axioms KVReads.Li.observed_values
#print axioms KVReads.Li.inactive_iff
#print axioms KVReads.Li.Completed.inactive
#print axioms KVReads.Li.Certified.blocks
#print axioms KVReads.Li.OneLevel.blocks

-- Pricing the executed query
#print axioms KVReads.Li.Cost.work
#print axioms KVReads.Li.Cost.lines
#print axioms KVReads.Li.Cost.selection
#print axioms KVReads.Li.Cost.Oracle.tested_list
#print axioms KVReads.Li.Cost.oracle_paid
#print axioms KVReads.Li.Cost.weights_paid
#print axioms KVReads.Li.Cost.reductions_le
#print axioms KVReads.Li.Cost.transfer
#print axioms KVReads.Li.Cost.dominates
#print axioms KVReads.Li.debits
#print axioms KVReads.Li.completion
#print axioms KVReads.Li.result_iff
#print axioms KVReads.Li.result_measurable
#print axioms KVReads.Li.incurred_measurable
#print axioms KVReads.Li.Cost.expected
#print axioms KVReads.Li.Cost.general_power_le
#print axioms KVReads.Li.Cost.paid_power_le
#print axioms KVReads.Li.Cost.paid_bigO
#print axioms KVReads.Li.Cost.paid_sublinear
#print axioms KVReads.Li.Cost.width_mono

-- The returned FP32 words and simultaneous risk
#print axioms KVReads.Li.Accuracy.moments
#print axioms KVReads.Li.Accuracy.failure_bound
#print axioms KVReads.Li.Accuracy.coefficient_loss
#print axioms KVReads.Li.Accuracy.ratio_bound
#print axioms KVReads.Li.Accuracy.emit_zero_rms
#print axioms KVReads.Li.Accuracy.integerRun_word
#print axioms KVReads.Li.Accuracy.integerRun_work
#print axioms KVReads.SharedMarks.ChargedWords.roundRat_midpoint_even
#print axioms KVReads.SharedMarks.ChargedWords.roundWord_zero_sign
#print axioms KVReads.Li.Accuracy.oneHead
#print axioms KVReads.Li.issued_words
#print axioms KVReads.Li.Completed.words
#print axioms KVReads.Li.Ready.zero_words
#print axioms KVReads.Li.stream_safety
#print axioms KVReads.Li.failure_measurable
#print axioms KVReads.Li.Certified.simultaneous
#print axioms KVReads.Li.oneLevel
