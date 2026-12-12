import KVReads.Halfspace

/-! Check the paper's claims and their links to the executable writer,
range traversal, integer arithmetic and emitted words. -/

-- The two formats and their growth bounds
#print axioms KVReads.Halfspace.native_attention
#print axioms KVReads.Halfspace.lattice_attention
#print axioms KVReads.Halfspace.native_growth
#print axioms KVReads.Halfspace.uniform_lattice

-- Actual construction and failure-free calls
#print axioms KVReads.Halfspace.construct_blocks
#print axioms KVReads.Halfspace.construct_published
#print axioms KVReads.Halfspace.History.bits_eq
#print axioms KVReads.Halfspace.certified_native
#print axioms KVReads.Halfspace.certified_attention
#print axioms KVReads.Halfspace.call_bound

-- Integer predicates, publication and the pair argument
#print axioms KVReads.Halfspace.Geometry.Mask.build_valid
#print axioms KVReads.Halfspace.Geometry.Mask.Valid.iff
#print axioms KVReads.Halfspace.Geometry.Mask.Valid.adjust_le
#print axioms KVReads.Halfspace.Geometry.query_pos_iff
#print axioms KVReads.Halfspace.Geometry.query_ne_zero
#print axioms KVReads.Halfspace.Geometry.publish_nodup
#print axioms KVReads.Halfspace.Geometry.reject_lt_half
#print axioms KVReads.Halfspace.Geometry.exists_sample
#print axioms KVReads.Halfspace.Geometry.fanout

-- Finite writer randomness and exhaustive search
#print axioms KVReads.Halfspace.Sampling.tape_card
#print axioms KVReads.Halfspace.Sampling.slot_cap
#print axioms KVReads.Halfspace.Sampling.chance_candidate_event
#print axioms KVReads.Halfspace.Sampling.chance_draw_fallback
#print axioms KVReads.Halfspace.Sampling.expected_fallback_tests
#print axioms KVReads.Halfspace.Sampling.fallback_spec
#print axioms KVReads.Halfspace.Sampling.drawArray_eq
#print axioms KVReads.Halfspace.Sampling.trials_eq
#print axioms KVReads.Halfspace.Sampling.unpack_eq
#print axioms KVReads.Halfspace.Sampling.gather_eq
#print axioms KVReads.Halfspace.Sampling.drawWithBill_eq
#print axioms KVReads.Halfspace.Sampling.checked_sampling
#print axioms KVReads.Halfspace.Sampling.measured_draw_spec

-- Charging and publishing the checked tree
#print axioms KVReads.Halfspace.Geometry.charged_writer
#print axioms KVReads.Halfspace.Geometry.writer_system_width
#print axioms KVReads.Halfspace.Geometry.writer_sign_width
#print axioms KVReads.Halfspace.Tree.liveRows_eq
#print axioms KVReads.Halfspace.Tree.live_sample_ids
#print axioms KVReads.Halfspace.Tree.measured_keys
#print axioms KVReads.Halfspace.Tree.interval_measured_le
#print axioms KVReads.Halfspace.Tree.measured_build_spec
#print axioms KVReads.Halfspace.Tree.writer_certificate
#print axioms KVReads.Halfspace.Tree.measured_writer_bound
#print axioms KVReads.Halfspace.maintained
#print axioms KVReads.Halfspace.expected_le
#print axioms KVReads.Halfspace.append_polylog

-- Cell-restricted support, inclusive sums and visits
#print axioms KVReads.Halfspace.Geometry.charged_support
#print axioms KVReads.Halfspace.Geometry.Checked.accept
#print axioms KVReads.Halfspace.Geometry.Checked.reject
#print axioms KVReads.Halfspace.Geometry.Checked.mixed
#print axioms KVReads.Halfspace.Plan.Checked.read_exact
#print axioms KVReads.Halfspace.Tree.index_published
#print axioms KVReads.Halfspace.tree_answers
#print axioms KVReads.Halfspace.tree_paid
#print axioms KVReads.Halfspace.Forest.exact
#print axioms KVReads.Halfspace.contraction_lt_one
#print axioms KVReads.Halfspace.Forest.visits
#print axioms KVReads.Halfspace.Forest.range_certificate

-- Encoding widths, transfers and storage
#print axioms KVReads.Halfspace.Geometry.local_address_lt
#print axioms KVReads.Halfspace.Wire.fixed_layout
#print axioms KVReads.Halfspace.Wire.magnitude_room
#print axioms KVReads.Halfspace.Wire.query_fits
#print axioms KVReads.Halfspace.Wire.aggregate_fits
#print axioms KVReads.Halfspace.Wire.dot_fits
#print axioms KVReads.Halfspace.Wire.aligned_spec
#print axioms KVReads.Halfspace.Wire.records
#print axioms KVReads.Halfspace.Forest.storage_certificate
#print axioms KVReads.Halfspace.space_le
#print axioms KVReads.Halfspace.Directory.address_lt

-- Aligned backing transfers over the executed call
#print axioms KVReads.Halfspace.Transfer.tree
#print axioms KVReads.Halfspace.Transfer.forest
#print axioms KVReads.Halfspace.Transfer.directory
#print axioms KVReads.Halfspace.Transfer.all_cuts
#print axioms KVReads.Halfspace.Transfer.head_le
#print axioms KVReads.Halfspace.Certified.transfers

-- Search, binning and the ordered bill
#print axioms KVReads.Halfspace.findPeak_exact
#print axioms KVReads.Halfspace.findPeak_cost
#print axioms KVReads.Halfspace.Scan.scan_agrees
#print axioms KVReads.Halfspace.Scan.cells
#print axioms KVReads.Halfspace.Scan.occupied_fields
#print axioms KVReads.Halfspace.issue_exact
#print axioms KVReads.Halfspace.issue_trace
#print axioms KVReads.Halfspace.counter_room
#print axioms KVReads.Halfspace.counter_bounds
#print axioms KVReads.Halfspace.storage_le
#print axioms KVReads.Halfspace.local_bound
#print axioms KVReads.Halfspace.forest_bill
#print axioms KVReads.Halfspace.checked_head

-- Downward coefficients and the omitted tail
#print axioms KVReads.Halfspace.Coefficient.ceilingRun_result
#print axioms KVReads.Halfspace.Coefficient.run_result
#print axioms KVReads.Halfspace.Coefficient.run_work
#print axioms KVReads.Halfspace.binRun_work
#print axioms KVReads.Halfspace.tail_edge
#print axioms KVReads.Halfspace.coefficient_bounds

-- The issued words and original weighted RMS
#print axioms KVReads.Halfspace.total_retained
#print axioms KVReads.Halfspace.perturbed_mean_bound
#print axioms KVReads.Halfspace.rounded_unitValues_bound
#print axioms KVReads.Halfspace.retained_rounding_budget
#print axioms KVReads.Halfspace.emitSums_operands
#print axioms KVReads.Halfspace.emitSums_midpoint_even
#print axioms KVReads.Halfspace.emitSums_capped_nearest
#print axioms KVReads.Halfspace.emitSums_accuracy
#print axioms KVReads.Halfspace.emitSums_zero
#print axioms KVReads.Halfspace.issue_rounded
#print axioms KVReads.Halfspace.issue_output
