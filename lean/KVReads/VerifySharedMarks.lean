module

import KVReads.SharedMarks
import KVReads.SharedMarks.AdaptiveFixture
import KVReads.SharedMarks.GapFixture
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[
  `KVReads.SharedMarks.View,
  `KVReads.SharedMarks.Controller,
  `KVReads.SharedMarks.Adaptive,
  `KVReads.SharedMarks.FiniteView,
  `KVReads.SharedMarks.ConditionalLaw,
  `KVReads.SharedMarks.FiniteTrace,
  `KVReads.SharedMarks.Gaps,
  `KVReads.SharedMarks.IntervalLaw,
  `KVReads.SharedMarks.IntervalKernel,
  `KVReads.SharedMarks.AdaptiveFixture,
  `KVReads.SharedMarks.GapFixture]

#print axioms KVReads.SharedMarks.expose_paidView
#print axioms KVReads.SharedMarks.adaptive_trace_eq
#print axioms KVReads.SharedMarks.adaptive_head_masks
#print axioms KVReads.SharedMarks.trace_fiber_iff
#print axioms KVReads.SharedMarks.finiteTrace_fits_iff
#print axioms KVReads.SharedMarks.conditionalTrace_rectangle
#print axioms KVReads.SharedMarks.conditionalTrace_bandProbability
#print axioms KVReads.SharedMarks.conditionalTrace_bandRectangle
#print axioms KVReads.SharedMarks.idealRectangleLaw
#print axioms KVReads.SharedMarks.intervalLaw_affine
#print axioms KVReads.SharedMarks.intervalLaw_split
#print axioms KVReads.SharedMarks.idealRaiseCompletesTape
#print axioms KVReads.SharedMarks.idealRevealDisintegration
#print axioms KVReads.SharedMarks.Gaps.fixedWidthEquiv
#print axioms KVReads.SharedMarks.Gaps.select_unseen
#print axioms KVReads.SharedMarks.Gaps.select_encode_nodup
#print axioms KVReads.SharedMarks.Gaps.mass_encode
#print axioms KVReads.SharedMarks.Gaps.firstHit_mass
#print axioms KVReads.SharedMarks.GapFixture.checks_pass
