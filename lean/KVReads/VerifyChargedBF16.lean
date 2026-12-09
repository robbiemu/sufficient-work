import KVReads.SharedMarks.ChargedFixedBF16
import KVReads.SharedMarks.ChargedPacketFixtures
import KVReads.SharedMarks.ChargedFP32Fixtures
import KVReads.SharedMarks.ChargedExpFixtures

/-! Check the whole theorem, its mathematical dependencies, and the executable
correspondences used to certify the returned buffer and fees. -/

open KVReads.SharedMarks

#print axioms ChargedPacketReader.charged_bounded_envelope_retrieval
#print axioms ChargedPacketReader.completedReceipt_eq
#print axioms ChargedPacketReader.readCall_unique
#print axioms ChargedPacketReader.Receipt.bits_word
#print axioms ChargedPacketReader.readCall_trace
#print axioms ChargedPacketReader.readCall_bits
#print axioms ChargedPacketReader.ae_cachedMeteredVisits
#print axioms ChargedPacketReader.ae_receipt_work
#print axioms ChargedPacketReader.onlineCachedPacket_origin
#print axioms ChargedPacketReader.readCall_rowReads_le_live
#print axioms ChargedPacketReader.expected_rowReads_of_live
#print axioms ChargedPacketReader.receipt_markWork_eq
#print axioms ChargedPacketReader.bookWork_le
#print axioms ChargedPayloadCache.metered_cacheScans_le_bookWork
#print axioms ChargedPacketReader.makeReceipt_sparseBill_le
#print axioms ChargedPacketReader.makeReceipt_denseBill_le
#print axioms ChargedSeedCall.meteredGapBill_le
#print axioms ChargedSeedCall.expected_work_of_live_bill

#print axioms ChargedSeedCall.seed_fair_prefix_mass
#print axioms ChargedGapLaw.rawMarks_tapeLaw
#print axioms ChargedGapLaw.almostSure_gapAgrees
#print axioms ChargedSeedCall.live_firstPaid
#print axioms ChargedSeedCall.live_mask_law
#print axioms ChargedSeedCall.live_word_certificate
#print axioms ChargedSeedCall.live_read_certificate
#print axioms ChargedReader.expected_denseCharge
#print axioms ChargedAccuracy.lengthScaledRisk
#print axioms ChargedWords.Word.bits_injective
#print axioms ChargedPayloadWork.sparseHeaderRun_spec
#print axioms ChargedPayloadWork.densePass_spec
#print axioms ChargedPayloadWork.headerGateRun_spec
