module

import KVReads.RefineKV
import KVReads.RefineKV.ReadBudget.Example.ReplayBridge
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RefineKV, `KVReads.Replay.RefineKV]

#print axioms KVReads.RefineKV.Page.gain_bounds
#print axioms KVReads.RefineKV.Page.rowWeight_l1
#print axioms KVReads.RefineKV.denseOutput_eq_rows
#print axioms KVReads.RefineKV.mixed_error_le
#print axioms KVReads.RefineKV.mixed_error_le_exact_suffix
#print axioms KVReads.RefineKV.totals_tableOfPages
#print axioms KVReads.RefineKV.cachedBound_sound
#print axioms KVReads.RefineKV.updatedBound_sound
#print axioms KVReads.RefineKV.PageTable.totals_insert
#print axioms KVReads.RefineKV.PageTable.totalMass_insert_le
#print axioms KVReads.RefineKV.PageTable.bound_eq_sum_risks
#print axioms KVReads.RefineKV.PageTable.totals_order_of_subset
#print axioms KVReads.RefineKV.PageTable.bound_antitone
#print axioms KVReads.RefineKV.PageTable.rankFactor_antitone
#print axioms KVReads.RefineKV.Totals.pageRisk_le_iff_rankScore_le
#print axioms KVReads.RefineKV.Totals.rankPass_eq_map
#print axioms KVReads.RefineKV.Totals.countedUpdate_eq
#print axioms KVReads.RefineKV.Totals.countedBound_eq
#print axioms KVReads.RefineKV.Totals.countedRankPass_eq
#print axioms KVReads.RefineKV.cosh_sub_one_eq_stable
#print axioms KVReads.RefineKV.sum_le_topPages
#print axioms KVReads.RefineKV.PageTable.countFloor_le_bound_of_card_le
#print axioms KVReads.RefineKV.PageTable.countFloorFromMargins_le_bound
#print axioms KVReads.RefineKV.PageTable.countFloors_at
#print axioms KVReads.RefineKV.PageTable.countFloorsWithComparisons_eq
#print axioms KVReads.RefineKV.PageTable.countFloors_comparisons_le
#print axioms KVReads.RefineKV.countedMergeSort_fst
#print axioms KVReads.RefineKV.countedMergeSort_comparisons_le
#print axioms KVReads.RefineKV.sharedCountFloor_reject
#print axioms KVReads.RefineKV.PageTable.singleton_closed_reject
#print axioms KVReads.RefineKV.fractionalProfit_le_dual
#print axioms KVReads.RefineKV.fractionalValue_isGreatest
#print axioms KVReads.RefineKV.PageTable.budgetFloor_le_bound
#print axioms KVReads.RefineKV.sharedBudgetFloor_reject
#print axioms KVReads.RefineKV.PageTable.budgetFloor_unitPrice
#print axioms KVReads.RefineKV.Example.one_page_floor
#print axioms KVReads.RefineKV.Example.two_row_floor
#print axioms KVReads.RefineKV.Example.zero_error
#print axioms KVReads.RefineKV.Example.replay_agrees
#print axioms KVReads.RefineKV.Example.surviving_page_risk_increases
#print axioms KVReads.RefineKV.Example.ranking_scores
#print axioms KVReads.RefineKV.Example.row_ranking_reversal
#print axioms KVReads.RefineKV.Example.ranking_replay_agrees
#print axioms KVReads.Replay.RefineKV.unequalPriceCertificates
#print axioms KVReads.Replay.RefineKV.certificateThresholds
#print axioms KVReads.Replay.RefineKV.rankFlipCertificates
#print axioms KVReads.Replay.RefineKV.rowRankScores_exact
#print axioms KVReads.Replay.RefineKV.unequalCountScan_exact
