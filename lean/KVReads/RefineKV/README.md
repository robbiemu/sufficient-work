# Incremental re-scoring and read-budget bounds for RefineKV in Lean

This guide accompanies the earlier certificate manuscript. Its shared certificate lemmas also support the [four-cache feedback proof](Feedback/README.md).

The proof target is `KVReads.RefineKV`. The manuscript revision is `6b24ec0d7c96e5a9cd76998bcbc7423fd838b6f4` and the TeX SHA-256 is `ef31247e51e4ba6a7c931523fdb4ec497d152e171fea120dc181fd86d1803ed1`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/6b24ec0d7c96e5a9cd76998bcbc7423fd838b6f4/drafts/refinekv-rescoring-certificate-audit.tex)

## Manuscript correspondence

| Manuscript step | Checked declarations | Source |
| --- | --- | --- |
| Bound page mass gain and the change from uniform to exact row weights | `Page.gain_bounds`, `Page.rowWeight_l1`, `Page.norm_exactValue_sub_meanValue` | [Page bounds](PageBounds.lean) |
| Derive Eq. 4 for mixed attention with an exact suffix | `denseOutput_eq_rows`, `mixed_error_le`, `mixed_error_le_exact_suffix` | [Soundness](Soundness.lean) |
| Match the retained state and update to Eq. 4 | `totals_tableOfPages`, `cachedBound_sound`, `updatedBound_sound`, `PageTable.bound_eq_sum_risks` | [Certificate](Certificate.lean) · [State](State.lean) |
| Prove expansion monotonicity, within-head ranking, and operation counts | `PageTable.totalMass_insert_le`, `PageTable.totals_order_of_subset`, `PageTable.bound_antitone`, `PageTable.rankFactor_antitone`, `Totals.pageRisk_le_iff_rankScore_le`, `Totals.countedUpdate_eq`, `Totals.countedBound_eq`, `Totals.countedRankPass_eq` | [State](State.lean) |
| Opening-count floor, including bounded gains and a shared choice of pages | `sum_le_topPages`, `PageTable.countFloor_le_bound_of_card_le`, `PageTable.countFloorFromMargins_le_bound`, `sharedCountFloor_reject` | [Prefix optimum](ReadBudget/Count.lean) · [Count floor](ReadBudget/CountFloor.lean) |
| Unequal prices and the integer unit-price case | `fractionalProfit_le_dual`, `fractionalValue_isGreatest`, `PageTable.budgetFloor_le_bound`, `sharedBudgetFloor_reject`, `PageTable.budgetFloor_unitPrice` | [Fractional optimum](ReadBudget/Fractional.lean) · [Budget floor](ReadBudget/Floor.lean) |
| Evaluate every opening-count floor from precomputed coefficients | `countFloorsFromCoefficients`, `PageTable.countFloors_at`, `PageTable.countFloorsWithComparisons_eq`, `PageTable.countFloors_comparisons_le` | [Counted merge sort](ReadBudget/SortCost.lean) · [Prefix evaluation](ReadBudget/Prefix.lean) |
| The exact two-page certificate example | `Example.one_page_floor`, `Example.two_row_floor`, `Example.zero_error`, `Example.replay_agrees` | [Worked example](ReadBudget/Example.lean) · [Replay correspondence](ReadBudget/Example/ReplayBridge.lean) |
| A remaining page's risk can rise | `Example.surviving_page_risk_increases` | [Risk example](ReadBudget/Example/Risk.lean) |
| The within-head order of two closed pages can reverse | `Example.ranking_scores`, `Example.row_ranking_reversal`, `Example.ranking_replay_agrees` | [Scores and risks from rows](ReadBudget/Example/Ranking.lean) · [Replay correspondence](ReadBudget/Example/ReplayBridge.lean) |

The proof uses exact centroids and valid local deviation and value-norm caps. It treats the exact suffix as a shared mass and conditional output, with a specialization that computes both from its rows. The normalized certificate uses a positive global value cap. A read lower bound concerns passing this certificate and permits a distinct optimizing choice for each term. A shared page set pays one price per page and is rejected if any sharing head fails.

The counted update performs four arithmetic operations per head from known exact page mass and retained coefficients. Evaluating the bound adds five. A within-head ranking pass uses two operations for its multiplier and two per unopened page. These counts are for the stated unit-cost arithmetic, with exact masses supplied before the update. The replay records track the separate costs of page access, selection and numerical verification. [Matched replay](../../../records/78e6b93f-ef22-410c-b229-067e2866f381.md) · [Count audit](../../../records/3adaabe6-1af9-4d0d-a9cd-a1767006e45e.md)

The all-count scan takes the initial mixed mass, margin and distortion totals and three lists of `P` precomputed page gains, margins and distortions. The real page-table wrapper forms these inputs, and the rational replay calls the same sort-and-scan function. Lean proves that the output at every index `0 ≤ k ≤ P` equals the manuscript floor `Lₖ`. Computing exact gains from original rows can require an offline full read. [Prefix evaluation](ReadBudget/Prefix.lean)

The verified counter measures comparisons across the three sorts. It bounds them by `3P·depth` whenever `P ≤ 2^depth`. After sorting, the three prefix scans make `3P` scalar additions. Each of the `P + 1` output floors takes eight scalar operations in the unit-cost model, comprising one addition and two subtractions to form the relaxed totals and five operations to evaluate their bound. [Sort comparison bound](ReadBudget/SortCost.lean) · [Prefix and floor arithmetic](ReadBudget/Prefix.lean) · [Bound operation count](State.lean)

## Reproduce the checks

From `lean/`, use the pinned toolchain and dependency manifest. The project [setup and toolchain](../../README.md#reproduce-the-checks) describes the Mathlib cache.

```bash
set -o pipefail
lake --wfail build KVReads.RefineKV KVReads.AxiomAudit KVReads.Replay.RefineKV \
  KVReads.RefineKV.ReadBudget.Example.ReplayBridge
lake env lean -DwarningAsError=true KVReads/VerifyRefineKV.lean
lake env lean --run KVReads/Replay/RefineKV.lean \
  | python3 KVReads/Replay/reference.py refinekv --check
```

The exact replay checks the unequal-price floor of `173/299`, all three count floors on those pages, the unit-price case, acceptance equality, all-exact completion, ties, and a ranking reversal after an expansion. A second ranking fixture uses pages A, B and C with four, two and four rows at logits ±log 2. Their scalar values are 0, 5/8 and 0. A single exact suffix row has logit zero and value one. Opening A lowers B's score from `89/88` to `31/32` while C stays at `1`. Lean proves the strict reversal of the normalized risks and equality of the executable scores with the scores derived from the original rows. Python independently recomputes the two states from their row weights. The audit checks transitive axiom dependencies for the proof and replay modules. [Exact replay](../Replay/RefineKV.lean) · [Fraction reference](../Replay/reference.py) · [Axiom audit](../VerifyRefineKV.lean)
