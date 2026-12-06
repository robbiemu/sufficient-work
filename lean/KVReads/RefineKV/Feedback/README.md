# When Feedback Saves Reads in RefineKV in Lean

The proof target is `KVReads.RefineKV.Feedback`. It follows the [manuscript at the reviewed revision](https://github.com/robbiemu/sufficient-work/blob/2e9c80416adde1d67256de7c78eb4ff4bf6b4843/drafts/refinekv-mixed-state-rescoring.tex), TeX SHA-256 `01a1ae173bb05e148b8b375f1cd6c70dd74f33414a856e1802e76c2a700fec2e`. [Manuscript (PDF)](../../../../drafts/refinekv-mixed-state-rescoring.pdf) · [Illustrated guide](../../../../drafts/refinekv-mixed-state-rescoring-guide.md)

The [earlier Lean formalization](../README.md) remains the record of *Incremental Re-scoring and Read-Budget Bounds for RefineKV*. The new proof imports the same page bounds, retained totals, and output certificate. Its input witness also uses the existing exact BF16 decoder.

## Manuscript correspondence

| Manuscript step | Checked declarations | Source |
| --- | --- | --- |
| Construct the four caches and prove exact BF16 representation and identical initial observations | `key`, `query`, `rowValue`, `inputs_bf16`, `observations_eq`, `common_page_reveals` | [Rows](Rows.lean) · [Observations](Observation.lean) |
| Derive box bounds and actual coefficients from the rows, then bound error by Eq. 4 | `boxDeviation_isGreatest`, `cachePage_exactMass`, `actualTable_eq`, `concrete_sound` | [Witness](Witness.lean) · [Shared certificate](../Certificate.lean) |
| Check the strict coefficient inequalities for all six heads | `enclosures`, `ratios`, `concrete_bounds` | [Bounds](Bounds.lean) · [Exponential enclosure](Bounds/Exponential.lean) · [Witness](Witness.lean) |
| Characterize passing sets and justify both rankings | `passes_iff`, `concrete_passes_iff`, `before_refresh_is_maximizer`, `after_refresh_is_maximizer` | [Passing and ranking](Passing.lean) · [Main proof](Theorem.lean) |
| Prove common-prefix lower bounds, their attainment, and the 320-page adaptive grid stop | `fixed_ranked_stop_lower`, `fixed_mean_stop_lower`, `fixed_grid_mean_stop_lower`, `optimal_common_stops`, `optimal_common_grid_stops`, `adaptive_first_grid_stop` | [Prefix](Prefix.lean) · [Main proof](Theorem.lean) |
| Charge both orders and establish the two sharp byte gaps | `matched_margin_attained`, `raw_margin_attained`, `feedback_separation` | [Ledger](Ledger.lean) · [Main proof](Theorem.lean) |
| Average over finite distributions of cache-independent seeds | `randomized_lower`, `randomized_grid_lower`, `randomized_attained` | [Randomization](Randomized.lean) |
| Reduce exact mixed-state selection to directional queries | `Selection.dot_direction`, `Selection.risk_batch_exact`, `Selection.run_exact`, `Selection.planar_selection_bound` | [Planar selector](Selection.lean) |
| Bound score drift with the corrected parameter range | `Stability.sharedRisk_bounds`, `Stability.strict_order_preserved`, `Stability.guard_order_preserved` | [Stability](Stability.lean) · [Correction record](../../../../records/1d661432-3e5e-4d49-953a-52b4807ce42a.md) |

## What the proof covers

`feedback_separation` applies to any choice of permutation from the exact initial observations and any passing stop in each cache. `adaptive_first_grid_stop` proves that the one-refresh order first passes at 320 pages in each cache. The two ranking lemmas check that its selected pages maximize RefineKV's score at the appropriate frozen state. The exact means and byte gaps are computed from the ledger. To check the coefficient intervals, Lean encloses each exponential by applying a degree-eight Taylor bound to one eighth of the input, then raising the endpoints to the eighth power. This yields the strict integer intervals in Appendix A.

The planar selector is a separate theorem about an abstract directional index. Its representation and operation contracts identify what a dynamic planar hull must supply. Its work and space bounds use the index's whole-trace amortized work and peak storage guarantees. The Jacob–Brodal implementation and arithmetic cost theorem remain external inputs to that reduction. The proof models exact-real scores, whole-page reads, prebuilt summaries, and the manuscript's logical byte prices. The manuscript and its replays cover the binary64 guard, the alternative head switch, and the decoder measurements.

## Reproduce

From `lean/` with the pinned Lean and Mathlib dependencies:

```sh
lake --wfail build KVReads.RefineKV.Feedback KVReads.Replay.Feedback KVReads.AxiomAudit
lake env lean -DwarningAsError=true KVReads/VerifyFeedback.lean
lake env lean --run KVReads/Replay/Feedback.lean
```

The strict audit checks the transitive axiom dependencies of declarations loaded from the new proof and replay modules. It allows only `propext`, `Classical.choice`, and `Quot.sound`. The executable checks each cache immediately before and at the every-page and grid thresholds, together with the ledger totals. It evaluates the finite passing-set condition. `concrete_passes_iff` establishes its equivalence to the analytic certificate. The [independent Python quartet replay](../../../../artifacts/kv-summary-sprint/replay_refinekv_quartet.py) rebuilds the rows, checks header equality, the two ranking blocks, and the issued radii, and reports the counts and byte bills.
