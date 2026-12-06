# Initial-list switching in Lean

The build target is `KVReads.RefineKV.Switching`. It follows the decoy quartet construction in the [written proof](../../../../artifacts/rekv-followup/theory/result.md). The proof uses the earlier RefineKV page table, Eq. 4 soundness, BF16 decoder, signed row pairs, and exponential enclosure. [Earlier feedback proof](../Feedback/README.md)

| Written proof step | Checked declarations | Source |
| --- | --- | --- |
| Characterize the sets reachable by switching | `reachable_iff_prefixUnion`, `Reachable.predecessors` | [Prefixes](Prefix.lean) |
| Define the BF16 inputs, derive the common observations, and reveal the world | `inputs_bf16`, `observations_eq`, `common_page_reveals` | [Rows](Rows.lean) · [Observations](Observation.lean) |
| Bound the coefficients and connect them to actual rows | `common_bounds`, `target_bounds`, `decoy_bounds`, `actualTable_eq`, `headScore_from_rows` | [Coefficients](Coefficients.lean) · [Witness](Witness.lean) |
| Derive the passing sets and output guarantee | `passes_iff`, `concrete_passes_iff`, `concrete_sound` | [Certificate](Certificate.lean) · [Witness](Witness.lean) |
| Check both rankings and the first adaptive stops | `initial_decoys`, `refreshed_ranking`, `adaptive_before_max`, `adaptive_after_max`, `adaptive_prefix_before_refresh`, `adaptive_first_certified_stop`, `adaptive_first_certified_grid_stop` | [Ranking](Ranking.lean) · [Policies](Policy.lean) · [Theorem](Theorem.lean) |
| Prove sharp switching and common-order bounds | `exists_initialLists`, `initialSwitch_stop_lower`, `initialSwitch_attains`, `initialSwitch_grid_attains`, `optimal_fixed_stops`, `optimal_fixed_grid_stops`, `fixed_mean_lower`, `fixed_grid_mean_lower` | [Policies](Policy.lean) · [Counts](Counts.lean) · [Theorem](Theorem.lean) |
| Charge the refresh and prove both raw-only gaps | `refreshBytes_at_224`, `raw_switch_attained`, `raw_fixed_attained`, `feedback_separation` | [Ledger](Ledger.lean) · [Theorem](Theorem.lean) |

`InitialLists` allows arbitrary ties among the initial Eq. 4 head and shared lists. The switching lower bound applies to every reachable passing set, even if the switcher knows which world it is in. The fixed reader chooses a permutation from its initial observation and can stop at a different count in each cache. It suffices to give each of those readers only its raw prompt charge. The adaptive ledger uses resident totals and prebuilt summaries.

Lean checks the exact-real score, stopping condition, and Euclidean error. The [BF16 replay](../../../../artifacts/rekv-followup/theory/replay.py) separately checks header bytes and the effect of output rounding. The [written proof](../../../../artifacts/rekv-followup/theory/result.md) also gives the endpoint list condition, studies additional lists, and extends the common-order bound to independent randomization by conditioning.

## Reproduce

From `lean/` with the pinned toolchain and dependencies:

```sh
lake --wfail build KVReads.RefineKV.Switching KVReads.AxiomAudit
lake env lean -DwarningAsError=true KVReads/VerifySwitching.lean
```

The audit follows the transitive axiom dependencies of declarations loaded from this proof and allows `propext`, `Classical.choice`, and `Quot.sound`. The written proof gives the independent Python replay commands.
