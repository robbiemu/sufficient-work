# From a published cache to the rolling value certificate

The reader takes one published snapshot. `Cache.appendRows` preserves the visible row sequence, and `Cache.flattenRows_appendRows` identifies the paged rows with that sequence. Equal source values at different positions retain their own weights. The manuscript gives the arithmetic argument and the replay gives the physical comparison. [Reviewed proof draft](../../../drafts/certified-value-refinement-for-growing-kv-caches.md) · [Rolling proof and correspondence](README.md) · [Frozen replay](../../../artifacts/kv-cache-reuse/rolling-generalization/README.md)

| Manuscript claim | Lean correspondence |
| --- | --- |
| §2 · Chronological sealed tiles followed by the exact suffix | `Cache.flattenRows_appendRows`, `Cache.sum_with_source` in [SnapshotPages](SnapshotPages.lean) |
| §4 · The actual shared decisions choose the reconstructed rows | `SealedValues.decisions_eq_ofFn_mode`, `SealedValues.original_sum`, `SealedValues.selected_sum` in [Snapshot](Snapshot.lean) |
| §5 · A returned group carries certified vectors and bounds | `readSnapshot_sound`, `Cache.outputBound_iff_visible` in [SnapshotReader](SnapshotReader.lean) |
| §7 · Ordinary-query bill using the same modes | `SealedValues.refinementRead_eq`, `SealedValues.ordinarySnapshot_difference` in [SnapshotTraffic](SnapshotTraffic.lean) |

The writer supplies coarse and full rows with their seal receipts and a relative error bound for every full row. The query supplies exact weights, directed endpoints, and positive mass. The mixed attempt encloses the error at the actual emitted words. Recovery can supply a complete-code certificate at the initial shift or at a common positive rescaling of that head's weights. `readSnapshot` tries those proposals in order and issues the first group whose bounds all meet tolerance. `readSnapshot_sound` applies to each vector and bound in that group. The original numerator, normalizer, and weighted energy in `Cache.outputBound_iff_visible` use the chronological source rows.

The ordinary-query ledger charges the same decisions that select the rows. It derives the aligned directories and certificate extent from the sealed tile count and chooses the cheapest complete representation from the supplied record sizes. Encoded extents, finite-precision enclosures, append and retry traffic, and latency use the separate implementation and replay evidence. [Wire and retry audit](../../../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md) · [Device pilot](../../../artifacts/kv-cache-reuse/rolling-pilots/device/README.md)

In the exact one-seal regression, the only nonzero value is 25 and has weight 1 out of 400. Both heads skip the refinement. One head vetoes the mixed output. Complete recovery returns a first-coordinate value of 1/16 with bound zero for that head's peer, and the zero vector with bound exactly 1/20 for the vetoing head. At tighter thresholds the fixture exercises the recentered attempt and then an unavailable result. A separate fixture uses duplicate source rows in consecutive seals, with distinct weights to check the chronological pairing both with and without an exact suffix. [Recovery fixture](SnapshotFixture.lean) · [Ordering fixture](SnapshotOrderFixture.lean)

From `lean/`, build against the pinned Lean and Mathlib versions and check the allowed axioms. The same commands run in CI.

```sh
rtk proxy lake --wfail build KVReads.RollingValue.SnapshotFixture KVReads.RollingValue.SnapshotOrderFixture KVReads.AxiomAudit
rtk proxy lake env lean -DwarningAsError=true KVReads/VerifyRollingSnapshot.lean
```
