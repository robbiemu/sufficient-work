# Directed bounds from publication to issuance

The rolling reader visits the sealed tiles of a published cache from newest to oldest, after the exact suffix. The suffix contributes its directed starting totals. At each seal, the reader takes a directed upper coarse cap and complete cap, lower mass and energy, and upper mass. Each of these can be rounded before it enters the running arithmetic. The receipt and the pass's weight endpoints bound the corresponding exact expressions. [Cited proof draft](../../../drafts/certified-value-refinement-for-growing-kv-caches-directed.tex)

| Manuscript claim | Lean correspondence |
| --- | --- |
| §2 · Source and weights stay in chronological order | `Cache.flattenRows_appendRows`, `Cache.sum_with_source` in [SnapshotPages](SnapshotPages.lean) |
| §4 · Directed tile quantities determine the common mode | `DirectedSnapshot.tiles_enclose`, `DirectedSnapshot.decisions_eq_ofFn_mode`, `DirectedSnapshot.selected_sum` in [DirectedSnapshot](DirectedSnapshot.lean) |
| §5 · The same pass supplies the final check and the emitted words | `DirectedMixedOutput.carried_pos`, `readDirectedSnapshot_visible` in [DirectedReader](DirectedReader.lean), and `Cache.outputBound_iff_visible` in [SnapshotReader](SnapshotReader.lean) |
| §7 · The read bill follows those exact tile decisions | `DirectedSnapshot.refinementRead_eq`, `DirectedSnapshot.ordinaryDirected_difference` in [DirectedTraffic](DirectedTraffic.lean) |

The mixed numerical certificate uses the same lower and upper weight endpoints as the scan. Its final lower mass and energy can round the carried lower totals down again. Its upper mass can round the carried upper total up again. Issuing a mixed group requires positive carried lower mass and energy for each head. The reader can then use complete recovery at the original weights or at one common positive rescaling per head. The certificate always travels with the proposed output words.

The Lean model takes directed arithmetic, writer accuracy, and encoded record sizes as inputs. It checks the effect of those inputs on the read decision and the original weighted-RMS guarantee. The physical arithmetic and codec evidence comes from the replay and device checks. [Wire and retry audit](../../../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md) · [Device pilot](../../../artifacts/kv-cache-reuse/rolling-pilots/device/README.md)

The exact regressions exercise the two audit cases. The first varies only a sound directed tile cap and checks the resulting refinement charge. The second uses positive exact energy with a zero carried lower energy and checks mixed unavailability and recovery. [Directed fixture](DirectedSnapshotFixture.lean)

From `lean/`, check the proof and fixtures with the pinned toolchain.

```sh
rtk proxy lake --wfail build KVReads.RollingValue.DirectedSnapshotFixture KVReads.RollingValue.SnapshotOrderFixture KVReads.AxiomAudit
rtk proxy lake env lean -DwarningAsError=true KVReads/VerifyRollingDirected.lean
```
