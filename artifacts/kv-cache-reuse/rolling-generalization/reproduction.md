# Capture and replay the frozen panel

The [frozen plan](freeze.json) pins the CPU reader, certificate decision, source prompt identities, complete comparator and sampled query offsets. The code evaluates captured BF16 tensors using one pinned reader policy. The per-layer replay verifies both archive and raw operand hashes before calculating any decision.

## Recreate the BF16 operands

The [native capture recipe](capture/README.md) uses public checkpoint revisions and corpus sources. Build the inputs and run the native capture once. Capture manifests pin every Q, K and V array, including the 384 contiguous positions. Wall-time and peak-memory fields are specific to each run. Compare the input IDs, generated IDs and operands when checking recaptures. The analysis only needs the manifests and captured arrays. [Pinned inputs](inputs.json) · [Model file hashes](models/)

## CPU-only replay

Set REPO to this checkout, PACKET to this directory, CAPTURE to the scratch root from the capture recipe, and OUT to a separate writable output directory. Use Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12. The runner loads the existing codec code from REPO and verifies the code and data identities before any new work. It can resume using already-verified individual layer receipts.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/run_panel.py" "$REPO" "$CAPTURE" "$OUT/holdout" "$PACKET/freeze.json" --jobs 7
rtk proxy "$PYTHON" -B "$PACKET/report.py" "$OUT/holdout" "$OUT/holdout-summary.json"
rtk proxy "$PYTHON" -B "$PACKET/panel_cells.py" "$CAPTURE" "$OUT/holdout" "$PACKET/freeze.json" "$OUT/holdout-cells.json"
rtk proxy "$PYTHON" -B "$PACKET/verify_panel.py" "$PACKET/freeze.json" "$CAPTURE" "$OUT/holdout" "$OUT/verified-panel.json"
rtk proxy "$PYTHON" -B "$PACKET/serving_margin.py" "$OUT/holdout" spectral-rolling "$OUT/serving-margin.json"
~~~

The aggregation and billing checks can also use the published layer receipts. Solver runtime and filesystem layout are immaterial to the byte ledger. Absolute output hashes reflect the replay's binary64 numerical environment.

For a CPU-only analysis of the committed ledgers, replace CAPTURE with `$PACKET/capture-manifests` and the input receipt directory with `$PACKET/holdout` in the report, per-cell, and verification commands. Those commands check the archived manifests and bills without loading the raw arrays.

## Recreate the six development arms

Point DEV_BF16 at the existing all-layer PG-19 30312 and RULER 38 captures from the [original control recipe](../cross-layer-rolling/controls/README.md#reproduction-files). The replay checks their source hashes. Its default sampled offsets include both sides of reached seals.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/replay.py" "$REPO" "$DEV_BF16" "$OUT/development" \
  --case pg19-test-30312-32768 --case ruler-niah_multikey_1-seed-38-32768 --arms all --jobs 7
rtk proxy "$PYTHON" -B "$PACKET/report.py" "$OUT/development" "$OUT/development-summary.json"
rtk proxy cmp "$OUT/development-summary.json" "$PACKET/development-summary.json"
~~~


## Streaming anchors and retry fixtures

Set ORIGINAL_BF16 to the original rolling holdout capture root. The earlier compact reader produced 48 reference group receipts. Run the new replay at those same positions, then compare the masks, emitted bounds and bytes. The checker also runs synthetic zero, common-score and unavailable-certificate examples.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/replay.py" "$REPO" "$ORIGINAL_BF16" "$OUT/anchors" \
  --case pg19-test-30752-32768 --layers 0 4 6 --offsets 0 7 31 63 --arms spectral-rolling
rtk proxy "$PYTHON" -B "$PACKET/replay.py" "$REPO" "$ORIGINAL_BF16" "$OUT/anchors" \
  --case ruler-niah_multikey_1-seed-39-32768 --layers 6 27 --offsets 0 7 37 38 39 63 --arms spectral-rolling
rtk proxy "$PYTHON" -B "$PACKET/check_replays.py" "$REPO" "$OUT/anchors" "$DEV_BF16" \
  "$OUT/anchor-work" "$OUT/checks.json"
~~~

[Independent high-precision and physical replays](audit/README.md) · [Original frozen captures](../cross-layer-rolling/reproduction.md)
