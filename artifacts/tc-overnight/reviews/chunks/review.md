# Independent review of the resumable panel driver

I support using [night_chunks.py](../../t/night_chunks.py) for the original fixed panel under the single-worker wrapper, private scratch directory, pinned inputs, unchanged numerical environment and enabled assertions. The [reviewed revisions](INPUTS.sha256) include the accounting update to [selection.py](../../t/selection.py). This review covers the code and small local fixtures only. The live host, actual checkpoint, real outcomes, memory cap, Linux cache hints, power-loss durability and deployment timing remain unverified here.

## Evidence

The new driver retains each original singleton query and 16 ordered groups of four per pass. One file per full batch contains all 24 layers in order. Each layer read takes the same contiguous region from each batch, concatenates in original batch order, then calls the original recovery with its two digest checks per batch. The two base Gram terms, four matrix products per layer, selected indices, accumulation order and final cosines match the panel code. JSON round trips the binary64 entries. The folded head comparison remains mandatory.

The [independent fixture](check.py) sends 65 synthetic rows with padding and duplicates through 24 distinct tiny layers using the real capture hooks, scoring, recovery and metrics. It uses artificial causal operations and tied embedding weights. Both pass orders matched the original panel exactly on query norms, all score rows and rankings, pilot and endpoint decisions, 26 Gram contributions, total Gram, both cosines, factor bytes and 768 fingerprint checks. Explicit dense matrices built from the captured factors matched score operands and pooled Grams at absolute tolerance `1e-10`, relative `1e-11`.

For a concrete restart, interrupt full batch 3 just before linking its marker. Only that unpublished batch repeats. An interruption just after publishing layer 2 leaves 34 score pieces, the base and three layers reusable. A further stop at the next poll retains those **38 of 59** pieces. Only 21 layers remain. Reopening all 59 after a failed receipt write required no fresh scores or layers. Across those attempts there were 35 evaluations for 34 distinct calls and 24 layer reads. For each pass order, five same-length corruptions and a pointer to a different valid piece were refused. Row order, pass order, driver revision and panel source changes each produced a different key.

One boundary arose even in the original fixture. Duplicate rows in different physical slots had full scores differing by about `7.2e-12` locally. The replacement preserves slots. Keep decision validation for separately regrouped timing calls.

## Accounting and failure boundaries

* The tested accounting correctly adds `wall_s` for the last invocation and earlier published pieces' `seconds` once. It accepted 0, 38 and 59 reused pieces and rejected seven altered ledgers per case. The `chunk_journal` subtotal includes current creation or validation and overlaps both the wall clock and fresh arithmetic. The original pair save/restore fields apply to the older driver.
* Earlier `seconds` end before marker publication and immediate revalidation. The combined value omits abandoned work, some earlier overhead and earlier setup. Retain stopped job costs separately, allowing for overlap with carried work. Selection and direction clocks are component sums. The factor byte count excludes auxiliary files, orphaned slices and memory needed to assemble a layer.
* A piece is addressable after its private hard link succeeds. The key covers encoded rows, pass order, panel sources and driver, and relies on external stability of installed packages and hardware. A guard stop preserves completed pieces. A simulated write error during the **final receipt** left a truncated file and retained the journal. Exclusive creation blocks retry to that same path. Validate complete receipts before advancing. The test used a separate output for recovery and preserved both pre-existing files.

## Replay

The two [independent](stdout) and [supplied](test_chunks.stdout) runs used Python 3.11.15, NumPy 2.3.5 and PyTorch 2.12.1. From the checkout root with those packages available, run the following. Only synthetic tests mock telemetry.

```sh
set -euo pipefail
A="$PWD/artifacts/tc-overnight"
R="$A/reviews/chunks"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=""
export PYTHONPATH="$A/t:$A/checks${PYTHONPATH:+:$PYTHONPATH}"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
(cd "$A" && shasum -a 256 -c "$R/INPUTS.sha256")
python3.11 -B "$A/t/test_chunks.py" | diff -u "$R/test_chunks.stdout" -
python3.11 -B "$R/check.py" "$A" | diff -u "$R/stdout" -
```
