# Verification and replay

Run from the root of `robbiemu/sufficient-work`, based on [43ba6a4](https://github.com/robbiemu/sufficient-work/commit/43ba6a4221b72b403f44703509f686729da84f02). Use an assertion-enabled Python. All reports are for layer 17 and KV group 0, with query heads 0–3 of SmolLM3-3B.

## Start with the deposit

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic
python3 -B "$P/verify.py" --report-only
~~~

This path needs Python 3.9 or newer and only the standard library. It checks [SHA-256 digests](SHA256SUMS), the 24 native checkpoints, every dense-output digest, the [independent K3 and publication ledger](review/criterion-mass/README.md), the [history](review/walk/review.md) and [source](review/walk/source.md) ledgers, the [p95 figure](p95.svg), all seven result tables and the compressed per-call records. The [primary](evidence/walk/summary.json), [ordinary-mass](evidence/mass/summary.json), [source](evidence/source/summary.json) and [lookahead](evidence/prefetch/summary.json) summaries contain the original uncompressed JSONL hashes. The deposited rows carry SHA-256 hashes of the final FP32 words. Verifying those against dense attention requires the input archives.

For all numerical steps the CPU replay environment was CPython 3.12.10 and NumPy 2.5.5, with one numerical thread per process. The published measurements ran on Spark CPU, Linux aarch64. Install the pinned NumPy in an isolated interpreter and let `Y` name that executable. Use process parallelism for separate histories. The inherited gate sets a module-global risk schedule, so calls within a process must be serialized.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$Y" -B "$P/verify.py" --fixtures-only
"$Y" -B "$P/verify.py" --large-tie
~~~

The [independent K3 fixtures](review/criterion-mass/README.md#small-counterexamples-and-recovery) exercise saturation and late recovery. The [retained-range boundary](review/criterion/README.md) compares two large pre-mark plans from repeated short endpoints without allocating a large cache. The synthetic checks cover finite inversion and exact two-band laws, rounding ties, entropy and range exits, split addresses, five early and armed terminal gates, positive and negative shifted scores, cold geometry, the dyadic merge, K3 boundaries and dense recovery. `--large-tie` includes the 131,072-row midpoint witness. The two `max_error` diagnostic norms in the synthetic terminal examples tolerate an absolute host BLAS difference below \(10^{-17}\). All other compared fields, including the word hashes, must agree exactly.

The [publication regression](check_publication.py) tests one-row appends before and after the first seal, extreme finite BF16 values, a missing phase and failed key publication. It checks the real layout at five page doublings by address arithmetic. A separate 2,112-row test moves the transitions to smaller lengths. At eight checkpoints it compares a carried writer with a fresh construction, including their packed records, issued outputs, K3 continuations and charges for each query. It checks all twelve phases against native integer dots at the node and both string depths. The two old-key rereads of 98,304 and 196,608 B belong to this scaled fixture. [Expected checks](evidence/publication-checks.json)

## Native operands and exact score checks

Use the six staged cases under `$RAW/{pg19,ruler}-{16384,32768,65536}/`. Each requires the published `manifest.json` and `layer_17.npz`, with no renaming of an incompatible backend capture. [Preparation and staging](../../../rolling-generalization/capture/README.md) · [Published manifests](../../../rolling-generalization/capture-manifests/raw/smollm3/) · [Loader](inputs.py)

The loader checks both files, operand byte order, every Q/K/V digest and query position before selecting the four heads. The published captures are Metal trajectories. CUDA and Metal can differ at the word level. The six runs here used authenticated original files. The calibration and single nested trajectory below use CUDA separately. The repo includes sufficient compact records to audit the arithmetic of the reported bills. It omits the private replay copies of large operand archives, model weights and source texts.

Build [the inherited independent MPFR routine](../review/grants/weights.c) with MPFR and GMP development headers on a 64-bit-long platform. The Spark used MPFR 4.2.1. Let `OUT` be a fresh writable directory, `RAW` the above raw directory and `NEST` the folder containing `nested.npz` and `nested.json`. Replace compiler include and library paths for a local installation if necessary.

~~~sh
mkdir -p "$OUT"
MPFR="$OUT/weights.so"
cc -O2 -fPIC -shared "$P/../review/grants/weights.c" -o "$MPFR" -lmpfr -lgmp
"$Y" -B "$P/replay_paid.py" "$RAW" "$OUT/first" --mpfr "$MPFR" --offsets 127
"$Y" -B "$P/replay_paid.py" "$RAW" "$OUT/second" --mpfr "$MPFR" --offsets 255
"$Y" -B "$P/verify.py" --raw "$RAW" --mpfr "$MPFR"
~~~

The first two commands in the replay use the physical writer from the cold start through every intervening position. The two joint byte totals should be **2,800,256** and **3,060,992**. The last command reruns both primary and both K3 calls and compares the full JSON objects on the pinned CPU backend. The reference clock uses seed `2026121117 + visible − 65216`. It is reused across histories at the same absolute position. The observations are paired and correlated.

## Additional tapes at the interiors

The [seed sensitivity check](check_repeats.py) holds the bank, writer, phases, thresholds and stopping rules fixed. At each of 127 and 255 it adds \(j\,2^{20}\) to the primary seed for \(j=1,\ldots,32\). Each run gets empty query staging. The full-tape observer checks every reached mask, first entry, stop and candidate word, recomputes the margins against matched split, and checks the emitted vectors against the original MPFR weight intervals. A whole skip excludes the retained sink. The extra calls use only two distinct queries. Their results stay separate from all history totals and percentiles.

~~~sh
"$Y" -B "$P/check_repeats.py" --raw "$RAW" --mpfr "$MPFR" --out "$OUT/replicates"
~~~

The output files must be new. The command compares both files byte for byte with the [stored diagnostics](evidence/replicates/). To run the two checks in separate processes supply `--offsets 127` and `--offsets 255` respectively. Without arguments the script checks the stored rows and prints the savings ranges. That quick check requires no operands.

## The older support test

[The original five-check grant](../native-grants/README.md) uses a different archive clock. The historical calculation requires the archived mark digest, including the old Darwin libm result. Generate these two arrays on compatible Darwin CPU or supply verified copies. No Metal work is needed for the tape generation. Enable the same one-thread settings as above. At 127 the Linux recomputation changed 8,958 words, so a mismatch stops the script.

~~~sh
for t in 127 255
do
  "$Y" -B "$P/support.py" "$RAW" "$OUT/unused" --offset "$t" --save-tape "$OUT/inherited-$t.npy"
done
~~~

Then copy the frozen tapes to the replay host if necessary.

~~~sh
for t in 127 255
do
  "$Y" -B "$P/support.py" "$RAW" "$OUT/support-$t.json" --offset "$t" --tape "$OUT/inherited-$t.npy"
  "$Y" -B "$P/prototype.py" "$RAW" "$OUT/prototypes-$t.json" --offset "$t" \
      --widths 4 8 16 32 64 128 --counts 1 2 4 --tape "$OUT/inherited-$t.npy"
  cmp "$OUT/support-$t.json" "$P/evidence/support-$t.json"
  cmp "$OUT/prototypes-$t.json" "$P/evidence/prototypes-$t.json"
done
"$Y" -B "$P/check_split.py" --archive "$RAW/pg19-65536/layer_17.npz" \
    --tape "$OUT/inherited-127.npy" > "$OUT/historical-split-127.json"
cmp "$OUT/historical-split-127.json" "$P/evidence/historical-split-127.json"
~~~

The [hull audit](review/hull/review.md) and [second independent check](review/frontier/review.md) include the variable-frontier recurrence, per-interval dual checks, grouping boundary and receipt hashes. Their historical code revisions are explicit. The current matched control adds rolling-publication state while preserving the historical one-shot split receipt.

## Complete walks and separate diagnostics

The following commands replay every call, including retained work and all dense exits. They are much slower than validating the deposit. `lifecycle.py` maintains live writer and split state within each run. `--compare` compares the complete scheduled JSON objects, not just their aggregates. The extra K3 pass, paired source control and lookahead experiment rerun the same primary policy separately. The source control can be split into windows because each job constructs the same prefix from the beginning and pays every intervening seal. Its reported lifecycle uses the original uninterrupted writer ledger once.

~~~sh
for c in pg19-16384 ruler-16384 pg19-32768 ruler-32768 pg19-65536 ruler-65536
do
  "$Y" -B "$P/lifecycle.py" "$RAW" "$OUT/walk" --case "$c" --mpfr "$MPFR" --compare "$P/evidence"
  "$Y" -B "$P/mass_walk.py" "$RAW" "$OUT/mass" --case "$c" --mpfr "$MPFR"
  "$Y" -B "$P/deferred_replay.py" "$RAW" "$OUT/source" --case "$c"
  "$Y" -B "$P/prefetch.py" "$RAW" "$OUT/prefetch" --case "$c"
done
"$Y" -B "$P/lifecycle.py" "$NEST" "$OUT/walk" --case nested --mpfr "$MPFR"
"$Y" -B "$P/mass_walk.py" "$NEST" "$OUT/mass" --case nested --mpfr "$MPFR"
"$Y" -B "$P/prefetch.py" "$NEST" "$OUT/prefetch" --case nested
for start in 0 384 768
do
  "$Y" -B "$P/deferred_replay.py" "$NEST" "$OUT/source" --case nested --start "$start" --end "$((start+384))"
done
"$Y" -B "$P/aggregate.py" "$OUT/walk"
"$Y" -B "$P/aggregate_mass.py" "$OUT/mass" --primary "$OUT/walk"
"$Y" -B "$P/aggregate_source.py" "$OUT/source" --primary "$OUT/walk"
"$Y" -B "$P/aggregate_prefetch.py" "$OUT/prefetch" --primary "$OUT/walk" --source "$OUT/source"
"$Y" -B "$P/lifecycle.py" "$NEST" "$OUT/nested-detail" --case nested --mpfr "$MPFR" --scheduled
"$Y" -B "$P/publications.py" "$OUT/nested-detail"
"$Y" -B "$P/tables.py" --check
"$Y" -B "$P/p95.py" --check
"$Y" -B "$P/check_accumulator.py" "$RAW" "$NEST" > "$OUT/accumulator.json"
"$Y" -B "$P/check_fallbacks.py" "$RAW" "$NEST" "$OUT/walk" "$MPFR" > "$OUT/dense-words.json"
"$Y" -B "$P/check_optimum.py" "$RAW" "$MPFR" > "$OUT/optimum.json"
for name in accumulator dense-words optimum
do
  cmp "$OUT/$name.json" "$P/evidence/$name.json"
done
~~~

The scheduled nested check repeats publication from the cold start and reconstructs the twelve full checkpoints. Their compact query rows and both final writer ledgers must agree with the uninterrupted run. The standard-library check compares all 388 seal records and separates initial build, subsequent appends and later index traffic.

Each aggregator accepts `--export NEW_FOLDER` to create a new deposit for inspection. The default invocation requires equality with the checked-in summary, including the original uncompressed row digests. The lookahead checker authenticates each packed demand mask against the original ordered line hash. It reconstructs the union, including unused prefetches, before computing costs by both target call and launch call. The numerical cross-check uses the independent [MPFR score observer](audit_paid.py), [matched split](split_control.py), input hashes, every reached event, and the final FP32 words. The guard and observer are intentionally separate capabilities. Reading the full population or filling the dormant tail of a tape is forbidden in the issuing path.

The [current independent wide-dot output](evidence/wide_proof.json) and [earlier audit receipt](review/reader/wide_proof.json) differ in one provenance field. The summary script `aggregate.py` changed after the observer audit. `verify.py` checks the current source digest and requires equality of every other field. The arithmetic, words, addresses and two exceptional prefixes are unchanged. [Observer commands](review/reader/observer.md#reproduction)

## Reconstructing the optional CUDA inputs

The [bank](prefill-bank.bin) is already frozen. The following optional commands document its provenance and reconstruct the separate nested trajectory. They require the pinned SmolLM3 snapshot, prepared input IDs from the [native capture protocol](../../../rolling-generalization/capture/README.md), MLX 0.32.5 with mlx-cuda-13 0.32.5 on the GB10, NumPy 2.5.5, and Tokenizers 0.23.3 for text preparation. Use a CUDA host with sufficient free memory. `MODEL` points at the checkpoint directory, `PREFILL` is the PG-19 64K prefill NPY and `BOOK` is the original UTF-8 PG-19 55871 source file. Use `NEST` as a fresh destination.

~~~sh
"$Y" -B "$P/spark_control.py" "$MODEL" "$PREFILL" "$OUT/control.npz"
"$Y" -B "$P/calibrate.py" "$OUT/control.npz" "$OUT/bank.bin" "$OUT/calibration.json"
cmp "$OUT/bank.bin" "$P/prefill-bank.bin"
cmp "$OUT/calibration.json" "$P/calibration.json"
"$Y" -B "$P/nested_inputs.py" "$BOOK" "$MODEL/tokenizer.json" "$OUT/stream.npy"
"$Y" -B "$P/capture_nested.py" "$MODEL" "$OUT/stream.npy" "$NEST"
cmp "$NEST/nested.json" "$P/evidence/nested.json"
~~~

The calibration archive keeps a teacher-forced shape with 128 appended IDs for a backend control. The fit opens only its first 65,024 key rows, replacing the paid sink by row one, and 4,068 prefill queries per head at stride 16. It trains no field on a decode query, key or value. The PG-19 64K text is development data. [Refit from stripped operands](review/reader/refit.py) checks this separation. Factorizations can depend on the host BLAS. A replay of the evidence should load the published bank if an independent refit differs.

The nested capture reads 64,320 consecutive source IDs and interleaves three greedy 384-token continuations. Each subsequent text block attends to the earlier generated tokens. [Its receipt](evidence/nested.json) pins the three Q windows and K and V prefixes. It verifies old K and V words byte-for-byte after extending the actual cache. Its endpoints 16,320, 32,704 and 65,472 stay within the native 65,536 context. The six separate Metal histories are never concatenated into this run.
