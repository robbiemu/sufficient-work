# Independent pre-run review of shared W4A8 measurement

**Verdict.** I support the combined state guard and the tiled completion guarantee for the registered dimensions, conditional on the stated numerical assumptions, enabled assertions and uninterrupted execution. This is a driver review with synthetic inputs. I inspected no model outcomes, used no measurement host and established no empirical coverage, timing advantage or inference result.

[Input hashes](INPUTS.sha256) are relative to `artifacts/tc-overnight`. The plan, `dyadic.py` and `frontier.py` match the preserved [numerical review](../quant/review.md). Its BF16, binary64 and exact integer assumptions still apply. I checked integration against that revision.

## What the driver measures

* The panel builder takes four validation rows per named subject in file order. The common encoder caps prompts at 64 tokens. For a causal FP32 evaluation with right padding, the hooks select the final answer cue for each prompt, save BF16 inputs, and verify equality within each reused bank. There are 96 banks for 168 projections. Products use the stored BF16 weights, two ordered groups of 32 columns and no modified downstream activations. Quantization of the activations is charged again on every projection.
* The first 14 task positions cover blocks 0 and 12. The 48 key/value maps have two tiles, and the 72 query/output/down maps have 14. **120 of 168** qualify by shape. The 48 gate/up maps have 76 tiles. Neither these larger tiled cases nor the row solvers have a shape-only completion guarantee.
* Each table stores two pairs (D1,D2) per row in units of `gcd × 2^unit`. Curve points use (D2,D1,mask). The first D2 and last D1 give the two separately attainable minima for each grouping. The all-zero and all-one masks are the fixed alternatives. Six budgets check infeasibility just below the minimum, both endpoints, midpoint and both baseline D2 values. After a cap, only the expected policy is queried. Its bound holds in expectation over shared copies.
* Compact tiled frontiers are emitted. For other completed curves, retain the integer table, solver revision and curve digests to reconstruct breakpoints and masks. A refusal records work already charged and no deterministic optimum. A hull check alone can miss a deleted unsupported point.

## Resource accounting

For `k ≤ 16` tiles and `n = 2^k`, each switch at most doubles the frontier. Tiled merges charge at most `2n−2` states. The exhaustive control reserves `2n−1` before the first merge. The joint charge is at most **262,141**. With at most `k+1` expected vertices and 64 spare slots, the control's three lists fit in **196,689** slots even at 16 tiles. The merge pair and later emitted copies each fit under this bound. The row solver receives the residual work and slots after retained tile output and a metadata margin.

The check intercepts actual transitions and verifies the guard before entry. A 961-row table with one power-of-two switch per tile realizes all 65,536 points and the full expansion bound. With 17 tiles and a 15-state limit, the tiled refusal spends 12 and the row refusal spends 2. A separate test triggers both resident limits. For the prior 4,864-row example, a reduced allowance of 65,269 charged 65,210 tiled and 36 row states. Under the production ceiling, prefix sums predict refusal after 4,859 row merges with 49,986,350 states charged and 15,768 needed next. I did not run 50 million expansions.

One boundary outside the registered limits remains. `compare([[(1,0),(0,1)]], work=3)` reserves the entire allowance for the control. The tile merge refuses, then the mandatory comparison raises `AssertionError`. Arbitrarily small custom budgets are unsupported.

## Reporting conditions

* Direct fixed products have separate `absmax_s` and `clipped_s` components sharing activation and exact-target work. These include quantizer checks. `cost_s` includes table assembly. `group_s` includes both fixed table totals. `deterministic_s` includes sorting, fused merge/pruning and polling. The driver separates exhaustive search, comparison, curve verification, witness checks and aggregate query time. It cannot isolate pure pruning, standalone baseline totals or per-policy query times.
* Logical payload is `m(4d+16)+64(8d+16)` bits per projection. Policy retention, replay files and padding are separate. Point slots bound live frontier entries. Linux `peak_kib` is process high-water RSS. Retain stdout for compressed bytes, digests, storage verification and wall time.
* Use one unchanged receipt directory and the locked single-worker wrapper. A forced guard runs before cost construction and again before the exclusive reservation preceding solver entry. In synthetic I/O, existing output and interrupted reservations both prevented retries. Count interrupted work externally. The launcher must check staged source hashes, validate the pilot before continuing, and enforce the cumulative 2.5-hour limit and 09:50 UTC stop. The driver accepts arbitrary starting positions and output paths.

## Replay

Python 3.11.15, NumPy 2.3.5, PyTorch 2.12.1 and safetensors 0.8.0. From the project root with `R` set to this review's absolute directory, run

```sh
set -o pipefail
A=artifacts/tc-overnight
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$A/t:$A/checks:$A/shared${PYTHONPATH:+:$PYTHONPATH}"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
(cd "$A" && shasum -a 256 -c "$R/INPUTS.sha256")
python3.11 -B "$A/shared/test_measurement.py" | diff -u "$R/test_measurement.stdout" -
python3.11 -B "$R/check.py" "$A" | diff -u "$R/stdout" -
```

Both replays passed. The independent check uses seed 20261224, enumerates both widths for 60 sparse tables, rebuilds hulls and probes by exact chords, and checks masks and digests. It uses synthetic safetensors and activation files with mocked staging, preparation and guard calls. Real capture provenance and every issued table still need separate verification.

