# Replaying the overnight work

Use a checkout of the draft branch at the revision under review. See [publication notes](verification.md#publication-on-25-december) for the preserved research snapshot and index changes. The [overnight file manifest](SHA256SUMS) uses this directory as its root. The [previous continuation manifest](../tc-decision-sprint/SHA256SUMS) uses the project root. Keep both directories in place alongside the local drafts, records, scripts and Lean sources. Several review pins refer to the previous work or the project records.

## Fast local checks

Start from the **project root**. These commands do not load a model. Use an environment with CPython 3.11 and assertions enabled. The Python checks use only the standard library and assume a complete checkout. The last command invokes the system hash utility.

~~~sh
set -euo pipefail
N=artifacts/tc-overnight
D=artifacts/tc-decision-sprint
python3.11 -B "$N/checks/replay.py" hashes
python3.11 -B "$N/checks/evidence.py"
python3.11 -B "$N/shared/theory/check_one_bit_moments.py"
python3.11 -B "$N/shared/theory/check_forced_budgets.py"
python3.11 -B "$N/shared/theory/check_moment_budgets.py"
shasum -a 256 -c "$D/SHA256SUMS"
~~~

The [original 18-file CLI intake](../tc-decision-sprint/intake.sha256) belongs to the preserved **original CLI checkout**. Verify it from that directory with the absolute manifest path. Do not apply it to the later working files. [Original continuation replay](../tc-decision-sprint/replay.md) gives the previous clean Lean build, exact arithmetic, receipt and implementation checks. The CLI source bundle and event log are separate from the results. The final recheck saved [the clean build and axiom transcript](checks/earlier-lean.log) and [the offline verifier output](checks/earlier-offline.log). Component times printed by the offline verifier refer to historical receipts.

## Reconstruct the local review copy

To avoid dependencies on the rest of the worktree, [copy_for_review.py](checks/copy_for_review.py) checks both research manifests plus [28 original base files](checks/base-files.sha256) and [four result records](checks/publication.sha256), then copies just those files and their manifests to a **new** directory outside the checkout. Supply a destination under an existing private parent. For example, with Bash at the project root use

~~~sh
set -euo pipefail
P=$(mktemp -d)
python3.11 -B artifacts/tc-overnight/checks/copy_for_review.py "$P/review"
(
  cd "$P/review"
  python3.11 -B artifacts/tc-overnight/checks/replay.py all
)
~~~

This is a local replay subset without Git metadata. Navigation links into the wider project and some tools from the earlier sprint still need the full checkout. The example creates a disposable copy and leaves the original files untouched. Neither copying nor the offline replay accesses Spark.

## Answer a stored request

The following examples also need just Python 3.11. The first two compare a hard and an expected loss ceiling. The next two check the later row proof and a budget below the feasibility floor. The last two show that fusing consumers can cost feasibility.

~~~sh
(
  cd artifacts/tc-overnight
  python3.11 -B shared/budget.py 9 middle --policy tile
  python3.11 -B shared/budget.py 9 middle --policy tile-mean
  python3.11 -B shared/row_query.py 158 middle
  python3.11 -B shared/row_query.py 158 below
  python3.11 -B shared/bank_query.py b00_qkv middle
  python3.11 -B shared/bank_query.py b00_qkv middle --policy separate
)
~~~

The expected statuses are `optimal`, `optimal`, `optimal`, `infeasible`, `infeasible`, `optimal`. Replace `middle` by a rational or exact decimal in squared-error units. Tile and row mask bits refer to groups and individual outputs respectively. The original [table reader](shared/budget.py) and the [later single-query verifier](shared/row_query.py) have different evidence. The latter can prove points on the seven capped tables. An uncovered interval with a bracket has no matching converse yet. The [bank interface](shared/bank_query.py) concerns one bank. It does not promise a fully enumerated global deterministic staircase.

## Full local replay

The local verification environment used macOS arm64, CPython 3.11.15, NumPy 2.3.5, PyTorch 2.12.1 on CPU, a C++17 compiler supporting 128-bit integers, Bash, `diff` and `shasum`. Use Lean and Lake 4.36.0 with commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` on PATH. The Lean packages use the local distribution. Keep external Python dependencies visible and avoid other project paths shadowing modules. In particular, putting `t/theory` on the global module path can shadow the standard library's `signal`. No new packages are installed by the replay.

~~~sh
python3.11 -B artifacts/tc-overnight/checks/replay.py all
~~~

[The runner](checks/replay.py) accepts any of these suite names separately. It limits library and Lean threads, hides accelerators and requests offline loading. Run the full manifest check before executing scripts from a transferred copy. The manifest detects accidental changes. A separately trusted hash is needed to authenticate it.

| Suite | Checks | Limits |
|---|---|---|
| `hashes` | Digest and complete local file inventory except the manifest itself, Lake caches and Python bytecode | Fresh timings and the environment are external |
| `lean` | Six isolated targets, module replay, challenge statements and recorded verification transcripts | Written source, spectral and hardware claims outside the formal statements remain written |
| `theory` | Exact examples, sharpness witnesses, counterexamples, two compiled pilots, partial-index tests, slot and moment checks | Finite checks supplement the mathematical arguments |
| `controls` | Numerical and synthetic regressions on both branches, guard boundaries, private staging reconstruction | Tiny CPU examples do not replicate the full checkpoint |
| `studies` | Recompute the listed study JSON files byte for byte from retained receipts | Includes reprocessing recorded clocks, not retiming a worker |
| `reviews` | [Evidence verifier](checks/evidence.py) checks internal input and package manifests, then the listed reviewer and C4 programs and expected transcripts | Review prose, mathematical judgment and outside review cannot be executed by this harness |

The runner validates variable clocks, journal digest formats and cache-advice metadata on the relevant synthetic controls before comparing deterministic output. The underlying tests check the saved contents and reject corruption. The first line of each Lean transcript contains architecture information. The runner checks the version and compiler revision separately. Earlier gradient code is recovered for a historical hash by inserting the saved original aggregate fragment without overwriting the current program. Reviews are frozen at their stated inputs. The original solver review pinned three inputs. Its archived plan now has an adjacent navigation note linking to [the main training plan](plans/training.md). The three solver inputs retain their original digests. The [packaging notes](verification.md#publication-on-25-december) explain changes to other manifests.

### What was checked in Lean

* [Fixed stratified top-set pilot](t/pilot/README.md) and [sequential affine decisions](t/cutorder/README.md). The former is the 10-insider, 22-outsider recall rule. The 32-uniform Kendall result has its own counting argument.
* [Finite Pareto pruning and coverage](shared/lean/SharedPareto/Challenge.lean) and [cyclic grid coverage](shared/cyclic/README.md). Connecting the Python cost computation, measurements and storage conventions to the abstract hypotheses is separate.
* [Three one-bit fields](shared/word/README.md) and [the positive vector example](shared/positive/README.md) formalize particular nonattainment statements. The later arbitrary-budget, one-bit moment, and routing theorems are written with executable checks.

## How the worker evidence was obtained

**Historical reproduction instructions only.** There is no running job or live worker directory for this run. The offline commands above suffice to examine the evidence. A repeat of model acquisition or a large trace needs a fresh authorized window, the isolated Spark CPU worker and the same load protections. Leave inference and other worktrees alone. Do not move a blocked run onto the coordination host.

1. Use [the registered training and data specification](plans/training.md), [the two product populations](plans/shared.md) and the **saved** [bank and pilot draws](plans/draws.json). Never silently rerandomize. Prepare the three pinned MMLU files as `mmlu-dev.parquet`, `mmlu-test.parquet` and `mmlu-validation.parquet`. In the input builder's Python environment include PyArrow. Running `t/make_panels.py SOURCE OUTPUT` against the saved plans creates the private `data/panels.json`. Its expected digest and the six files under `$INPUT/checkpoint` are checked by [night_data.py](t/night_data.py). The model and raw datasets are external. The primary captured environment used Linux arm64 Python 3.12, PyTorch 2.11.0+cpu, NumPy 2.2.6 and Transformers 5.14.1 with the checkpoint tokenizer. [The log](plans/ledger.md) records the temporary dependency fix.
2. For inspection, `python3.11 -B artifacts/tc-overnight/checks/stage.py` validates the exact 64 script and descriptor entries from both metadata snapshots. Optional `--destination NEW_PATH` writes a private, **new** directory containing `scripts/` and empty `data/` and `receipt/`. It has no launch or transfer function. Use a private scratch root on the worker. The historical worker acquired scripts in phases, retained interim failure versions, and recorded two metadata snapshots. Do not run the known failed point driver in a repeat.
3. In that private root, with CPU Python on PATH, use read-only `INPUT`, a fresh absolute UTC epoch `JOB_STOP_UTC`, `umask 077` and exclusively [one_cpu.sh](checks/one_cpu.sh). The original wrapper had a separate clean preflight and low-priority guarded execution. The historical allocator settings were `MALLOC_ARENA_MAX=2`, `MALLOC_MMAP_THRESHOLD_=131072`, `MALLOC_TRIM_THRESHOLD_=131072`, `RAYON_NUM_THREADS=1` and `HF_ENABLE_PARALLEL_LOADING=false`. Each invocation had the form `bash scripts/one_cpu.sh LIMIT_SECONDS python -B scripts/DRIVER.py ARGS`. Allocate new output and log files under `receipt/`. Stop on missing headroom or exhausted stage limits. Keep the per-attempt guard logs, all failures and refusal counts. The prior timestamp has expired.
4. Check [explicit gradients](t/verify_gradient.py) with `--output` and [the selected-update tape](t/verify_tape.py) with a destination path. Execute [development](t/night_panel.py) on indices 0–4 and audit on 0–25 before the `seal` stage. A subject range uses `STAGE --first INDEX --count COUNT`. Run the complete audit before opening final results. Use a fresh output root and the stored input and source checks for resumes. The audit transitioned from [paired recovery](t/night_resume.py) at 0–9 through [in-process](t/night_current.py) at 10–22 to [factor digests](t/night_exact.py) at 23–25. For a new run use the checked query revision, retain the guard and disclose the driver change. For final subjects 0–25 use [the layer wrapper](t/night_layers.py) or [its post-save advice version](t/night_advice.py) in order. Preserve the paid factors for [the four-query control](t/night_four_advice.py) only under the [retention plan](plans/reuse.md). The two [timing rotations](t/night_deploy.py) used `--rotation 0` and `--rotation 1` on the first eight audit subjects with the same range flags. [The mixture control](t/night_mixture.py) has its own [contract](plans/selection-supplement.md).
5. [Capture](shared/capture_shared.py) collects the answer-cue activation banks. The original private `data/activations.npz` hash is in [the capture receipt](shared/tables/capture.json). [Table construction](shared/measure_shared.py) used `--first 0 --count 14`, `--first 14 --count 77` and `--first 91 --count 77` with respective outputs `quant01.out`, `quant02.out` and `quant03.out`. Each fixed-range call retains reservations and the raw loss tables for the chosen projections. Follow the separate [midpoint](plans/midpoint.md), [transforms](plans/shear.md), [private menus](plans/private-menus.md), [rates](plans/wire-frontier.md) and [stack](plans/fused.md) plans for later questions. The corrected stack point driver is [measure_point_checked.py](shared/measure_point_checked.py).
6. Certain follow-up drivers deliberately pin the **historical** receipt bytes, including timings. A fresh measurement is a new evidence revision. Do not substitute its clocks into this archive, claim hash identity or bypass a failed pin. Use [the local tables](shared/tables/), the saved [midpoint proofs](shared/midpoints/) and the original [fusion receipts](shared/fused/) for exact historical reproduction. Record and review any new pins separately. Recheck costs, outcomes and omissions before comparing. [The resource report](reports/resources.md) explains what was charged and cleaned up.
