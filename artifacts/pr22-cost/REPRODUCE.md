# Replaying the calibration study

## From the repository

The first route needs no model, network, monitoring utility or accelerator. Run at the repository root with an ordinary CPython 3.11 or 3.12 interpreter, assertions enabled. The second route adds NumPy, C++17 and a Unix shared-library loader. The third checks the mathematical decision rules using Lean 4.36.0 and the bundled library.

```sh
A=artifacts/pr22-cost
PYTHON=python3.11 bash "$A/verify.sh" --receipts-only
PYTHON=python3 bash "$A/verify.sh"
python3.11 -SB "$A/verify_proofs.py"
```

[verify_proofs.py](verify_proofs.py) runs all five clean proof checks. To isolate a package, append `loss`, `wide`, `thresholds`, `rectangle` or `menu`. Each command requires the named declarations, the local fixture replay and only permitted axiom dependencies. The [negative tests](test_proofs.py) cover missing reports, duplicates and unapproved dependencies. See the [exact statement links](../../docs/tc-manuscripts.md#calibration) for each claim.

[verify.sh](verify.sh) checks the study manifest and all five Lean manifests, stages the source bundle in a fresh temporary directory and recovers the arithmetic choices from the development trials. It replays every primary trial, the separate two-model pilot, the [stronger 7B comparison](wide/width-test.md) and the [65-position menu](menu/plan.md). It matches each completed comparison layer to a worker log and compares the regenerated [primary](RESULTS.md), [wider-product](wide/RESULTS.md) and [menu](menu/RESULTS.md) tables byte for byte. The [reuse sensitivity](reuse.md) is also regenerated. The longer route exercises the kernels on constructed inputs with portable integer products. The [loss enclosure guide](lean/README.md) and [wide-digit guide](wide/lean/README.md) identify the axiom checks and fixture comparisons. The [threshold](thresholds/lean/README.md), [loss interval](rectangle/lean/README.md) and [relative budget](menu/lean/README.md) proofs each have an independent integer oracle. The verifiers use fresh temporary directories. [The native replay](wide/test_shared.py) uses all five of its signed fixtures, including the one that detects a reversed sign. Temporary build and report paths are printed by the verifiers.

[Two 7B examples](examples.py) check an erroneous floating-point refusal by direct enumeration and show why the two screens behave differently on a wide layer. [replay.py](replay.py) checks source identities, admissions, layout, the old floor and witness, the loss table packets and all reported frontier knots. The [independent search](check_frontier.py) uses exhaustive masks after eliminating fixed choices or a different dynamic program. [transcript.py](transcript.py) reconstructs method order, product requests, cell commitments and enclosures, ties, fallback, cache hits and serialized answers. The recorded table allows checking whether an interval contains the exact cell. Regenerating the exact cell from its model and prompts takes the separate route below. Replay verifies the decision record. Only a new measurement can assess a different machine's elapsed times.

[The sign check](check_signs.py) reconstructs each signed packet and its complementary representation. It verifies every budget knot under both unsigned priorities on these saved inputs, then includes an independent single-tile tie where the priorities disagree. Run `python3.11 -SB "$A/check_signs.py"` to isolate this step. The longer replay also runs [both sign choices](wide/test_signs.py) for the original product and the decoded product, including cases where rounding changes a positive dot into a negative one.

For a smaller inspection after the integrity check, these commands select the 26 comparison layers of the large refresh. The second prints integer clocks for every prefix, layer and projection family, including the separate [charge for activation preparation shared across prefixes](prefix.py). The other commands test the earlier-budget sensitivity, the additional arithmetic control and all three models' menus.

```sh
python3.11 -SB "$A/replay.py" --model qwen7 --split refresh --stage hold
python3.11 -SB "$A/analyze.py" --model qwen7 --split refresh --stage hold --jsonl detail
python3.11 -SB "$A/reuse.py" | cmp "$A/reuse.md" -
python3.11 -SB "$A/wide/replay_width.py"
python3.11 -SB "$A/wide/report_width.py" | cmp "$A/wide/RESULTS.md" -
python3.11 -SB "$A/menu/report_menu.py" | cmp "$A/menu/RESULTS.md" -
```

To inspect the two development cases from the paper, replay their complete layer decisions and then the short examples.

```sh
python3.11 -SB "$A/replay.py" --model qwen7 --split refresh --stage dev
python3.11 -SB "$A/examples.py"
```

## From the checkpoints

This is a separate measurement requiring authorized compute, fresh private storage and its own budget. The dates and ceilings in [ledger.py](ledger.py) validate the archived study. They are specific to that run. Keep new outputs apart. Do not edit a receipt or reuse its timings.

### Source and environment

1. From the checkout run `python3.11 -SB "$A/stage.py" "$WORK"` for a **new** absolute directory. [stage.py](stage.py) copies the source files, 168 pinned Qwen packets and ten historical diagnostics. It omits the measured trials and the chosen [routes](routes.json). Retain access to the checkout for offline replay.
2. The worker was Linux AArch64 with Arm i8mm, g++ 13.3.0, Python 3.12, CPU PyTorch 2.11.0, NumPy 2.2.6, Transformers 5.14.1, tokenizers 0.22.2, safetensors 0.8.0, PyArrow 24.0.0 and regex 2026.7.19. The relevant forward sources and BLAS identities are in [the capture](receipts/qwen7-prior-8.json) and [the diagnostic](receipts/diagnostic-6.json). Supply an isolated matching CPU environment on PATH. The study reused installed CPU dependencies and used [compat.py](../tc-followup/worker/compat.py) for the last two wheels. No remote model code. [build.py](build.py) records the compiler arguments and binary hashes. BLAS behavior and BF16 captures can depend on the environment. A failed identity or arithmetic check stops comparison.
3. Set `INPUT` to a read-only directory whose `checkpoint/` contains the six files listed in [night_data.py](../tc-overnight/t/night_data.py) for [Qwen2.5-0.5B](https://huggingface.co/Qwen/Qwen2.5-0.5B/tree/060db6499f32faf8b98477b0a26969ef7d8b9987). Supply [MMLU validation and Pythia](prepare.py) and [Qwen2.5-7B](qwen7.json) in the staged inputs. The two verification scripts below also accept `--download` during separately authorized public staging. All model loads are local. The streamed 7B shards must be private regular files with a single link.
4. Work from `$WORK` with a restrictive umask. Export both `INPUT` and `JOB_STOP_UTC` (an authorized hard stop in Unix seconds). The [guard](../tc-overnight/checks/night_guard.py) needs the Linux memory and pressure interfaces, load average and GPU telemetry through `nvidia-smi` even for a CPU job. The launcher needs Bash, GNU `timeout` and `date`, `flock`, `taskset` and `nice`. The [wrapper](one_cpu16.sh) fixes thread counts, priority, offline caches, lock and address limit. Run exactly one bounded job at a time. A failed guard is a stop. Check remaining time and capacity before any continuation.

### Order and arguments

The left column gives the job name recognized by the [ledger](ledger.py). The rest of each row lists the Python script and arguments. For example, with `LIMIT` in seconds inside the remaining allowance, the first row means `bash scripts/run.sh inputs01 "$LIMIT" taskset -c 6 python -B scripts/prepare.py`. Use that wrapper for every row. It retains the operator logs and return code. Replace the initial `M` in a name by `q`, `p` or `l` for `qwen`, `pythia` or `qwen7` respectively. For example, `Msrh01` for the larger Qwen becomes `lsrh01`.

A permitted resume keeps the original input and attempt number. For an interrupted `stream_capture.py` add `--resume` as described in the [streaming notes](stream.md). For capture jobs, preserve the whole original name and append `a`, `b` and so on. For the remaining jobs increment the last two digits. This keeps the first and replicate captures on separate bills.

The [archived costs](RESULTS.md#worker-ledger) include all interruptions. The four historical small captures predated the memory change and affinity selection. For their original configuration the corresponding prefix was `bash scripts/one_cpu.sh LIMIT python -B` inside a logging wrapper, using the original 8 GiB ceiling. The subsequent 7B comparison and all timings use [16 GiB](memory.md).

```text
inputs01         scripts/prepare.py
qprior01         scripts/capture.py qwen prior 1
qrefresh01       scripts/capture.py qwen refresh 1
pprior01         scripts/capture.py pythia prior 1
prefresh01       scripts/capture.py pythia refresh 1
largeinputs01    scripts/larger_inputs.py
streamtest05     scripts/stream_capture.py qwen prior 94 --check-prior
pinnedprior1     scripts/stream_capture.py qwen7 prior 8
pinnedprior2     scripts/stream_capture.py qwen7 prior 9
pinnedrefresh1   scripts/stream_capture.py qwen7 refresh 8
pinnedrefresh2   scripts/stream_capture.py qwen7 refresh 9
admission01      scripts/admission.py
build01          scripts/build.py
toy01            scripts/test_service.py bins/products.so --i8mm
```

The [streaming notes](stream.md) describe recovery. Admission preserves the failed overlap check and requires both repetitions of both large populations to agree, including the comparison with the archived 16 GiB reference. It also checks the 96 small reference banks. A new backend that fails this gate needs a separate evaluation. The saved diagnostics start no failed historical job.

For each `MODEL` in `qwen`, `pythia`, `qwen7`, run both rows before fitting any control to a comparison layer.

```text
Modev01          scripts/oracle.py MODEL prior dev
Mpilot01         scripts/pilot.py MODEL
```

From the checkout run `python3.11 -SB "$A/choose.py" "$WORK/receipts" "$WORK/scripts/routes.json"` using the new receipts. With separate hosts, make a verified copy of the receipts for that check and return only the resulting file to the worker. Supply the chosen model's `ROUTE` below. Here all three chose `repair`. An expanded Gram that passes the competitiveness test would require a fresh design.

For each model take these argument lists once. This is a dependency order. The ledger gives the actual order and interruptions. `dev` comprises layers 0 and half depth. `hold` comprises all other layers.

```text
Mapd01           scripts/previous.py MODEL dev ROUTE
Maph01           scripts/previous.py MODEL hold ROUTE
Mord01           scripts/oracle.py MODEL refresh dev
Moph01           scripts/oracle.py MODEL prior hold
Morh01           scripts/oracle.py MODEL refresh hold
Msrd01           scripts/study.py MODEL refresh dev ROUTE
Msrh01           scripts/study.py MODEL refresh hold ROUTE
Mspd01           scripts/study.py MODEL prior dev ROUTE
Msph01           scripts/study.py MODEL prior hold ROUTE
```

Each ordinary ceiling is a function only of the previous minimum in [previous.py](previous.py). [oracle.py](oracle.py) computes a check target. The service receives its own inputs and ceilings. The subsequent knot probes use the independent frontier. An interrupted study resumes with the same arguments and a new wrapper name. [trial_log.py](trial_log.py) authenticates a previously completed visit before restoring it. Never select between completed repetitions.

The [separate pilot](fused.md) used the small refresh development sets only, after their main comparisons. The dispatcher enforces the joint gate in [replay_paired.py](replay_paired.py). The worker does not enforce the scale-up rule by itself. First replay the two small measurements. The Pythia result stopped this pilot before the larger model. The original 7B comparison proceeded independently.

```text
fbuild01         scripts/paired.py build
fdevq01          scripts/paired.py qwen
fdevp01          scripts/paired.py pythia
```

### Retrospective 7B comparison

The width experiment requires `repair` on Qwen2.5-7B. If the fresh pilot picked `compact`, retain that result and stop this extension. After completing the primary measurements and checking the original refresh, use the [fixed comparison](wide/width-test.md) and the two argument lists below, in order. Keep all earlier guards and use the same private inputs and binaries. Use separate wrapper names of the form `lwcheck01` and `lwrun01`. A fresh [source bundle](stage.py) includes these scripts from the start. The original worker received them only after finishing the main study.

```text
lwcheck01        scripts/wide_trial.py check
lwrun01          scripts/wide_trial.py compare
```

The [time limit](wide/width-test.md) includes the check and all stopped jobs. The [worker](wide/wide_trial.py) preserves completed arms in a separate journal. After interruption reissue the pending command with a fresh wrapper name. A terminal search cap is a saved unknown and ends the comparison. The [measurement note](wide/arithmetic.md#measurement-boundary) explains what disposal includes. The offline replay checks all 26 new layer receipts against the primary sources, original cell tables, previous ceilings and method decisions. A new input capture beyond this comparison would require a separate registration.

### One visit per projection

The complete menu comparison requires `repair` on all three checkpoints. If the new selection differs, stop this extension. After the 7B comparison and replay, keep the admitted inputs and the same digit check. The [relative-budget comparison](menu/plan.md) uses the 22, 10 and 26 comparison layers of the three refreshed models respectively. It reuses their captures, with no additional forward passes. The original study added `menu-plan.md`, `box.py`, `menu_rules.py` and `menu_trial.py` to the worker at this point. The new bundle includes all four. Use the same wrapper with names of the form `qmenu01`, `pmenu01`, `lmenu01` and increasing suffixes on guard restarts.

```text
qmenu01          scripts/menu_trial.py qwen
pmenu01          scripts/menu_trial.py pythia
lmenu01          scripts/menu_trial.py qwen7
```

The [worker](menu/menu_trial.py) saves each completed method and order, including the release of the projection state. A guard interruption permits a resume from the saved journal. A terminal record ends that comparison. The additional limits were 2,400 seconds across the small models and 7,800 seconds on 7B, both inside the overall allowances. The [numerical replay](menu/replay_menu.py) recomputes the reference from the exact curve and the emitted mask bytes from the actions, interval cells and fallback records. It also checks order, checksums, work limits and accounting.

### Independent recovery

Export only the numerical `receipts/` and a sanitized summary from `python3 -IB scripts/worker_log.py`. Save that summary as `$WORK/worker.json`. Verify the transferred files by SHA-256. Keep private logs, prompts, weight files, activations, compiled kernels and trial journals off the publication path. The stored [worker.json](worker.json) identifies nonoverlapping attempts by time and name, including all nonzero exits. For the original study `q/p/l` stand for the three models in order, `a/o/s` stand for previous minimum, oracle or comparison, `p/r` for population, and `d/h` for layer set. [ledger.py](ledger.py) handles preparation, pilots and retries separately.

On separate hosts, stage the same checkout locally in another **new** directory with `stage.py`. Use that directory as `$WORK` below. Copy the fresh `scripts/routes.json`, verified `receipts/` and `worker.json` there. The ten historical diagnostics should already be byte-identical. Run only the checks corresponding to completed comparisons. The main replay must pass before interpreting clocks.

For an independently authorized measurement starting at or after 12:00 UTC on 28 December 2026, pass the same `JOB_STOP_UTC` that the worker used, in Unix seconds, to the last two offline checks. The [ledger](ledger.py) accepts `--fresh-stop-utc` only for a separate future log outside this study directory. The bundled log and copies of it keep their original deadline. The checks retain the study's upper limits of 7,200 seconds for small and shared work and 34,200 for 7B, including the separate 7,800-second width limit and both menu limits. Enforce any tighter approved budget throughout the run. This offline option has no effect on worker limits or live jobs. Clean up private staging only after checking ownership, scope, no live job and verified recovery.

```sh
python3.11 -SB "$A/replay.py" --root "$WORK/receipts" --plan "$WORK/scripts"
python3.11 -SB "$A/replay_paired.py" --root "$WORK/receipts" --plan "$WORK/scripts"
python3.11 -SB "$A/analyze.py" --root "$WORK/receipts"
python3.11 -SB "$A/wide/replay_width.py" --root "$WORK/receipts" --plan "$WORK/scripts" --log "$WORK/worker.json" --fresh-stop-utc "$JOB_STOP_UTC"
python3.11 -SB "$A/menu/replay_menu.py" --root "$WORK/receipts" --plan "$WORK/scripts" --logfile "$WORK/worker.json" --fresh-stop-utc "$JOB_STOP_UTC"
```
