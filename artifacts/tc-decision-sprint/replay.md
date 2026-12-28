# Reproducing the T and C checks

Start at the repository root of the [handoff revision](SHA256SUMS). Prefer the offline checks before spending time on capture or timings. A complete rerun requires access to the pinned model and traces. The receipts are small. Neither the model nor the original NPZ files are included. Each JSONL row represents a panel or witness as specified by its driver. The historical measurements are single-worker Spark CPU results. The commands below group related phases for replay. They are not a request to repeat the campaign.

## Offline checks

Python 3.11+ with assertions enabled. Run the local blocks in one Bash session. The first block creates a temporary build directory. The first ledger check uses the standard library only. The second includes the first, uses NumPy for the additional checks, replays the saved ledgers, checks the later receipts against their stored text and runs the independent dimension controls. It does not regenerate the underlying logits, Gram matrices, timing samples or large determinants. See [offline output](offline-checks.log). The [guide check](replay-guard.py) parses the shell blocks and simulates the resource guard locally with valid, busy and missing readings.

~~~sh
set -euo pipefail
D=artifacts/tc-decision-sprint
B=$(mktemp -d)
export B
export PYTHONPATH=.:scripts
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
shasum -a 256 -c "$D/SHA256SUMS"
python3.11 -B scripts/check_tc_sprint.py
python3.11 -B scripts/check_tc_extensions.py
python3.11 -B "$D/replay-guard.py"
~~~

The [intake manifest](intake.sha256) refers to the original CLI checkout. Several files changed during the continuation. Verify that manifest only against the preserved CLI tree. The common base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [revision deltas](source-deltas.json) reconstruct three measured files with `earlier_source` in [the verifier](../../scripts/check_tc_sprint.py). The original moments implementation preceded the split-key interface. The rational helper acquired a zero-prefix case. The complete FP32 key cache needed explicit widening before the FP64 sweep. The earlier measured FP32 **partial** cache already widened through its join. The corrected [boundary test](c-projection-boundaries.json) is separate from the [earlier small control](c-projection-test.json). Use the current source for new work. To reconstruct those earlier revisions for inspection without changing the checkout, run

~~~sh
python3.11 -B - <<'PY'
from pathlib import Path
from hashlib import sha256
import json, os
from check_tc_sprint import earlier_source
old = Path(os.environ["B"]) / "historical"
old.mkdir()
for name, delta in json.loads(Path("artifacts/tc-decision-sprint/source-deltas.json").read_text()).items():
    content = earlier_source(name, delta)
    assert sha256(content).hexdigest() == delta["before"]
    (old/name).write_bytes(content)
PY
~~~

## Lean and small arithmetic controls

Use Lean 4.36.0 as pinned in [lean-toolchain](../../lean/lean-toolchain). This isolated target uses the Lean distribution and the local manuscript audit. No hosted prover is required. The clean build copied the library, umbrella, audit, target configuration, toolchain and manifest into an empty private directory. The following commands also work in the worktree. They do not require changing the default Lake target. The local tests used Python 3.11.15, NumPy 2.3.5 and, for the calibration replays, CPU PyTorch 2.12.1. Use an environment providing these packages. Keep one thread.

~~~sh
export LEAN_NUM_THREADS=1
(
    cd lean
    lean --version
    lake -f decision-certificates.toml --wfail build DecisionCertificates ManuscriptAudit
    lake -f decision-certificates.toml env lean -DwarningAsError=true CheckDecisionCertificatesAxioms.lean
)
for stem in strict_dot prefix moments projection tail; do
    c++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
        "scripts/tc_$stem.cpp" -o "$B/tc_$stem.so"
done
LIB="$B/tc_strict_dot.so"
python3.11 -B scripts/check_tc_decision_replay.py
python3.11 -B scripts/check_tc_arithmetic.py --lib "$LIB"
~~~

Expected [build](lean-audit.log), [restart comparison](lean-restarts.log) and [operation comparison](lean-arithmetic.log). All Lean work here concerns the stated challenge and proof modules. The C++ libraries are separate implementations. Compile each translation unit by itself. The nested includes are intentional. Use a target supporting 128-bit integer arithmetic for the exact tail. Further bounded controls used the following commands.

~~~sh
for tool in exact_tc_c2_directional exact_tc_c2_row exact_tc_t2_bands exact_tc_t2_fallback exact_tc_t2_signs exact_tc_t2_sparse_ties exact_tc_t2_template; do
    echo "$tool"
    python3.11 -B "scripts/$tool.py"
done
for tool in independent t-main-review t-symbolic-review t-dot-checks t-reuse-review t-span-small c-one-review c-tail-review template/review template/selector_check template/all_labels template/independent_pair template/supplement template/small; do
    echo "$tool"
    python3.11 -B "$D/$tool.py"
done
for tool in t-kernel-review t-mean-edges t-mean-overestimate t-mean-arithmetic t-fixed-checks t-bounded-checks t-adaptive-checks; do
    echo "$tool"
    python3.11 -B "$D/$tool.py" "$LIB"
done
python3.11 -B scripts/test_tc_t2_rank_bound.py
python3.11 -B scripts/audit_tc_t2_distances.py --self-test
python3.11 -B scripts/test_tc_t2_geometry.py "$LIB"
python3.11 -B scripts/check_tc_t2_cache.py --lib "$LIB"
python3.11 -B scripts/check_tc_c2_boundaries.py
python3.11 -B scripts/exact_tc_c2_tail.py --self-test
python3.11 -B scripts/test_tc_tail_native.py "$B/tc_tail.so"
python3.11 -B scripts/exact_tc_c2_contracted.py --lib "$B/tc_tail.so"
python3.11 -B "$D/contracted-review.py" --lib "$B/tc_tail.so"
python3.11 -B "$D/c-projection-review.py" --lib "$B/tc_projection.so"
~~~

## Large replays on Spark only

A new run should be in a new private scratch directory with copies of `scripts/` and the repository's `artifacts/` inputs. Use the approved Spark host over checked SSH, keep any existing production processes and CLI directories untouched, and use an offline Python environment. The original measured environment was Python 3.12.3, NumPy 2.2.6, PyTorch 2.11.0+cpu, Transformers 5.14.1 for capture. The [original](../tc_spark_trace_manifest.json) and [public](../tc_spark_public_trace_manifest.json) manifests pin the source files, and [the capture](c-capture.json) pins the checkpoint files. `INPUT` points at the original read-only directory containing the named NPZ files and `checkpoint/`. The exact filenames and model revision are in those manifests. The layer-capture helper supplies the document list, position rule and projection names. The same checkpoint used for the layer-12 transport check is required. No new model download is part of this replay.

In Bash from that isolated staging root, choose a new output directory. The guard used at least 20 GiB available memory, no recent full memory stall, GPU utilization below 15% and one-minute load below 4. Check the listed compute processes and defer when headroom is doubtful. The per-command wrapper adds the same one-worker, CPU-only settings, low scheduling priority, a process address-space ceiling and a timeout. Use a shorter timeout if the remaining authorized window requires one. A deferred command or cap stop gives no result. Keep any partial output separate.

~~~bash
set -euo pipefail
umask 077
test -d "$INPUT/checkpoint"
D=artifacts/tc-decision-sprint
O=$(mktemp -d "$PWD/replay.XXXXXXXX")
export PYTHONPATH="$PWD/scripts" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false
export XDG_CACHE_HOME="$O/cache" HF_HOME="$O/hf" TMPDIR="$O" PYTHONDONTWRITEBYTECODE=1
ulimit -v 8388608
run_tc_checked() {
    local seconds="$1" mem_kib gpu load1 pressure
    shift
    mem_kib=$(awk '/^MemAvailable:/ && $3=="kB" {print $2}' /proc/meminfo) || return 75
    gpu=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits) || return 75
    load1=$(cut -d' ' -f1 /proc/loadavg) || return 75
    pressure=$(grep '^full ' /proc/pressure/memory) || return 75
    echo "available_KiB=$mem_kib gpu_pct=$gpu load1=$load1 $pressure" >&2
    nvidia-smi --query-compute-apps=process_name,used_memory --format=csv >&2 || return 75
    if ! [[ "$mem_kib" =~ ^[0-9]+$ && "$gpu" =~ ^[0-9]+$ &&
            "$load1" =~ ^[0-9]+([.][0-9]+)?$ &&
            "$pressure" =~ ^full[[:space:]]avg10=0[.]00[[:space:]] ]] ||
       ! LC_ALL=C awk -v m="$mem_kib" -v g="$gpu" -v l="$load1" \
           'BEGIN {exit !(m>=20971520 && g<15 && l<4)}'; then
        echo "Deferring due to load or invalid telemetry" >&2
        return 75
    fi
    nice -n 15 timeout -k 3 "$seconds" "$@"
}
for stem in strict_dot prefix moments projection tail; do
    run_tc_checked 30 g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror \
        -fno-fast-math -ffp-contract=off "scripts/tc_$stem.cpp" -o "$O/tc_$stem.so"
done
LIB="$O/tc_strict_dot.so"
~~~

### T, precision before selection

The cutoffs are the exact archived binary32 words in [the precision data](../tc_t_precision_spark.json.gz) and [the shared requests](../tc_t_shared_spark.json.gz). The older sign-only comparison uses the three caps 8, 64 and 512. The warm-up, rotations, repair charges and exclusions are specified in [precision](../../drafts/tc-head-replay.md), [cold probes](../../drafts/tc-mean-screen.md), [sign-only controls](../../drafts/tc-head-reuse.md) and [two calls](../../drafts/tc-online-reuse.md). Run in stages. For each expensive setting preserve the previous receipt before advancing.

~~~bash
for mode in replay_tc_t2_certified replay_tc_t2_reuse replay_tc_t2_ranked replay_tc_t2_means \
            audit_tc_t2_pooled audit_tc_t2_extrema audit_tc_t2_bounded audit_tc_t2_adaptive; do
    run_tc_checked 45 python -B "scripts/$mode.py" --lib "$LIB" --self-test > "$O/$mode-test.json"
done
for kind in shift public_code public_prose; do
    run_tc_checked 600 python -B scripts/replay_tc_t2_certified.py --lib "$LIB" \
        --trace "$INPUT/head_$kind.npz" --repeats 3 > "$O/t-final-$kind.json"
done
run_tc_checked 240 python -B scripts/audit_tc_t2_disagreements.py --inputs "$INPUT" \
    "$O"/t-final-{shift,public_code,public_prose}.json > "$O/t-directed.jsonl"
run_tc_checked 180 python -B scripts/audit_tc_t2_anchors.py --lib "$LIB" \
    --trace "$INPUT"/head_{in,shift,public_code,public_prose}.npz > "$O/t-anchor-limits.jsonl"
for side in code prose; do
    kind="public_$side"
    trace="$INPUT/head_$kind.npz"
    run_tc_checked 700 python -B scripts/replay_tc_t2_signs.py --lib "$LIB" \
        --trace "$trace" --queries 4 --caps 8 64 512 --repeats 3 > "$O/t-sign-final-$kind-4.json"
    for offset in 0 1; do
        run_tc_checked 550 python -B scripts/replay_tc_t2_ranked.py --lib "$LIB" \
            --trace "$trace" --offset "$offset" --repeats 3 > "$O/t-ranked-$kind-$offset.json"
    done
    run_tc_checked 600 python -B scripts/replay_tc_t2_reuse.py --lib "$LIB" \
        --trace "$trace" --repeats 3 > "$O/t-reuse-$kind.json"
    run_tc_checked 180 python -B scripts/replay_tc_t2_means.py --lib "$LIB" \
        --trace "$trace" --counts > "$O/t-means-counts-$side.json"
    run_tc_checked 380 python -B scripts/replay_tc_t2_means.py --lib "$LIB" \
        --trace "$trace" --repeats 4 > "$O/t-means-$side.json"
done
~~~

### T, information diagnostics

Preserve the chain of fresh output digests, including the earlier file passed to each command. For a feature-only check against **saved** results use `$D` for the input receipts and `$O` for outputs. Independent rank checks with `--trace` open only the feature entries and hash the input file. The score passes need the whole head.

~~~bash
run_tc_checked 15 python -B scripts/audit_tc_t2_span.py --self-test
run_tc_checked 15 python -B scripts/audit_tc_t2_distances.py --self-test
for side in code prose; do
    trace="$INPUT/head_public_$side.npz"
    run_tc_checked 210 python -B scripts/audit_tc_t2_pooled.py --lib "$LIB" \
        --trace "$trace" > "$O/t-floor-$side.json"
    run_tc_checked 100 python -B scripts/audit_tc_t2_extrema.py --lib "$LIB" \
        --trace "$trace" --earlier "$O/t-floor-$side.json" > "$O/t-extrema-$side.json"
    run_tc_checked 155 python -B scripts/audit_tc_t2_span.py --trace "$trace" \
        --earlier "$O/t-extrema-$side.json" > "$O/t-span-$side.json"
    run_tc_checked 135 python -B "$D/t-span-receipts.py" "$O/t-span-$side.json" \
        "$O/t-extrema-$side.json" --trace "$trace" > "$O/t-span-independent-$side.txt"
    run_tc_checked 160 python -B scripts/audit_tc_t2_bounded.py --lib "$LIB" \
        --trace "$trace" --earlier "$O/t-extrema-$side.json" > "$O/t-bounded-$side.json"
    run_tc_checked 145 python -B scripts/audit_tc_t2_adaptive.py --lib "$LIB" --trace "$trace" \
        --bounded "$O/t-bounded-$side.json" --extrema "$O/t-extrema-$side.json" > "$O/t-adaptive-$side.json"
    run_tc_checked 175 python -B scripts/audit_tc_t2_distances.py --trace "$trace" \
        --adaptive "$O/t-adaptive-$side.json" > "$O/t-distances-$side.json"
done
~~~

### C, capture and independent reference

Use [the initial settings](plan.md), [freeze](freeze.md), [packed plan](packed-plan.md), [extensions](extensions.md) and [nine-method plan](matched-plan.md) to interpret which panels were new to each comparison. Reproducing a capture does not create a new holdout. For the other layer pairs, generate copies of the capture script in the **disposable staging tree** with only the layer list changed. These arrays and new receipts stay out of the source checkout. Compare both layer-12 controls and all pins before relying on subsequent comparisons.

~~~bash
mkdir "$O/held" "$O/fresh" "$O/matched"
test ! -e scripts/capture_tc_c2_fresh.py
test ! -e scripts/capture_tc_c2_matched.py
sed 's/\[12, 4, 20\]/[12, 8, 16]/' scripts/capture_tc_c2_holdout.py > scripts/capture_tc_c2_fresh.py
sed 's/\[12, 4, 20\]/[12, 1, 22]/' scripts/capture_tc_c2_holdout.py > scripts/capture_tc_c2_matched.py
run_tc_checked 300 python -B scripts/capture_tc_c2_holdout.py --input "$INPUT" \
    --output "$O/held" > "$O/c-capture.json"
for setname in fresh matched; do
    run_tc_checked 300 python -B "scripts/capture_tc_c2_$setname.py" --input "$INPUT" \
        --output "$O/$setname" > "$O/c-$setname-capture.json"
done
python -B - "$O" "$D" <<'PY'
from pathlib import Path
import json, sys
for f in ("c-capture.json","c-fresh-capture.json","c-matched-capture.json"):
    new, old = [json.loads((Path(p)/f).read_text()) for p in sys.argv[1:]]
    assert new["script_sha256"] == old["script_sha256"] and new["helper_sha256"] == old["helper_sha256"]
    assert all(a["weight_match"] and a["changed"] == 0 for a in new["comparison"].values())
    assert new["files"] == old["files"]
PY
dev=("$INPUT"/calibration_{in,shift}_p0.npz)
held=("$O"/held/calibration_{in,shift}_layer{4,20}.npz)
fresh=("$O"/fresh/calibration_{in,shift}_layer{8,16}.npz)
matched=("$O"/matched/calibration_{in,shift}_layer{1,22}.npz)
run_tc_checked 30 python -B scripts/replay_tc_c2_directional.py --self-test
run_tc_checked 30 python -B scripts/audit_tc_c2_directional.py --self-test
for group in dev holdout fresh; do
    case "$group" in
        dev) panel=("${dev[@]}"); pins=artifacts/tc_spark_trace_manifest.json ;;
        holdout) panel=("${held[@]}"); pins="$O/c-capture.json" ;;
        fresh) panel=("${fresh[@]}"); pins="$O/c-fresh-capture.json" ;;
    esac
    run_tc_checked 180 python -B scripts/replay_tc_c2_directional.py --trace "${panel[@]}" \
        --manifest "$pins" --k 16 cap --repeats 3 > "$O/c-$group.jsonl"
    run_tc_checked 120 python -B scripts/audit_tc_c2_directional.py --trace "${panel[@]}" \
        --manifest "$pins" --replay "$O/c-$group.jsonl" > "$O/c-$group-audit.jsonl"
done
run_tc_checked 120 python -B scripts/audit_tc_c2_directional.py --trace "${matched[@]}" \
    --manifest "$O/c-matched-capture.json" > "$O/c-matched-audit.jsonl"
~~~

### C, fixed-grid comparisons

All paths use natural order, scale max divided by three (unit for a zero row), nearest-even clipped to seven codes and damping $\|X\|_F^2/(50d)$. The first ten inputs use a warm-up and three returns for the prefix studies. The four layer 1/22 inputs use nine rotations in the matched comparison. The last two blocks below are further checks **on those same four inputs**, with five batches in the reuse comparison and both forced and withheld tails in the repair comparison. Use the timings only under the respective [storage](projection-plan.md) and [work](contracted-plan.md) accounting.

~~~bash
prefix="$O/tc_prefix.so"
moments="$O/tc_moments.so"
projection="$O/tc_projection.so"
tail="$O/tc_tail.so"
run_tc_checked 45 python -B scripts/replay_tc_c2_packed.py --self-test
for mode in fast complete; do
    run_tc_checked 45 python -B "scripts/replay_tc_c2_$mode.py" --lib "$prefix" --self-test
done
for mode in moments matched; do
    run_tc_checked 45 python -B "scripts/replay_tc_c2_$mode.py" --lib "$moments" --self-test
done
for group in dev holdout fresh; do
    case "$group" in
        dev) panel=("${dev[@]}"); suffix=dev; tag=dev ;;
        holdout) panel=("${held[@]}"); suffix=held; tag=reuse ;;
        fresh) panel=("${fresh[@]}"); suffix=fresh; tag=fresh ;;
    esac
    common=(--k 230 --repeats 3 --audit "$O/c-$group-audit.jsonl" --trace "${panel[@]}")
    run_tc_checked 180 python -B scripts/replay_tc_c2_packed.py "${common[@]}" > "$O/c-packed-$tag.jsonl"
    run_tc_checked 180 python -B scripts/replay_tc_c2_fast.py --lib "$prefix" \
        "${common[@]}" > "$O/c-fast-$suffix.jsonl"
    run_tc_checked 180 python -B scripts/replay_tc_c2_complete.py --lib "$prefix" \
        --max-exact-work 1000000 "${common[@]}" > "$O/c-complete-$suffix.jsonl"
    run_tc_checked 180 python -B scripts/replay_tc_c2_moments.py --lib "$moments" \
        --max-exact-work 1000000 "${common[@]}" > "$O/c-moments-$suffix.jsonl"
done
run_tc_checked 180 python -B scripts/replay_tc_c2_matched.py --lib "$moments" \
    --trace "${matched[@]}" --audit "$O/c-matched-audit.jsonl" > "$O/c-matched.jsonl"
run_tc_checked 30 python -B scripts/replay_tc_c2_row.py --self-test
run_tc_checked 150 python -B scripts/replay_tc_c2_row.py --width 63 255 511 1023 \
    --rows 16 --repeats 5 --seed 18029 > "$O/c-row-bench.jsonl"
run_tc_checked 30 python -B scripts/audit_tc_c2_rank.py --self-test
run_tc_checked 90 python -B scripts/audit_tc_c2_rank.py --audit "$O"/c-{dev,holdout,fresh}-audit.jsonl \
    --trace "${dev[@]}" "${held[@]}" "${fresh[@]}" > "$O/c-rank.jsonl"
run_tc_checked 45 python -B scripts/replay_tc_c2_projection.py --lib "$projection" --self-test
for file in "${matched[@]}"; do
    run_tc_checked 150 python -B scripts/replay_tc_c2_projection.py --lib "$projection" \
        --manifest "$O/c-matched-capture.json" --previous "$O/c-matched-audit.jsonl" \
        --trace "$file" >> "$O/c-projection.jsonl"
done
for mode in tail contracted; do
    extra=()
    if [[ "$mode" == contracted ]]; then extra=(--tail "$tail"); fi
    command_line=(python -B "scripts/replay_tc_c2_$mode.py" --lib "$moments" "${extra[@]}")
    run_tc_checked 45 "${command_line[@]}" --self-test > "$O/c-$mode-small.json"
    run_tc_checked 60 "${command_line[@]}" --forced > "$O/c-$mode-forced.json"
    for file in "${matched[@]}"; do
        run_tc_checked 60 "${command_line[@]}" --trace "$file" \
            --audit "$O/c-matched-audit.jsonl" >> "$O/c-$mode-pinned.jsonl"
    done
done
~~~

Keep receipts from different builds separate. Validate identities, code and flag hashes, admission decisions, coverage and accounting before comparing elapsed time. Native binary hashes and timings may change. Historical receipt verifiers intentionally check the frozen data. They are not a statistical acceptance test for fresh timings. Copy out and verify new results, then remove only the disposable staging directory belonging to that run.
