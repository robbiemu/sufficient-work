# T3b public Digits replays

The two compressed receipts contain the measured samples, audit rows, environment and source pins needed to check the ranking and fixed-table records. The included source is the original replay code or a patch against it. The input is the public scikit-learn 1.7.2 Digits archive, rebuilt at the checked Sufficient Work revision. CUDA results used an NVIDIA A100-SXM4-80GB, driver 610.43.02, Python 3.12.15, PyTorch 2.11.0+cu128, CUDA 12.8 and NumPy 2.5.5. The local CPU holdout used Python 3.12.10, PyTorch 2.15.0 and NumPy 2.5.5. [Ranking regimes](../../../records/ad6a4493-a3c8-4ca7-86fa-0b133928a971.md) · [Fixed-table repair](../../../records/f18a8e63-95ca-46bb-a5b9-e7c1a522d577.md) · [Published GB10 audit](../../tc_cosine_topk_spark.json.gz)

## Check the saved measurements

From the repository root, verify the bundle and recalculate the receipt summaries with standard-library Python on CPU. The commands below rebuild the input archives for the timed replays.

```sh
t3b_evidence="$PWD/artifacts/qualia-sprint-2026-12/t3b"
(cd "$t3b_evidence" && shasum -a 256 -c SHA256SUMS)
python3 "$t3b_evidence/verify_receipts.py"
```

The verifier checks all four historical panel cases against the published GB10 rank pins, recomputes their pooled quantiles, and checks the two capture modes, the held-out sequence and the chronological charges. It recomputes fixed-table timing summaries, checks all 540 ordered native repair returns and raw guard decisions against the saved target CPU orders, and checks the finite pair enclosures. The separate status record includes aborts and incomplete phases. [Ranking samples and audits](ranking.json.gz) · [Fixed-table samples and audits](fixed-table.json.gz)

## Set up the replay

Run from the repository root with the pinned original Git objects available locally. Set `PYTHON` to a Python interpreter with NumPy and PyTorch for the intended backend. Measured CUDA commands below use GNU `timeout`. Path prefixes and output names are portable substitutions for the recorded commands.

```sh
t3b_evidence="$PWD/artifacts/qualia-sprint-2026-12/t3b"
t3b_run=$(mktemp -d)
t3b_pub="$t3b_run/public"
t3b_src="$t3b_run/source"
t3b_pin=a11ed6000781f682c49ba25e4d9e5c063c42db6f
t3b_python=${PYTHON:-python3}
mkdir "$t3b_pub"
git archive "$t3b_pin" scripts artifacts/tc_cosine_topk_spark.json.gz | tar -xf - -C "$t3b_pub"
cp -R "$t3b_evidence/source" "$t3b_src"
(cd "$t3b_pub" && shasum -a 256 -c "$t3b_src/public-scripts.sha256")
t3b_digits="$t3b_run/digits.csv.gz"
curl -fsSL https://raw.githubusercontent.com/scikit-learn/scikit-learn/1.7.2/sklearn/datasets/data/digits.csv.gz -o "$t3b_digits"
printf "%s  %s\n" 09f66e6debdee2cd2b5ae59e0d6abbb73fc2b0e0185d2e1957e9ebb51e23aa22 "$t3b_digits" | shasum -a 256 -c -
export PYTHONPATH="$t3b_pub/scripts:$t3b_src"
export PYTHONDONTWRITEBYTECODE=1 NVIDIA_TF32_OVERRIDE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The historical Spark report has SHA-256 `86cbe67dbb8479b5706ce5038c658537abfbe2ebab0092a66e05916452a72bc1`. The panel worker checks it alongside the scripts and archive pins. The sealed refresh CPU audit has SHA-256 `bc1fe3cc2a6d0afc97de41722afaa7368b5ee9444fc15d3af1218ff518d744b6`. [Pinned public checkout](https://github.com/robbiemu/sufficient-work/tree/a11ed6000781f682c49ba25e4d9e5c063c42db6f) · [Digits 1.7.2 source asset](https://github.com/scikit-learn/scikit-learn/blob/1.7.2/sklearn/datasets/data/digits.csv.gz)

The bundled commands were checked locally from an export of the pinned public checkout. The CPU changing-panel reference, byte-for-byte holdout, sequential directed controls, 40 chronological references, boundary fixture, permutation witness and all three native repair policies passed. The CUDA measurements come from the saved A100 receipts.

## Changing panels

The first command is the stock entry point. It exited 134 on A100 before writing raw timings. The next four case invocations run the unchanged stock evaluator in isolated processes and write the case and status before teardown. The reported matrix comes from those complete receipts. Add `--cpu-reference` to an isolated worker to reproduce the pins without a GPU.

```sh
timeout --signal=TERM --kill-after=10s 180s "$t3b_python" -u -X faulthandler \
  "$t3b_pub/scripts/replay_tc_t_cosine_validation_panels.py" --digits "$t3b_digits" \
  --device cuda --threads 1 --warmup 3 --capture-warmup 3 --repeats 9 \
  --cached-fused --output "$t3b_run/stock-panels.json"

timeout --signal=TERM --kill-after=10s 180s "$t3b_python" -u -X faulthandler \
  "$t3b_src/run_isolated_case.py" --digits "$t3b_digits" --output-dir "$t3b_run/s37-k5"
for t3b_case in 37:64 83:5 83:64; do
  timeout --signal=TERM --kill-after=10s 180s "$t3b_python" -u -X faulthandler \
    "$t3b_src/run_remaining_case.py" --seed "${t3b_case%:*}" --k "${t3b_case#*:}" \
    --digits "$t3b_digits" --output-dir "$t3b_run/case-$t3b_case"
done
```

Expect 22 panel/reference matches, nine positive samples per arm and panel, and zero eager FP32 or CPU FP64 order mismatches per case. The completed CUDA status shows eight live captures and the saved case digest.

## Changing candidates

Derive the direct capture workers from the sealed refresh source. The rank-only direct worker and the update-and-rank worker hash to `468ee4d06f32444e37700e25626e68241fb69a40e8cef130437048154eec61d6` and `f7fc11bcc4860d73ad8a529bee6a1cf8174e9ffe4e41c23dd5f5e510c91149ff` respectively. The isolated minimal graph-context probe can also reproduce the four setup outcomes, including the host-cache timeout and successful direct capture.

```sh
(
  cd "$t3b_src"
  patch -s -o staged_refresh.py replay_refresh.py < phase-split.patch
  patch -s -o rank_only_refresh.py staged_refresh.py < rank-only.patch
  patch -s -o direct_rank_refresh.py rank_only_refresh.py < direct-rank.patch
  patch -s -o update_rank_refresh.py direct_rank_refresh.py < update-rank.patch
  shasum -a 256 direct_rank_refresh.py update_rank_refresh.py
)
t3b_cpu_audit="$t3b_src/cpu-preflight/audit.json"
t3b_audit_sha=bc1fe3cc2a6d0afc97de41722afaa7368b5ee9444fc15d3af1218ff518d744b6
"$t3b_python" -B "$t3b_src/verify_holdout.py" --digits "$t3b_digits" > "$t3b_run/holdout.json"
cmp "$t3b_src/receipt.json" "$t3b_run/holdout.json"

for t3b_mode in update-rank-graph rank-graph; do
  t3b_runner=update_rank_refresh.py
  if [ "$t3b_mode" = rank-graph ]; then t3b_runner=direct_rank_refresh.py; fi
  timeout --signal=TERM --kill-after=10s 100s "$t3b_python" -u -X faulthandler \
    "$t3b_src/$t3b_runner" --execution "$t3b_mode" --device cuda --digits "$t3b_digits" \
    --cpu-audit "$t3b_cpu_audit" --cpu-audit-sha256 "$t3b_audit_sha" \
    --output-dir "$t3b_run/$t3b_mode"
done

timeout --signal=TERM --kill-after=10s 145s "$t3b_python" -u -X faulthandler \
  "$t3b_src/run_sequential.py" --device cuda --digits "$t3b_digits" \
  --cpu-audit "$t3b_cpu_audit" --output "$t3b_run/sequential-cuda.json"
```

Expect 44 preflight orders and 396 timed pairs per capture mode, with zero natural fallbacks. The sequential reference has 110 blind orders, four directed changes and one stable duplicate with forced fallback. Its separate timed sequence contains 264 pairs. Use `--device cpu` on `run_sequential.py` for the preflight without CUDA. The `cmp` checks the host-specific pinned receipt on the matching local CPU runtime.

The minimal capture probe checks two replay outputs on every successful path. The released-pinned-block wrapper worker reaches host-cache cleanup and times out with exit 124. Its direct counterpart exits 0.

```sh
"$t3b_python" -u "$t3b_src/graph_context_probe.py" --worker cpu
timeout --signal=TERM --kill-after=5s 155s "$t3b_python" -u -X faulthandler \
  "$t3b_src/graph_context_probe.py" --output "$t3b_run/graph-context" \
  --archive "$t3b_run/graph-context.zip" --receipt "$t3b_run/graph-context.txt"
```

## Chronological turnover

Build the tape from the public archive, then time the paired replay. The target Linux archive hash was `6679a86b572e670e4690877fead4080236ee729baff9cc07a36023b3f4168ba1`. A different CPU backend can yield a different file digest. Compare the four checkpoint pins and the structural schedule with the archived receipt before interpreting timing. The runner recomputes all 40 CPU FP64 references before measuring. Expect 80 ordered returns and 195 replacements per arm.

```sh
timeout -k 5s 110s "$t3b_python" -B -u "$t3b_src/build_turnover.py" \
  --digits "$t3b_digits" --out "$t3b_run/tape"
t3b_tape="$t3b_run/tape/turnover-arrays.npz"
t3b_tape_sha=$(shasum -a 256 "$t3b_tape" | cut -d " " -f1)
timeout --signal=TERM --kill-after=5s 145s "$t3b_python" -B -u -X faulthandler \
  "$t3b_src/run_turnover.py" --device cuda --digits "$t3b_digits" \
  --fixture "$t3b_tape" --fixture-sha256 "$t3b_tape_sha" \
  --output "$t3b_run/turnover-cuda.json"
```

## Fixed table and mixed repair

Generate both fixtures on the CPU that supplies native fallback. The Linux stock and mixed NPZ hashes were `34322c25c22e398c6129141907a5d6b1efbecaa892e05d8dcde9210b45d4156d` and `0e52a2ad49806cd5d2a8db35ba989b2fb230b52defdae980497ba2ac26c523d4`. The mixed schedule hash is `d59479f19b4ee098cca32739621e4ed9e669d08c107dcf5d0a3d6b3834a40683`. It keeps 56 regular panels and adds three permutations of the boundary histogram with counts 130, 62 and 108 on IDs 297, 145 and 59. The repair runner rotates three policies through 177 mixed queries and three duplicate calls, with schedule seed 7038.

```sh
"$t3b_python" -B "$t3b_src/build_fixture.py" --digits "$t3b_digits" \
  --output "$t3b_run/stock-build.json" --npz "$t3b_run/stock.npz"
t3b_stock_sha=$(shasum -a 256 "$t3b_run/stock.npz" | cut -d " " -f1)
"$t3b_python" -B "$t3b_src/make_boundary_mix.py" --fixture "$t3b_run/stock.npz" \
  --fixture-sha256 "$t3b_stock_sha" --npz "$t3b_run/mix.npz" --output "$t3b_run/mix-build.json"
t3b_mix_sha=$(shasum -a 256 "$t3b_run/mix.npz" | cut -d " " -f1)
"$t3b_python" -B "$t3b_src/check_native_permutation.py"

timeout --signal=TERM --kill-after=10s 175s "$t3b_python" -B -u -X faulthandler \
  "$t3b_src/probe_table_host_ingress.py" --device cuda --digits "$t3b_digits" \
  --fixture "$t3b_run/stock.npz" --fixture-sha256 "$t3b_stock_sha" \
  --output "$t3b_run/pageable-cuda.json"

for t3b_device in cpu cuda; do
  timeout --signal=TERM --kill-after=5s 145s "$t3b_python" -B -u -X faulthandler \
    "$t3b_src/run_native_repair.py" --device "$t3b_device" --digits "$t3b_digits" \
    --fixture "$t3b_run/mix.npz" --fixture-sha256 "$t3b_mix_sha" \
    --output "$t3b_run/repair-$t3b_device.json" || break
done
```

The regular comparison expects 1,680 paired records across both ingress modes, three arms and their 10,080 checked orders, with two separate duplicate refusals and zero regular refusals. The native repair emits `T3B_NATIVE_REFERENCE_PASS 60 4`, `T3B_NATIVE_MIX_PASS 177` and `T3B_NATIVE_DUPLICATE_PASS 3`. Check that all 540 measured returns agree with the target host CPU orders. Only the three added panels and separate duplicate refuse. The three distinct pair enclosures must certify strict order and the duplicate must reach full stable ranking. The table-only event series is a separate CUDA diagnostic.

To replay the earlier resident-ingress full stable fallback control, materialize the captured-input lifetime patch and keep the sealed table module on the import path. The lifetime-only fallback runner hashes to `8d4d07ff210a355cc4e07d437259ac4ff177292fdd4880277791c84a1cc915ca`. Expect `NATIVE_MIX_PASS 177 9`, `NATIVE_WORDS_PASS 33`, and the stable duplicate after all timed mixed calls.

```sh
t3b_owned="$t3b_run/owned"
mkdir -p "$t3b_owned/fallback-reuse"
cp "$t3b_src/probe_t3b_fallback.py" "$t3b_owned/fallback-reuse/probe.py"
cp "$t3b_src/probe_table_device.py" "$t3b_owned/probe_table_device.py"
patch -s -d "$t3b_owned" -p1 < "$t3b_src/keep-captured-inputs.patch"
cp "$t3b_owned/fallback-reuse/probe.py" "$t3b_src/probe_t3b_fallback_owned.py"
timeout --signal=TERM --kill-after=10s 100s "$t3b_python" -B -u -X faulthandler \
  "$t3b_src/probe_t3b_fallback_owned.py" --device cuda --digits "$t3b_digits" \
  --fixture "$t3b_run/mix.npz" --fixture-sha256 "$t3b_mix_sha" \
  --output "$t3b_run/fallback-owned.json"
```
