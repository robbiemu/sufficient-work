# H2 frozen-policy replay and context gate

The [H2 result](../../../records/dcaca273-bf13-491c-a2a6-650424afe98c.md)
records the short-context comparisons. The
[paused attempt](../../../records/b7e8642e-518f-4303-aa51-d289fdeb1bfc.md)
tracks the paired-context test.

## Recompute the archived scores

From the repository root, verify the files and recompute the results with
Python and NumPy. This check needs neither a checkpoint nor an accelerator.

```sh
h2=artifacts/qualia-sprint-2026-12/h2
(cd "$h2" && sha256sum -c SHA256SUMS)
python "$h2/verify.py"
```

`scores.json.gz` retains exact binary64 JSON round trips for all four
metrics in all four arms. Rows carry only positional indices, domain
labels or integer path-family membership. The interrupted short replay
identifies its matching rows by index in the 768-parent test schedule.
The normalization checked each original batch's arm, fields and order
against its completed report, and checked the family partition against
the pinned public source manifest. `summary.json` records the input,
program and report digests from that check, independent aggregate
recomputations, the first-attempt NLL errors, and compact calibration,
crossing and CPU composition receipts. The numbers in the interrupted
replay are used for failure localization. [Normalized scores](scores.json.gz)
· [Archived receipt and recomputation](summary.json)

## Rebuild inputs and replay the model

The numerical routines are pinned to public checkout
`a11ed6000781f682c49ba25e4d9e5c063c42db6f`. They also match the public code
in the checkout containing this contribution. The archived samplers and
scorer in `runners/` check the public code digests. `replay.py` supplies
the compact array snapshot, which was checked against the hashed archived
factor, fit, and Walsh selection files. A YAML record and the checksum
manifest pin the public reproduction files. [Public capture instructions](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/scripts/capture_hadamard_corpus.py)
· [Frozen policy](runners/hybrid/policy.json)
· [Compact factors and masks](frozen-factors.npz)

Prepare a directory `assets` with the pinned `checkpoint/`,
`wikitext-train.parquet`, `Python-3.12.10.tar.xz`, `fixture.npz`, and
`fresh-fixed90.npz`. The prior record gives the fixture commands and the
archive pins. Use the accepted fixture pair in the policy. The schedule
worker reconstructs every cohort in order from these inputs, checks the
reservations and pins, and writes freshly generated windows locally.
[Qwen checkpoint](https://huggingface.co/Qwen/Qwen2.5-0.5B/tree/060db6499f32faf8b98477b0a26969ef7d8b9987)
· [WikiText training snapshot](https://huggingface.co/datasets/Salesforce/wikitext/tree/b08601e04326c79dfdd32d625aee71d232d685c3/wikitext-2-raw-v1)
· [CPython release](https://www.python.org/downloads/release/python-31210/)
· [Prior fixture reproduction](../../../records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md#reproduction)

The 192-parent CPU port used arm64 Python 3.9.6, PyTorch 2.8.0, NumPy
2.0.2 and Transformers 4.56.2. A100 outcomes used an A100-SXM4-80GB,
driver 610.43.02, Python 3.12.15, PyTorch 2.11.0+cu128, NumPy 2.5.5
and Transformers 4.57.6. The CPU sampler also requires PyArrow and the
checkpoint reader requires Safetensors. Set one host thread and disable
TF32 for scoring. The shell commands assume GNU `timeout` for device
caps and fresh output paths. [Per-cohort runtime and snapshot hashes](summary.json)

```sh
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false
export PYTHONDONTWRITEBYTECODE=1 NVIDIA_TF32_OVERRIDE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
h2=artifacts/qualia-sprint-2026-12/h2
assets=/path/to/assets
work=/path/to/new/output
mkdir -p "$work"
python -u "$h2/replay.py" prepare --assets "$assets" --schedule-dir "$work/schedules"
python -u "$h2/replay.py" additional --assets "$assets" --schedule-dir "$work/schedules" \
  --device cpu --output-dir "$work/additional-cpu"
```

The local check on the archived CPU port rebuilt the three short-context
cohorts and both context schedules at their exact content digests. A
four-parent model smoke using `--smoke 2` reproduced all 64 saved metrics
for those parents bit for bit.

The preparation gate checks the content SHA-256 pins for the additional,
expanded and test-file schedules and both matched-context lengths.
The full device commands below run one study at a time on an authorized
A100. The original test-file wrapper reached its 300-second cap. A
completed report and all 64 complete batches supplied the equivalent
CPU summary recovery. The replay prints the independent short-context
statistic after checking the completed device report against the raw
batches. [Expanded protocol](runners/expanded-holdout/protocol.json)
· [Test-file protocol](runners/source-shift/protocol.json)

```sh
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader
timeout --signal=TERM --kill-after=5s 470s python -u "$h2/replay.py" additional \
  --assets "$assets" --schedule-dir "$work/schedules" --device cuda --output-dir "$work/additional-a100"
timeout --signal=TERM --kill-after=5s 300s python -u "$h2/replay.py" expanded \
  --assets "$assets" --schedule-dir "$work/schedules" --device cuda --output-dir "$work/expanded-a100"
timeout --signal=TERM --kill-after=5s 300s python -u "$h2/replay.py" test-files \
  --assets "$assets" --schedule-dir "$work/schedules" --device cuda --output-dir "$work/test-files-a100"
```

If the test-file wrapper stops after writing both the complete report
and batches, recover the summary on CPU with the same schedule.

```sh
python -u "$h2/replay.py" test-analyze --assets "$assets" --schedule-dir "$work/schedules" \
  --output-dir "$work/test-files-a100"
```

Reproduce the separate same-host fixed-slice backend diagnostic on its
24-parent schedule. The public slice manifest selects two full batches
by a predeclared hash, then one trace parent per batch. The diagnostic
checks the input bytes and operands at `F.linear`, traces the first code
changes in execution order and reports paired NLL drift. Use `--device
cpu` to run the local CPU lane alone. [Exact trace driver](runners/hybrid/backend-sensitivity/inspect_backend.py)

```sh
timeout --signal=TERM --kill-after=5s 240s python -u "$h2/replay.py" backend \
  --assets "$assets" --schedule-dir "$work/schedules" --device cuda --output-dir "$work/backend-a100.json"
```

## Matched-context gates

The composition control runs the archived padding and trimming adapter
on both complete schedules with a deterministic stub. The real CPU
control runs both contexts on the first two parents. Reconstructed
windows must match the pinned short and long schedule digests, with
every 61-token short window equal to its long window's terminal 61
tokens. The archived real Workspace CPU receipts separately cover a
padded short and original-geometry long two-parent forward.
[Frozen context protocol](runners/context-pair/protocol.json)
· [Retained CPU evidence](summary.json)

```sh
python -u "$h2/replay.py" composition --assets "$assets" --schedule-dir "$work/schedules"
python -u "$h2/replay.py" context --assets "$assets" --schedule-dir "$work/schedules" \
  --device cpu --output-dir "$work/context-cpu"
```

Require 427 retained parents, 432 forwarded rows, and five trimmed
copies per context from the composition check. The CPU model command
must exit zero with `H2_CONTEXT_PAIR_COMPLETE 2`. The next A100 worker
uses fresh output paths, 12 rows per batch and the same tolerance as
the first attempt. The normalized archive supplies the original NLL
values at the exact matched row positions. Exit before 512-token
scoring if any of the four 48-token arms differs by more than 0.00002
nats/token on any parent. [Original paired scorer](runners/context-pair/context_pair.py)
· [Padding adapter](runners/context-pair/pad_context_pair.py)

The packaged adapter passed the complete composition check and the real
padded two-parent CPU model run at both lengths on the archived CPU port.

```sh
timeout --signal=TERM --kill-after=8s 1200s python -u "$h2/replay.py" context \
  --assets "$assets" --schedule-dir "$work/schedules" --device cuda --output-dir "$work/context-a100"
python -u "$h2/replay.py" context-analyze --assets "$assets" --schedule-dir "$work/schedules" \
  --output-dir "$work/context-a100"
```

Success requires exit zero, both `H2_CONTEXT_48_COMPLETE 427` and
`H2_CONTEXT_512_COMPLETE 427` markers, and `batches-48.jsonl` and
`batches.jsonl` each with 427 ordered parents. The analysis rechecks the
short-context gate and compares long minus short hybrid-minus-dyadic
NLL. It uses 10,000 paired bootstrap draws at both parent and family
levels, with seeds 45751 and 45752, respectively. The padded CUDA run
remains pending.
