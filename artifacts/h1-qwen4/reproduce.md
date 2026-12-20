# Checking the shared-sign experiments

Use a checkout containing [this study](README.md) and the four `scripts/replay_hadamard_*.py` dependencies at revision `2227c308f4e82169f4485012921f761f2e390773`.

## Local checks

Use Python 3.11 or newer, standard library only. These are the lightweight checks, run on Python 3.15.2.

```sh
q=artifacts/h1-qwen4
python3 -B "$q/demo.py"
python3 -B "$q/verify.py"
python3 -B "$q/heldout_check.py" "$q/evidence" "$q/evidence"
python3 -B "$q/full_product_check.py"
python3 -B "$q/full_product_check.py" --shift
python3 -B "$q/mixture_check.py"
```

[The demo](demo.py) recomputes a nontrivial choice on two synthetic factors using exact fractions and integers. It should show 52,119 falling to 41,715 against 51,866 and all 4,096 entries agreeing. [The verifier](verify.py) checks [file digests](checksums.sha256), receipt links, selection counts, timings and the archived decisions. It separates joint and weight-only table–bank pairs and checks the [post hoc parent and search comparisons](layer-error.md#how-widely-did-the-gains-extend). The last four commands recompute layer gates from per-token scores. **FAIL is an expected scientific result** on the A4 transfer, the three-table W4A4 test and the routed A4 test. The two-table prediction passes. An exception or a digest mismatch indicates a replay problem.

The [manifest](checksums.sha256) covers the experiment code here, plans, algorithm notes and all 53 archived data files. The two result records pin their own summary, the manifest and this guide. The archive contains plans, code, input hashes, masks, raw timings, per-token squared errors, audit summaries and the one synthetic bank. It omits model tensors, text, token windows and intermediate model states. The local commands cannot recover new model outputs or validate the elapsed times independently. They can verify that the reported results follow from the archive. Full input regeneration and projection checks are below.

## Full replay on an isolated host

The measurements ran on one DGX Spark CPU, Linux aarch64, with no GPU use by the experiment. We checked available memory, pressure, CPU load and production GPU activity before heavy launches and deferred when busy. Inference stayed active. Use fresh private scratch on a suitable machine with at least 6 GiB free disk beyond any existing installations. The collection of files here reached about 4.4 GiB.

Copy `artifacts/h1-qwen4` and `scripts/replay_hadamard_{layers,signs,matched_clip,practical}.py` into that fresh directory, preserving relative paths. Start Bash in its root. Do not use the live checkout as scratch. A fresh directory matters because the range downloaders can reuse same-size local files. The commands use the original CPU affinity and conservative launch checks. CPU 18 must be available for this recipe. If a check exits 75, defer that step and resume in the same scratch when safe.

```bash
set -euo pipefail
umask 077
q=artifacts/h1-qwen4
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=''
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAYON_NUM_THREADS=1 TOKENIZERS_PARALLELISM=false
export HF_HUB_DISABLE_TELEMETRY=1 HF_HUB_DISABLE_IMPLICIT_TOKEN=1
export XDG_CACHE_HOME="$PWD/.cache" TMPDIR="$PWD" UV_CACHE_DIR="$PWD/.cache/uv"
export UV_CONCURRENT_DOWNLOADS=2 UV_CONCURRENT_INSTALLS=1 UV_CONCURRENT_BUILDS=1

guarded() (
  available=$(awk '/^MemAvailable:/{print int($2/1024)}' /proc/meminfo)
  gpu=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | head -1)
  load=$(awk '{print $1}' /proc/loadavg)
  pressure=$(awk '/some/{split($2,a,"=");print a[2]}' /proc/pressure/memory)
  echo "available_MiB=$available gpu=$gpu load=$load memory_pressure_avg10=$pressure" >&2
  test "$available" -gt 18432 && test "$gpu" -le 25 &&
    awk -v x="$load" -v p="$pressure" 'BEGIN {exit !(x!="" && p!="" && x<6 && p<0.1)}' || exit 75
  ulimit -v 6291456
  nice -n 15 taskset -c 18 "$@"
)
run_study() { guarded .venv/bin/python -B "$@"; }
```

Use CPython 3.12.10 and CPU wheels. The environment recorded PyTorch 2.9.1+cpu (package 2.9.1), Transformers 5.27.1, tokenizers 0.23.3, NumPy 2.3.5 using OpenBLAS 0.3.30, threadpoolctl 3.6.0, gmpy2 2.2.2 with GMP 6.3.0, GCC 13.3.0 and a separate SciPy 1.17.0 for the authors' code. One equivalent setup on aarch64 with this Python installed is

```bash
guarded uv venv --python 3.12.10 .venv
guarded uv pip install --only-binary :all: --python .venv/bin/python \
  torch==2.9.1 transformers==5.27.1 tokenizers==0.23.3 numpy==2.3.5 \
  threadpoolctl==3.6.0 gmpy2==2.2.2
guarded uv pip install --only-binary :all: --no-deps --python .venv/bin/python \
  --target "$PWD/.sao-lib" scipy==1.17.0
guarded g++ -std=c++17 -O3 -Wall -Wextra -Werror -shared -fPIC \
  "$q/greedy.cpp" -o "$q/greedy.so"
sha256sum "$q/greedy.so"
run_study "$q/controls.py" > controls.json
```

We repeated this compilation and obtained `10ebb99b93229bdba0036739bffe383cd93add07fc71a18b0c0b90d37599857b` both times. Compiler, kernel, BLAS, dependency or CPU changes can affect the captured bytes, masks near ties and timing brackets. The original byte checks intentionally stop on changed inputs. Treat a rerun in another environment as a new measurement and retain the original pins.

### Published experiment, independent of Qwen4

[The harness](sao.py) specifies seven SHA-256 pins for [the released experiment](https://github.com/piyush314/gauge-floors/tree/da2aa53827d51f6341f6449f0464020d780dd8f8/experiments). The first invocation fetches absent files and verifies all seven without importing them. We fetched these files separately with curl, checked the upstream Git blob IDs and SHA-256 values, and also ran the download mode on the populated directory. Review any third-party source before executing it.

```bash
(
  export PYTHONPATH="$PWD/.sao-lib"
  run_study "$q/sao.py" upstream --download
  run_study "$q/sao.py" upstream sao.json
  run_study "$q/check_sao.py" upstream sao.json saoaudit.json
)
```

Compare the 199 streams, 398 peak results, two repairs and two single-draw misses with [the audit](evidence/saoaudit.json). To extract the synthetic trial used by the demo, run the following in the same scratch. The compressed bytes can vary. The decompressed bank must match the recorded SHA-256.

```bash
(
  export PYTHONPATH="$PWD/.sao-lib:$PWD/$q"
  run_study - <<'PY'
import gzip, hashlib, json
from pathlib import Path
import numpy as np
import sao
ref = sao.load(Path("upstream"), False)
x, y, *_ = sao.inputs(ref, "general_gauge", 64, 21)
raw = np.vstack((x, y.T)).astype("<f8").tobytes()
rows = json.loads(Path("sao.json").read_text())["runs"]
pin = next(r["bank"] for r in rows if r["family"] == "general_gauge" and r["trial"] == 21)
assert len(raw) == 65536 and hashlib.sha256(raw).hexdigest() == pin
with open("trial21.gz", "xb") as output:
    output.write(gzip.compress(raw, mtime=0))
print(pin)
PY
)
```

### Qwen4 prefix and first measurements

[Input pins](fetch.py) specify the [AG News test file](https://github.com/mhjabreel/CharCnn_Keras/tree/555590db4219b1243abb1918effd6a7425a2d75f/data/ag_news_csv), [CPython 3.12.10](https://www.python.org/ftp/python/3.12.10/), tokenizer, config and shard index for [the BF16 checkpoint](https://huggingface.co/Qwen/Qwen4-35B-A3B/tree/c93e56b88723044caa5fb44d752795e41f7a0cc8). The downloaders request byte ranges and validate lengths and header positions. Compare the [23-tensor manifest](evidence/tensors.json) before using the data. [Capture](capture.py) uses the installed, digest-checked Transformers text block up to the probes with a stand-in after the routing measurement. It omits later layers and generation.

```bash
run_study "$q/fetch.py" . --weights shared
cmp tensors.json "$q/evidence/tensors.json"
run_study "$q/parents.py" . data
run_study "$q/capture.py" --root . --inputs data/inputs.npy --out capture
cmp capture/capture.json "$q/evidence/capture.json"
run_study "$q/heldout.py" fit capture panel
run_study "$q/heldout.py" test capture panel
run_study "$q/check_outputs.py" capture panel audit.json
for t in walsh paley mixed aligned; do
  run_study "$q/bench.py" capture "$t.json" "$t"
done
run_study "$q/check_banks.py" capture . bankcheck.json
```

The panels share the same capture, but differ in when each mask is chosen. [check_outputs.py](check_outputs.py) reprojects shared A4 outputs. [check_banks.py](check_banks.py) independently rounds the inputs, rebuilds four tables, checks the candidate histories, 84 product records and 120 timing records, including the first calls.

### Check the shared activation-only decision

[check_outputs.py](check_outputs.py) takes the pilot's dyadic mask as an input and checks the projections, candidates and scores. To check the pilot itself, we separately applied the routed checker's dense dyadic recurrence and exact peak calculation to the first 2,304 shared groups. With the original `panel/fit.json` we reproduced all 46 dyadic proposals and the peak decisions on all 102 calls. The smallest relative score gap in 120 binary choices was $4.596\times10^{-9}$. Four distinct selected masks, zero peak failures, squared cutoff 27. Supply `"$q/evidence"` in place of `panel` to check the archived run.

```bash
run_study - panel <<'PY'
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "artifacts/h1-qwen4")
from check_mixture import dyadic, crests, digest, require
folder = Path(sys.argv[1])
fit = json.loads((folder / "fit.json").read_text())
require(fit["capture"] == digest(Path("capture/capture.json")), "capture")
require(fit["arrays"]["x.npy"] == digest(Path("capture/x.npy")), "array")
groups = np.load("capture/x.npy", allow_pickle=False)[:48].reshape(-1, 128)
require(groups.shape == (2304, 128), "groups")
mask, decisions = dyadic(groups)
bank = fit["bank"]
trials = bank["pilots"] + bank["plain"] + sum(bank["trials"].values(), [])
matches = [r["mask"] == mask for r in trials if r["arm"] == "dyadic"]
require(matches and all(matches), "mask")
limit, failed = crests(groups, {r["mask"] for r in trials})
for r in trials:
    require(r["crest_limit"] == limit and r["crest_pass"] == (failed[r["mask"]] == 0), "peak")
print(decisions, len(matches), len(trials), len(failed), limit, sum(failed.values()))
PY
```

### Routed and wide products

The second checkpoint supplies [routed weights and scales](https://huggingface.co/Qwen/Qwen4-35B-A3B-FP8/tree/96ea0a8503cae69ab63ba4710bce595e50d2998e) only. [check_routed.py](check_routed.py) decodes them independently and replays the routing, rounded inputs and decisions. [check_mixture.py](check_mixture.py) recomputes the weighted sums and individual errors. [check_wide.py](check_wide.py) uses integer normalization for the entire wider bank and verifies the product.

```bash
run_study "$q/fetch.py" . --weights routed
run_study "$q/fp8_weights.py" fp8
cmp routed_tensors.json "$q/evidence/routed_tensors.json"
cmp fp8/fp8.json "$q/evidence/fp8.json"
for k in 0 32 64 96 128 160 192 224; do
  run_study "$q/routed.py" . "expert$k.json" "$k"
done
run_study "$q/check_routed.py" . . routeaudit.json
for k in bf16 fp8; do
  run_study "$q/mixture.py" fit . "$k"
done
for k in bf16 fp8; do
  run_study "$q/mixture.py" test . "$k"
  run_study "$q/check_mixture.py" . "$k" "audit-$k.json"
  for t in walsh mixed; do
    run_study "$q/wide_qwen.py" . "$k" "$t"
  done
done
run_study "$q/check_wide.py" . wideaudit.json
```

### Six-row fit and transfer

These commands use `refit` for fresh fits so that the original timed files stay separate. [extra_parents.py](extra_parents.py) verifies the Git source pin, removes overlapping examples and generates the second test set. [check_prefix.py](check_prefix.py) independently tokenizes and runs a second prefix calculation. [check_seeded.py](check_seeded.py) recomputes the choices, including the random signs, and both-operand scores. The local aggregator takes the recorded mask values as inputs. It checks that each selected index minimizes the recorded scores and that the frozen identities match the evaluation logs.

```bash
for t in walsh paley mixed; do
  run_study "$q/seeded.py" fit capture refit "$t"
done
guarded curl -q -fsSL --proto '=https' \
  https://www.kernel.org/pub/software/scm/git/git-2.49.0.tar.xz -o git.tar.xz
run_study "$q/extra_parents.py" . data extra_data
run_study "$q/capture.py" --root . --inputs extra_data/inputs.npy --out extra
for t in walsh paley mixed; do
  run_study "$q/seeded.py" test capture refit "$t" --extra extra
done
run_study "$q/check_prefix.py" . prefixaudit.json
run_study "$q/check_seeded.py" capture extra refit seedaudit.json
```

For the [file-type prediction](shift.md), use the original three frozen fits, including the original timings. New timing bytes necessarily give new SHA-256 values even for identical masks. [shift.py](shift.py) requires the archived pins. [check_shift.py](check_shift.py) rebuilds the windows, prefix and projection scores and independently checks the gates.

```bash
mkdir seeded
for t in walsh paley mixed; do
  cp "$q/evidence/$t-fit.json" seeded/
done
run_study "$q/shift.py" . build
run_study "$q/capture.py" --root . --inputs shift_data/inputs.npy --out shift
run_study "$q/shift.py" . score
run_study "$q/check_shift.py" . shiftaudit.json
```

### Compare the saved decisions directly

For the original captures, the next commands substitute archived decisions, so timing noise cannot change the winners under review. Generate fresh output names.

```bash
run_study "$q/check_banks.py" capture "$q/evidence" original-banks.json
run_study "$q/check_outputs.py" capture "$q/evidence" original-shared.json
run_study "$q/check_routed.py" . "$q/evidence" original-routed.json
run_study "$q/check_seeded.py" capture extra "$q/evidence" original-products.json
```

The archive flattens filenames. `data/parents.json` and `capture/capture.json` retain their basenames. The next two pairs carry `extra_` and `shift_` prefixes. The panel and seeded scores retain their basenames. Files under `shift_scores` gain the prefix `shift-`. `fp8/fp8.json` becomes `fp8.json`. Compare decoded values as gzip headers, elapsed times and receipts derived from timing records can differ.

After checking and saving the small results, remove only the private scratch created for this run. No shared model cache or system service needs to change.
