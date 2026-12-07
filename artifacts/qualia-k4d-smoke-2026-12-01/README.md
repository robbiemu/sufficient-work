# K4d Qualia smoke test

## Grant and preflight

On Dec 1, 2026, Qualia Free showed **54.00 compute credits**, with **50.00 expiring Dec 2**, 4.00 monthly credits for models on CPUs, and 0.00 used that week. The account displayed a date-only expiry. The public pricing page shows **Dec 2 at 1:00 p.m. EST** as the offer cutoff and gives new Free accounts 24 hours to use the bonus. The account-specific timestamp is unverified. [My usage](https://app.quadrillion.ai/settings/usage) · [Qualia pricing](https://quadrillion.ai/pricing)

The picker offered one L4 with 24 GB VRAM, 8 CPUs and 32 GB RAM. It showed 0.94 credits/hour reserved, 1.16 on-demand and 0.70 preemptible. The planned on-demand option would cost **0.58 credits for 30 metered minutes** at the listed rate. Minimum billing and provisioning charges were unverified. The Free billing page showed payment setup on upgrade. Qualia documents pausing at the Free limit and prepaid auto-reload on paid personal plans. The workspace budget screen offered a weekly credit cap, and the manual picker showed the rate and Add Compute. A grant-specific charge preview and a 30-minute allocation cutoff remain unverified. Qualia documents idle shutdown with a warning. [Plan and billing](https://app.quadrillion.ai/settings/billing) · [Account and credits](https://docs.quadrillion.ai/account-and-organization) · [Compute controls](https://docs.quadrillion.ai/kernel-toolbar#add-gpus-and-cpu-nodes)

The preflight ran on the workspace CPU, and the balance held at 54.00 through those checks. Settings → Privacy → **Help improve our AI models** was On. The checks used public repository code and generated fixtures. [Workspace](https://app.quadrillion.ai/w/workspace-c589c27f-95cc-4737-a08a-1750a550e102) · [Privacy settings](https://app.quadrillion.ai/settings/privacy)

## Pinned checkout and inputs

Files → Clone from GitHub successfully cloned the public repository in the named workspace. Sharing requires a paid plan in that workspace. The CPU terminal verified detached HEAD at `a11ed6000781f682c49ba25e4d9e5c063c42db6f` and the presence of K4d. The workspace file `k4d-public-pin.txt` records the verification. [Public revision](https://github.com/robbiemu/sufficient-work/tree/a11ed6000781f682c49ba25e4d9e5c063c42db6f) · [Files entry point](https://docs.quadrillion.ai/file-explorer#clone-a-repository)

```sh
pin=a11ed6000781f682c49ba25e4d9e5c063c42db6f
(git cat-file -e "$pin^{commit}" ||
  git fetch --depth=1 https://github.com/robbiemu/sufficient-work.git "$pin") &&
  git switch --detach "$pin"
git rev-parse HEAD
git status --short --branch --untracked-files=no
test -f investigation/a80c8950-568f-4503-9c30-443017642a57.md
```

The two workload manifests pin PG-19 books, RULER seeds and generator, the Qwen2.5-1.5B-Instruct model revision, positions and per-layer SHA-256 hashes. The selected Git revision ships those manifests and derived ledgers. The frozen row-level `layer_*.npz` captures are absent from the checkout. The original capture calls the pinned MLX Metal backend, and no hash-matched recapture was available in Qualia. The local smoke used NumPy PCG64 seeds 20261329 and 20277585 with exact BF16 dyadic input values, head dimension 128, 12 query heads in two six-head KV groups, and four successive query positions beginning at histories 128 and 16,384. It used the current exact row and the same Q/K/V words for the dense and coded paths. The report records all little-endian input hashes. [Original manifest](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/artifacts/kv_decoder_trace_manifest_16k.json) · [Follow-up manifest](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/artifacts/kv_decoder_trace_manifest_16k_follow_up.json) · [Synthetic results](cpu-smoke-results.json)

## Checks completed

On Qualia's workspace CPU (Linux x86-64, Python 3.12.15, NumPy 2.5.5), both public entry points exited 0. The dense reference checked eight adversarial BF16 fixtures, 54 head outputs each. The scalar100 audit checked 31 exact grid midpoints, 12,247 BF16 boundary pairs, finite edge rows and a forced completion. Qualia Files has the resulting `k4d-cpu-preflight.txt`. [Audit log](qualia-cpu-preflight.log)

```sh
PYTHONDONTWRITEBYTECODE=1 python3 scripts/kv_cert_reference.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/replay_kv_proved_scalar100.py self-check
```

On the local arm64 CPU (Python 3.13.3, NumPy 2.4.6), the shipped coded-value CLI independently computed dense binary64 outputs and certified all 48 heads per method at each context length. The 128-history case audited all eight groups with exact integer BF16 dots and directed Decimal dense output. The 16K case audited one prespecified group with that stronger reference and ran the binary64 comparison for all eight. The largest certified normalized error was 0.045000000288, below 0.05. The two coded streams used zero exact-shift rereads and zero dense completions. The 128-token layout is a logical record model using the same adaptive output. [Replay code](cpu-preflight.py) · [Commands and CPU timings](synthetic-preflight.log)

The shipped corrected scalar100 ledger verifier also accepted all 7,168 archived groups at the pinned revision. That verifier checks the shipped materialized results. The 7,110-of-7,168 result at 44% comes from the separate tight-offset cache-line model. [Ledger audit](published-ledger-check.log) · [44% source](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/records/7697b28c-157f-4341-beeb-c184a265bbe7.md)

Run the local reproduction from the pinned public checkout with NumPy 2.4.6:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 /Users/Shared/Public/Github/sufficient-work/artifacts/qualia-k4d-smoke-2026-12-01/cpu-preflight.py /tmp/k4d-cpu-smoke
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 scripts/replay_kv_proved_scalar100.py publish \
  artifacts/kv_decoder_proved_scalar100_groups_16k.jsonl.gz /tmp/k4d-checked-ledger.json
```

## Bounded device test

Validate a fused BF16 grouped-query decode baseline first. One possible driver uses PyTorch `sdpa_kernel(SDPBackend.FLASH_ATTENTION)` with `enable_gqa=True`, dropout 0, and no causal mask for a single terminal query whose input is already the complete causal prefix. Confirm the dispatched kernel, compare its returned vector with the public directed dense reference, and hold the raw BF16 operands, prefix, scale and six-head target fixed for both paths. Use the published fixed INT8 value stream as the first coded control. Its append-time row bound leaves a 0.005 normalized arithmetic budget. The candidate's returned vector needs a corresponding arithmetic enclosure and an exact completion if a head cannot certify. The published repository has CPU replays and Metal experiments. A certified CUDA path remains to be validated. [K4d acceptance criterion](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/investigation/a80c8950-568f-4503-9c30-443017642a57.md) · [Coded reference](https://github.com/robbiemu/sufficient-work/blob/a11ed6000781f682c49ba25e4d9e5c063c42db6f/records/6a4be122-e7f8-4c8f-9f5f-89bca61cd459.md) · [PyTorch SDPA](https://docs.pytorch.org/docs/2.15/generated/torch.nn.functional.scaled_dot_product_attention.html)

Use paired samples with identical documented cache conditions and report p50/p95 wall time for the operator, using CUDA events for on-stream timings and host measurements for synchronization or host work. Cover all passes, including score and weight buffers, metadata, packing and staging traffic, transfers, rereads and fallback or completion. Collect device DRAM bytes only with working hardware counters and associate every measured pass with its operator. Time and profile append as its own phase. [Nsight Compute profiling guide](https://docs.nvidia.com/nsight-compute/ProfilingGuide/)

## Agent-managed arm

The supervised Qualia agent ran the shipped dense and scalar100 reference checks and staged `k4d-agent/k4d_smoke.py`, `experiment-manifest.json`, `fixture-manifest.json` and `preflight.log` in the private workspace. The six Q/K/V array hashes across the two synthetic contexts match the local smoke. The agent's short fixed-INT8 CPU audit reported a maximum actual normalized error of about 0.00144 across its 48 heads. The CUDA entry point is a staged fused dense baseline with 30 warmups and 100 timed calls. A certified CUDA candidate remains an implementation gap. [Qualia workspace](https://app.quadrillion.ai/w/workspace-c589c27f-95cc-4737-a08a-1750a550e102) · [Independent fixture hashes](cpu-smoke-results.json)

```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python k4d-agent/k4d_smoke.py preflight
```

The agent removed the unstarted entry created during inspection. Automatic approval review rejected the first execution handoff because the SKU's promotion-specific debit and immediate release were unverified. At that point Compute / GPUs showed 54.00 credits remaining, 0.00 of 0.58 credits used, and Workspace CPU only. [Qualia usage](https://app.quadrillion.ai/settings/usage)

### Approved L4 allocation and release

Roberto then authorized one dense-only attempt with idle removal as a fallback. The supervised approval card showed one on-demand L4 at **1.16 credits/hour** and automatic removal after **15 idle minutes**. The **0.58-credit workspace cap** was the allowance for 30 metered minutes at that rate. The cap was set to included compute by leaving **May draw from your compute credits** off. [Qualia workspace](https://app.quadrillion.ai/w/workspace-c589c27f-95cc-4737-a08a-1750a550e102)

The benchmark finished on Dec 1, 2026, and the L4 was removed via Compute / GPUs → Remove → Remove GPU. Compute / GPUs showed Workspace CPU as the sole node immediately after release and again after usage settled. The final display showed **0.13 of 0.58 credits used**, with **53.87 total** and **49.87 promotional** credits remaining. The respective starting balances were **54.00** and **50.00**. The account displayed Dec 2 as the promotional expiry. [Qualia workspace](https://app.quadrillion.ai/w/workspace-c589c27f-95cc-4737-a08a-1750a550e102)

### Fused dense baseline

The L4 probe and benchmark exited with code 0. The device was an NVIDIA L4 with 23,034 MiB reported by `nvidia-smi`, driver 580.178.04, PyTorch 2.11.0+cu128 with CUDA runtime 12.8, Python 3.12.15 and NumPy 2.5.5 on Linux x86-64. PyTorch forced the `FLASH_ATTENTION` backend. The workspace retains `k4d-agent/k4d_smoke.py`, `fixture-manifest.json`, `gpu-environment-probe.log`, `gpu-baseline.exit-code`, `gpu-baseline.stdout-stderr.log` and `cuda-dense-draft.json`. [Qualia workspace](https://app.quadrillion.ai/w/workspace-c589c27f-95cc-4737-a08a-1750a550e102)

The executed benchmark command, with a 300-second timeout, was

```sh
bash -o pipefail -c 'timeout 300s env PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python k4d-agent/k4d_smoke.py gpu-baseline --warmup 30 --repeats 100 2>&1 | tee k4d-agent/gpu-baseline.stdout-stderr.log; result=${PIPESTATUS[0]}; printf "%s\n" "$result" | tee k4d-agent/gpu-baseline.exit-code; exit "$result"'
```

All 96 head outputs across the 16 synthetic rows passed the post-run normalized-error audit at 0.05. Each history contributes two KV groups and four queries per group, with six heads per query. These are the ranges of the individual group/query p50 and nearest-rank p95 statistics over 100 CUDA-event measurements after 30 warmups. The buffers were reused warm. The timing excludes transfers, setup, append and audit. The local CSV transcribes the original log with rounded display precision. [Per-query timings and six-head audit](gpu-baseline-audit.csv)

| Initial history | Group/query rows | p50 range (µs) | p95 range (µs) | Largest normalized error |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 8 | 56.32–75.26 | 78.85–113.66 | 0.000570774 |
| 16,384 | 8 | 58.37–73.73 | 76.80–108.54 | 0.0000480651 |

This run covers the synthetic baseline. Hardware-counter device bytes and append timing are unavailable. A paired measurement needs a certified CUDA value path that encloses the actual returned vector at the fixed six-head tolerance and includes the cost of metadata, intermediate scores, staging, rereads, exact completions and fallback. The 44% figure remains a modeled cache-line ledger.

## Notebook arm

The notebook arm is pending. The one approved L4 allocation produced the agent-managed baseline, and the certified CUDA value path remains the implementation gap for the comparison.
