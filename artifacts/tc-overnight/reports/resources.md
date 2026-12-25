# What ran and what it cost

All times here are for this overnight extension. [The log](../plans/ledger.md) records changes, retries, decisions and stops. The [earlier sprint](../../tc-decision-sprint/README.md) and original CLI checkout have separate clocks. No inference service was stopped or reconfigured. The later offer of memory priority did not change the limits.

## Worker safeguards and usage

On Spark, [the wrapper](../checks/one_cpu.sh) used an exclusive nonblocking lock in private scratch, CPU-only execution with accelerator visibility disabled, single-thread library settings, niceness 15, an 8 GiB address-space limit, offline model loading and bounded runtimes. Before preflight it calculated a nominal kill margin before **09:50 UTC**, ahead of the 11:00 UTC user deadline. [The guard](../checks/night_guard.py) required at least 20 GiB MemAvailable, GPU utilization below 15%, one-minute load below 4 and memory PSI full avg10 printed as `0.00`. Missing or malformed readings reject. Preflight and polling are sampled protection, with possible changes in load between checks.

| Work | Wrapped attempts | Sum of recorded spans | Allowance |
|---|---:|---:|---:|
| Selection including probes, verification, interrupted work and timing | 94 | 24,207.851 s | 27,000 s |
| Shared products through the first snapshot | 27 | 1,286.667 s | |
| Additional shared-bank tests | 4 | 27.019 s | |
| All shared work | 31 | 1,313.686 s | 9,000 s |

Each span begins at the first captured guard timestamp, rounded down to a second, and ends at the later last modification of the job's output and log. This is a proxy for occupied worker time. It counts failed attempts. It omits transfer and staging, external probes, work before the first captured timestamp and any delay after the last write. Spans include model setup and product work in each recorded attempt. They should **not** be added to component times covering the same operations. The two final point attempts took 1.738 s in total under the 180 s allowance, including the failed path conversion.

Of the first 121 attempts, 52 ended with a blocked guard reading. GPU activity accounted for 16, memory pressure for 35 and both for one. Four were stopped at their initial sample. Across passing readings the first snapshot had at least 25,588,304 KiB available, at most 2.54 load and 0% reported GPU utilization. The second had at least 28,790,776 KiB, load at most 0.43 and 0% reported GPU utilization. These readings do not certify continuous idleness or inference latency.

* [First metadata capture](../checks/worker.json) and [summary by stage and attempt](worker.json) cover 1,906 checks, 2,269 nonlog files and 57 script entries.
* [Final increment](../checks/worker-close.json) rechecked prior metadata before recording the last four jobs. The [combined check](resource.json) covers 125 attempts, 1,965 guard samples, 2,324 nonlog files and 64 script entries. The [first](../checks/worker_report.py) and [combined](../checks/resource_report.py) programs match nonlog worker results and scripts to the local copies by size and digest. Raw logs are only partially retained. The two snapshots preserve the guard events and raw file metadata.
* After checking the precise private directory, ownership, no other users or mounts in it, idle lock, receipts and digests, the overnight worker scratch was removed at approximately 09:28 UTC. The earlier checkout and inputs were left in place. All further work used local proofs and compact evidence. The original prompts, weights and large intermediate tensors are outside this bundle.

## Local costs and interpretation

The [local receipts](../checks/offline-times.json) record 24 selected report runs, including two timing reports, using Python 3.11.15 on arm64 macOS. Their wall times sum to 40.533 s and the largest reported child peak RSS is 114,130,944 bytes. The measurements include interpreter startup. See [the timing wrapper](../checks/charge.py) for the convention. These are individual recorded runs, not an estimate of every offline operation. They exclude development, the full regression runs, proof checking, independent audits, coordination and acquisition. [Query-path timings](cutoff.md), [policy comparisons](timing.md) and [product accounting](shared.md) address different decisions and workloads.

The allocation and guard checks replay from retained metadata. They do not independently reconstruct host state or benchmark clocks. For a new run retain failed launches, repeated queries, exact comparisons and fallbacks on the same basis. Never transfer this acquisition to the live coordination host as a fallback.
