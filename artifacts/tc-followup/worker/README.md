# CPU allocation and preservation

The [worker rules](../plans/worker.md) governed the new measurements. Between 21:25:01 UTC on 25 December and 03:41:24 UTC on 26 December we recorded 154 nonoverlapping job intervals. No GPU work or service changes. All 1,601 numerical files were recovered and checked against their remote digests before cleanup. The verified local numerical files total 554,824,533 bytes. The two original global numerical curve tables are gzip-compressed locally. Their decompressed digests are used in the comparison.

| Job group | Attempts | Recorded seconds | Of which nonzero exits | Limit |
|---|---:|---:|---:|---:|
| Selection including shared inputs | 110 | 15,461 | 3,330 | 16,200 |
| Calibration | 24 | 677 | 3 | 4,200 |
| Replays | 20 | 173 | 2 | 1,800 |

The [ledger](ledger.json) uses integer UTC end minus start, including verification and interruption within the wrapper. A short attempt can contribute zero. The [checker](ledger.py) identifies every job group. The first group includes the public file preparation, verification, initial acquisition and Qwen activation bank recovery shared with C. The inputs, wheels, prepare, primaryinput, steps, xfetch, xprep, mmlu, recap, freshprep and latefetch entries total 89 seconds, including 27 for recap. The Qwen selection attempts beginning with qfirst, qrest or qpanel cost 5,821 seconds. The late-key line sweeps took 430 seconds, the all-layer sweeps 417. The global menu and seven row searches on old tables are the 50-second replay `order01`. Counts are rounded at job boundaries. The administration of the private directory, staging and transferring files, time between jobs, source and inventory comparisons outside the wrapper, and light checks on the coordination host are separate. We have no complete clock for them. Use the per-method clocks for comparisons of resident requests. Adding those clocks to this ledger would double count work.

## Stops and corrections

* There were 2,198 recorded [guard](../../tc-overnight/checks/night_guard.py) observations within attempts. Of these, 28 terminated their job with code 75, 26 for GPU utilization and two for pressure. No failed observation was followed by another observation in that attempt. The lowest passing memory reading was 25,880,968 KiB, highest passing load 2.09 and highest passing GPU utilization 0%. Full pressure displayed 0.00 for every pass. Nothing here assumes unattended capacity between samples. The poll tests elapsed time at program boundaries. The largest gap between integer-second records, including starts and ends, was **31** seconds. This is not continuous monitoring.
* Six code-1 stops remain charged. `smoke01` exposed a model attribute mismatch. `smoke02`, `qfirst02` and `qrest01` hit allocation failures under the private limit. The later acquisitions chunked the work and kept the limit in place. The two stopped Qwen script revisions are in [stopped](stopped/). `orderorient01` stopped on the residual assertion, then `orderdiagnose01` on a singular matrix. The [repetition check](../plans/repeated.md) retains all observations. `qpanel05b2` ended with status 143 at 100 seconds. None of these exits constitutes experimental evidence of infeasibility. A stopped interval can include earlier complete receipts which remain charged and can be reused.
* All other 119 attempts completed. Irregular intervals and reruns remain in the denominator. No time was subtracted for overlap with live inference. We used the [one-thread wrapper](../../tc-overnight/checks/one_cpu.sh) with a private exclusive lock, CPU-only environment, 8 GiB address space, niceness 15 on computations, and both per-command and absolute deadlines. Staged scripts use relative paths inside that private layout. The [source check](staged.sha256) maps its 106 final regular script and plan files to the repository. A last copy is not a history of every intermediate version. Individual results with embedded code digests identify the versions that produced them.
* Each of the 154 complete job logs was checked locally against its final worker digest. Only whitelisted fields are included here. Raw operator logs, service names, model files and tokenized panels are outside this package. The sorted numerical file list has digest `50760f1a158ddcd02ff2c73d4876c8474acf8d7dd63f6816ea107b47b95b97a0`. [Local mapping](inventory.json). Digests check integrity relative to these receipts. They do not prove provenance or machine behavior.

At 03:43:05 UTC the guard still passed. Under the idle lock we checked ownership, directory identity, top-level contents, mounts, log completions and the final numerical list. We removed only the newly allocated private directory using symlink-safe deletion and confirmed its absence. Earlier checkouts, environments and outputs were left in place. No running worker jobs from this sweep remain.

## Check without a model

From the repository root, use Python 3.11 or newer with assertions. The first command checks source digests. The other two verify the nonoverlap, charges, guard readings and complete numerical receipt list.

```sh
X=artifacts/tc-followup
shasum -a 256 -c "$X/worker/staged.sha256"
python3.11 -B "$X/worker/ledger.py"
python3.11 -B "$X/worker/inventory.py"
```

The creation options `--logs` and `--new` require the original private logs or sorted digest list. They are unnecessary for replay. The numbers above refer to this follow-up only. [Earlier resource statement](../../tc-overnight/reports/resources.md).
