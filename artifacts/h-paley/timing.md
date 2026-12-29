# Two CPU timings of the same column search

For this job, srvmini3 was faster. The [fixed subset](singletons.md#replay) visits 17,862,020 eight-row panels, counts singleton columns and prints raw frequencies. We compared one process on each host using the same [C++ source](singletons.cpp) and flags. Neither process uses accelerator code. These runs omit the distance test and do not time all of order 128.

| Host | Compiler | Three measured runs in seconds | Median |
| --- | --- | --- | ---: |
| srvmini3, Darwin arm64 | Apple clang 21.0.0 | 1.34636, 1.34500, 1.34471 | 1.34500 |
| Spark, Linux aarch64 | GCC 13.3.0 | 2.27839, 2.26832, 2.25819 | 2.26832 |

The Spark median was 1.686 times the local median. These are timings under the conditions below. The compilers, OS, scheduling and co-resident load differ. Three runs do not estimate performance under other loads. This comparison says nothing about a GPU implementation.

[The runner](timing.py) checks the source hash, compiles in private temporary storage, checks the order-32 output, warms the order-128 sample once and measures three more executions. The clock includes process startup, enumeration and stdout collection. It excludes compilation, telemetry, network transfer, digest comparison and cleanup. Every run must reproduce the relevant [output hash](singletons.md#replay). The [receipt](timing.json) retains nanoseconds, warmups, source and binary hashes, compiler versions and samples of operating conditions.

## Service conditions

An initial screen deferred while GPU compute utilization read 96%. A separate inspection showed about 19 of 20 CPU cores idle, no reported pressure and zero GPU memory utilization. For this CPU-only comparison we used a lower-priority execution policy and a gate on CPU availability and memory activity. GPU compute utilization still read 96%. We did not attempt a GPU run or change service settings.

The Spark process requested a niceness increment of 19, Linux idle scheduling, a 512 MiB address-space limit and no visible CUDA devices for its children. A guard ran before compilation, before each execution and at the end. Each stored row lists available KiB, one-minute load, memory full and CPU some pressure averages over 10 seconds, idle CPU fraction, then two pairs of GPU compute and memory utilization percentages around the idle sample. The guard required at least 24 GiB available, load below two, zero reported pressure, at least 90% CPU idle time, zero in both GPU memory activity readings and idle scheduling for the runner. These are sampled conditions. No inference requests or service latency measurements were made by this comparison.

## Repeat

From the repository root, on a suitable local CPU use the first command below. The second form runs **on** a Linux Spark with the guard enabled, given standard input containing the same C++ source. The original Spark run sent the Python program as Python's command string and the same source bytes over standard input, with an outer 85-second timeout.

~~~sh
python3 -B artifacts/h-paley/timing.py
timeout 85 python3 -B artifacts/h-paley/timing.py --spark-stdin < artifacts/h-paley/singletons.cpp
~~~

The data are reproducible from the pinned inputs. Timing another run cannot authenticate the original wall times.
