# Sampled BF16 values on the M3 Max

An on-device gather reproduced every issued FP32 word at two SmolLM3 PG-19 64K layer-17, group-0 calls. Deferring the gather until a head could pass its directed check reduced 165 and 147 Metal submissions to four each. The complete BF16 reader still finished first in every paid pair. This closes the timing screen on these operands before feedback generation. [Paid trials](deferred.json) · [Raw-operand checks](checks.json) · [Independent audit](review/review.md)

| Development query | Sampled eager median | Sampled deferred median | Complete certified median | Paired median deferred minus eager | Deferred faster than complete |
| --- | ---: | ---: | ---: | ---: | ---: |
| 382, warm | 3,812.21 ms | 3,621.75 ms | 387.68 ms | −190.99 ms | 0/6 |
| 383, seal | 2,069.42 ms | 1,930.53 ms | 386.44 ms | −139.75 ms | 0/6 |

Each arm reads the same four BF16 queries, keys and values at its published state. The two sampled arms buy the progressive 3+1 key prefix, exact witnesses, shared marks, sample addresses and actual stop. The GPU decodes indexed BF16 values in place, sums with two FP32 words per coefficient and returns FP32. Both guards still use the sampled values on the host. Complete uses MLX fused dense attention on resident BF16 K/V, expands its BF16 result into FP32 words, and certifies those words against original K/V with a deterministic, 256-row-block binary64 interval scan. The paid wall clock includes synchronization and the actual final check. Each phase ran the six permutations of the three arms. Full-model generation, both writers' chronological latency and hardware DRAM traffic are outside this measurement. [Paid implementation](paid.py) · [Deferred implementation](deferred.py)

## The pre-screen

The issuer adds nonnegative output-dependent penalties to its computed Bennett radius $b$. With lower denominator endpoint $D_L$ and energy lower bound $Q_L$, the lower endpoint already fails for every proposed vector when $b^2>D_L Q_L/400$. The pre-screen compares the three binary64 endpoints as exact rationals. Equality continues to the vector check. The anchor, marks, traversal and spending advance at every level. Eager and deferred both omit the obsolete nominal CPU tail numerator. The timed gains cover the skipped GPU submissions and the skipped host residual, distance and endpoint checks. [Exact implementation](deferred-measured.py)

| Measured quantity | Warm | Seal |
| --- | ---: | ---: |
| Pool / tail rows | 65,280 / 191 | 65,408 / 64 |
| Distinct sampled pool V rows | 944 | 317 |
| Actual distinct packed K and tail K | 4,415,872 B | 3,837,440 B |
| K fetched with the 4 MiB LRU, including directory and tail | 4,422,528 B | 3,837,440 B |
| K request equivalents with zero line retention | 37,697,408 B | 19,178,496 B |
| Distinct raw V, including tail | 290,560 B | 97,536 B |
| Host/device explicit exchange, eager → deferred | 625,764 → 30,040 B | 242,136 → 11,296 B |
| Sum of distinct V payloads per dispatch, eager → deferred | 11,434,752 → 594,432 B | 3,459,584 → 194,560 B |
| Levels evaluated / radius rejections / GPU calls | 165 / 161 / 4 | 147 / 143 / 4 |
| Maximum sampled directed bound / observed error | 4.565% / 0.858% | 4.876% / 0.694% |
| Maximum complete deterministic bound | 0.103% | 0.136% |

The norm adds 128 B per sampled call. The K LRU serves serialized bytes and charges every miss. The V count deduplicates within each dispatch. Explicit exchange covers IDs, split weights, two shape payloads and output readback. The partial-buffer counter prices the distinct extent once per write and read. The shader can repeatedly request a shared denominator. Hardware caches affect physical transactions. The statistical certificate covers each head under the issuer's ideal independent row-mark model. Direct dense reconstruction reproduces all 512 sampled FP32 words and the first-entry, heavy and union digests on both fixed calls. [Counters and bounds](deferred.json) · [Reconstruction](check_receipts.py)

At the warm query the final four heads together need 944 pool rows and 191 suffix rows. A single granted joint reduction reads 1,135 distinct V rows. In 24 balanced rounds its median wall time was 255 µs, versus 546 µs for complete weighted V reduction and 389 µs for native fused dense attention. At the seal the medians were 207, 475 and 399 µs. Both value reducers receive their precomputed row coefficients for this component comparison. Its paired median advantages over fused dense were 126 and 173 µs. Warm sampled p95 was 1,446 µs. The paid trials above establish how much time sourcing and checking those operands actually took. [Component samples](component.json)

## Capacity and publication

The sampled device path accepts at most 2,048 rows per dispatch. IDs and weights reserve 73,728 B, 64 stripes of partials reserve 264,192 B and the output reserves 2,048 B. Total fixed workspace is 339,968 B, with 2,112 B threadgroup-local storage per active group. The raw device V bank reserves 16,760,832 B. Metal reported 18,628,608 B after initializing the sampled-only driver. A larger dispatch returns admission failure. Each native complete phase started at zero MLX active bytes, allocated 33,522,688 B for its inputs and returned to zero after release. MLX reported 33,593,344 B after warm execution with the inputs still live.

The host keeps the 4 MiB line cache plus event arrays, exact rows, intervals, frontier and guard state. An untimed eager profile measured incremental tracked peaks of 56,179,497 B warm and 44,531,805 B at seal. The complete guard peaked at 1,359,520 B at both calls. This profile covers the earlier eager implementation. The first measured query can initialize its exact BF16 lookup table. The fixture arrays, writer, native/driver allocations and on-chip storage have separate accounting. The sampled device bound and LRU payload limit apply to two components of the full reader. [Workspace observations](profile.json)

Sealed progressive K occupied 13,263,232 B and 13,288,704 B. The sampled-only run measured the 128-row seal at 12.181 ms, writing 6,656 B base, 2,048 B fine and 16,768 B rank plus directory state. The positional raw V append copied one 256 B row in 9.125 µs warm and 21.500 µs at seal. The native complete input banks were populated before its reader stopwatch. These publication observations are separate from the paired reader times.

## Reproduce

Use Python 3.12.10, NumPy 2.5.5, MLX 0.32.5, Apple Silicon and Xcode. The measured machine is an M3 Max. The base checkout is `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`. Its measured overlay includes the progressive-prefix producer, cadence and reader, the native-buckets replay and the reviewed directed-sampled-output gate and replay. The upstream paths and SHA-256 digests are recorded alongside the exact raw fixture and measured sources. The archived `common.py` reads the checkout and capture paths from the environment. The pins distinguish this portable source from the measured revision. [Input and evidence pins](pins.json)

Copy this packet into a writable scratch directory. From that copy, set `K_BOUNDED_REPO` to the checkout root and `K_BOUNDED_RAW` to the authenticated SmolLM3 64K development layer-17 NPZ. Set `PILOT_PYTHON` to assertion-enabled native Python and `PYTHONPATH` to the installed MLX module directory as needed. Check the original receipts before timing a new run. Its latency samples may differ.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PILOT_PYTHON" -B check_receipts.py
rtk proxy "$PILOT_PYTHON" -B prepare.py
rtk proxy xcrun clang -O3 -fobjc-arc -dynamiclib -framework Foundation -framework Metal driver.m -o driver.dylib
rtk proxy "$PILOT_PYTHON" -B bench.py --trials 24
rtk proxy "$PILOT_PYTHON" -B paid.py --rounds 4
rtk proxy "$PILOT_PYTHON" -B paid.py --profile
rtk proxy "$PILOT_PYTHON" -B deferred.py --build-driver
rtk proxy xcrun clang -O3 -fobjc-arc -dynamiclib -framework Foundation -framework Metal driver-sampled.m -o driver-sampled.dylib
rtk proxy "$PILOT_PYTHON" -B deferred.py --trials 6
```

The six balanced trials used `deferred-measured.py` at SHA-256 `204577e55ac77cf80b0feec1ff4becad101a26c3fe8338b82da3d390bf65bbc1`. The archived `deferred.py` cycles the permutation index modulo six for longer repetitions. The checker verifies that single source difference and independently reconstructs each set of 512 sampled output words from dense original BF16 operands and the completed clock tape.
