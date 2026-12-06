# Spark exact-page execution

The isolated incremental page read costs 1.05–1.09 µs at median on warm addresses and 2.44–2.92 µs with rotating addresses. The current FP64 fixed screen costs 196–199 µs per additional guarded opening. Signed moment arithmetic dominates that implementation, even after moving the outward exponential across rows in parallel. The next device comparison needs a faster fixed exact stage before it can establish the cost of exploiting live opportunities. [Page samples](page-spark.jsonl) · [Selector samples](selector-spark.jsonl)

## Fixed stage and numerical checks

The screen uses the first eligible archived layer-0, KV-group-0 query of each fifth-panel prompt. It takes the last two named reads of the same-prefix fixed continuation F_batch8 and reconstructs the state after its earlier reads. The eight fixture prefixes span 56–186 openings. The device starts from the CPU's actual wide signed mass, numerator, stacked allowances, anchor, pivot and value-norm endpoints. Each tested page is 32 rows of BF16 K and V plus the two 128-byte coefficient tape lines containing its record. The final two named records are placed in dedicated device slots. [Archived reader and ledger](../../rekv-solve/directional/resident/fifth/README.md) · [Fixture identity and CPU pressures](fixtures.json)

The page path rebuilds the 8-bit K and 3-bit V proxies from raw BF16 words, regenerates the stacked coefficients, encloses exact and regenerated proxy weights, and updates all six heads' signed FP64 state. The guarded arm evaluates the outward binary64 check at each tested prefix and emits 1,536 BF16 bytes upon acceptance. The zero- and one-page controls reject, and the two-page control accepts. The two-page minus one-page timing prices an extra opening and check on one trajectory. The timed control runs the full guard at each step. The frozen CPU reader's early reject based on the distance term would reject two of the eight zero-page states and none of the one-page states. [Screen](page_screen.cu) · [File-page arithmetic](../../rekv-solve/directional/resident/file_pages.py) · [Certificate](../../rekv-solve/directional/resident/certificate.txt)

All eight fixtures matched the repository CPU oracle in the 32-group runs at both address extremes. Every compared candidate BF16 word matched and the two rejecting prefixes left the output untouched. The maximum signed-state comparison error, divided by the larger of 1 and the reference magnitude, was 2.13e-16. The maximum absolute pressure discrepancy was 1.59e-15. An independent ordinary FP64 dense calculation gave a worst terminal normalized error of 0.005312. The checked CPU arithmetic supplies the directed reference, and the ordinary dense calculation supplies an additional numerical check. [Page audits](page-spark.jsonl) · [CPU fixture results](fixtures.json)

## Paired page and state costs

All figures are CUDA-event µs per graph iteration. Cells give median / nearest-rank p95. Differences pair the arms within each repetition. The warm arm reuses the same page addresses. The rotating arm uses 2,016 banks for one group and 63 for 32 groups, each covering about 64 MiB across both named pages. One-page arms visit about 32 MiB of that backing. GB10 reports 24 MiB L2. Address rotation provides a memory-pressure sensitivity and leaves physical DRAM transactions unmeasured. The 32-group arm tiles eight captures over 32 independent device backing regions. [Raw samples](page-spark.jsonl) · [Summary code](summarize.py)

| Operation | 1 warm | 1 rotating | 32 warm | 32 rotating |
| --- | ---: | ---: | ---: | ---: |
| Additional raw page and tape lines, read-only control | 1.05 / 1.06 | 2.44 / 2.45 | 1.09 / 1.09 | 2.92 / 3.04 |
| Proxy reconstruction above one-page read-only control | 31.51 / 31.56 | 31.53 / 31.71 | 31.41 / 31.55 | 31.18 / 31.28 |
| Additional page and signed update, guard disabled | 185.90 / 185.95 | 187.36 / 187.50 | 187.59 / 188.88 | 188.91 / 189.06 |
| Additional page, update and directed guard, with conditional BF16 issue | 196.09 / 196.18 | 197.46 / 197.58 | 197.52 / 199.14 | 198.86 / 199.05 |
| Guard on a passing state, including its input image load | 12.14 / 12.16 | 12.10 / 12.11 | 12.17 / 12.20 | 12.21 / 12.23 |
| BF16 output write above the same passing guard | 0.10 / 0.11 | 0.09 / 0.10 | 0.07 / 0.10 | 0.07 / 0.17 |
| Extra same-CTA write and reload inside the two-page stage | 0.70 / 2.52 | 0.70 / 0.85 | 0.59 / 2.15 | 0.76 / 3.16 |
| Isolated same-CTA write and reload above a one-way state load | 1.46 / 1.50 | 1.48 / 1.64 | 1.50 / 1.51 | 1.49 / 1.52 |
| Separate producer and consumer above a one-way state load | 1.83 / 1.86 | 1.85 / 1.86 | 1.89 / 1.92 | 1.93 / 2.02 |

The numerical state occupies 6,384 bytes. The persistent layout totals 7,184 bytes including the shortlist allowance. Forced state preservation moves an 8,192-byte image each way. These are logical bytes. Global-memory timing can benefit from cache and overlap. The checked kernel uses 46,440 shared bytes per CTA including the image, staged page, query and scratch. CUDA reports 68 registers per thread and a maximum of two 256-thread CTAs per SM, one third of the maximum resident threads. The compiler reports zero bytes each for stack, local memory, spill loads and spill stores. The explicit checkpoint arms exercise actual global stores and reloads. Their costs can overlap the rest of the stage.

The graph tests use four warm-up graph replays and 30 interleaved paired samples. A warm graph averages 64 iterations and a rotating graph takes one iteration per bank. CUDA events bracket each graph. A separate wall clock includes graph submission and final event synchronization, amortized over the iterations. Transfers, initialization, audit copies and graph construction are outside the timing. In direct launches synchronizing the host between producer and consumer added a paired median of 3.77 µs for one group and 2.71 µs for 32 groups, with p95 of 4.02 and 4.16 µs. That comparison synchronizes once at the end on both sides and transfers no data to the host. [Timing and audit samples](page-spark.jsonl)

## Proposal costs and break-even

The cheap switch uses the same 128-byte count, IDs and packed six-list layout as the opportunity replay. It selects the first unread entry on the most pressured head's initial list, with earlier-head tie breaking. The isolated timing uses static fixture permutations and staged observed pressures. The fixed-next and cheap-next arms emit one action, with a cursor update for the latter. The corrected live selector and fixed-order comparator read their existing 216-byte synthetic packets and emit 64-byte orders. Proposal timing excludes list construction, certification and action execution. One switch dispatch and one complete live proposal have different scheduling costs. The host opportunity accounting includes the switch packet. [Opportunity replay](../opportunity/README.md) · [Switch timing source](selection_screen.cu) · [Corrected two-tail selector](../../rekv-solve/spark/live-selection/batch/optimized/README.md)

| Proposal comparison | One group, six synthetic cases | 32 mixed groups |
| --- | ---: | ---: |
| Cheap next action above fixed next action, paired median / p95 | 0.67–0.82 / 0.69–0.83 µs | 0.80 / 0.86 µs |
| Corrected two-tail order above fixed order, paired median / p95 | 1.19–9.41 / 1.20–9.44 µs | 9.37 / 9.48 µs |

The 32-group live order took 10.47 µs median and 10.98 µs p95. Four warm-up graphs and 30 paired 64-iteration samples used the 24 archived synthetic fixtures. All measured outputs matched the CPU or golden output. [Raw samples](selector-spark.jsonl)

The strongest tested fixed portfolio trailed by five group-pages across the 64 fifth-panel groups and three across the 64 fresh groups. Under an illustrative additive model this is 2.5 and 1.5 net group-pages saved per 32 nominal groups. A 9.48 µs batch proposal premium would need about 3.8 and 6.3 µs per skipped group-page before extra guard, state or synchronization costs. In the single-group screen, the fifth panel's five openings per 46 live decisions would fund about 0.11–0.27 µs per decision at the one-group isolated read costs alone. The measured 32-group page deltas are wall-critical batch costs when all groups do an extra opening, so they cannot be multiplied by the number of group-pages saved. Work can overlap across groups and a group without savings can determine latency. [Opportunity and byte ledger](../opportunity/README.md)

The fifth panel saved 71,424 logical bytes after charges. An extra 8 KiB write plus 8 KiB read at each of its 46 live decisions would add 753,664 logical bytes. The timing and byte comparisons both point to retaining state across decisions. The current signed FP64 arithmetic costs leave the optimized resident-stage and end-to-end break-even unanswered.

The screen implements fixed terminal continuation and issuance. A production integration still needs the initial scan and planning, compact-state ingest, complete page walk, checked dense fallback on rejection or unsupported arithmetic, and a timed comparison with dense attention and packed exact. Previous Spark BF16 and integer repair kernels use 128-row layouts with different guards. The previous scalar split replay restores K and V separately. These implementations exercise related paths while leaving the directional 32-row candidate's full-reader latency open. [Prior Spark device work](../../rekv-solve/spark/README.md) · [Integer repair and host-stop evidence](../../rekv-solve/spark/integer/README.md)

## Reproduction

Source baseline `f5e997abc7401e8858237a5cd9d0b5b4fc533692`. The run used NVIDIA GB10 `sm_121`, driver `580.178.04`, and CUDA Toolkit `13.0.88`. Prepare the binary input from verified fifth-panel capture files. The two local preparations using NumPy `2.0.2` yielded the same binary digest. Set `capture` to the BF16 capture directory and `out` to local scratch. Stage the generated binary and copied source files in an isolated Spark directory. [Pinned capture instructions](../../rekv-solve/directional/resident/fifth/README.md)

```sh
device=artifacts/rekv-followup/device
selector=artifacts/rekv-solve/spark/live-selection/batch/optimized
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
  "$device/prepare.py" "$capture" "$out/device-pinned.bin"
rtk proxy cp "$device"/{page_screen.cu,selection_screen.cu} "$out/"
rtk proxy cp "$selector"/{swap.cu,bench.inc,exp2.inc,two-tail.patch,synthetic-two-tail-python.bin} "$out/"
```

From Spark scratch, use the CUDA 13 compiler explicitly.

```sh
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-fno-strict-aliasing -Xptxas=-v -arch=sm_121 page_screen.cu -o page_screen
rtk proxy ./page_screen device-pinned.bin 30 64 64 > page-spark.jsonl
rtk proxy patch -p0 -o swap_two.cu -i two-tail.patch
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -Xptxas=-v -arch=sm_121 selection_screen.cu -o selection_screen
rtk proxy ./selection_screen synthetic-two-tail-python.bin 30 64 > selector-spark.jsonl
```

Summarize the archived receipts from the checkout root. Pass `--page` and `--selection` to use regenerated receipts.

```sh
rtk proxy python3 -B "$device/summarize.py"
```
