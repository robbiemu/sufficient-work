# Does the 7B saving survive stronger direct arithmetic?

[Protocol](width-test.md) · [Arithmetic and scope](arithmetic.md) · [Initial comparison](../RESULTS.md) · [Reproduction](../REPRODUCE.md)

This comparison is retrospective. It uses exactly the same 182 refresh projections, prior tolerances and 64 ordinary requests per projection as the initial 7B comparison. The 26 comparison layers supply no new holdout. The primary study retains its original verdict.

## Why repeat this part?

On the first run, direct encountered 88 arbitrary-width chunks per order. All came from down projections. Only that family made the exact-first screen faster in aggregate. A simple alternative was to use direct on the other six families and the local mask screen with exact pricing on down projections. Each down projection has its own activation bank. Combining the recorded components therefore retains the sharing among the other six families.

The attributed saving of that combination over `bounded_cost` was 0.1125–4.4364 s over 256 prefix and order pairs, with the combination ahead 256 times. Waiving the latter controller's polling and encoding reduced the minimum to 0.041596 s. This sum mixed separately ordered measurements and omitted dispatch. It motivated the rerun.

## What the rerun changes

All thirteen methods get the [same additional arithmetic check](norm_split.py). For a long activation vector that fails the first digit test, see whether each digit vector has small enough total magnitude to make all partial products exact. Keep the arbitrary-width fallback for any unresolved check. The eleven original methods keep their old decision rules.

* `bank_price` uses `direct` through input width 8,192 and `bounded_price` above it.
* `bank_mask` uses `global` through that width and `decision` above it.

The [two rules](wide_rules.py) were fixed before this timing and chosen after the original measurements. Each has fresh caches and pays for its own dispatch and products. There is no oracle choice by layer or prefix. All methods receive ordinary requests only. Each order is paired **within this run**. The process history and the ordering of methods differ from the initial study. Differences across runs cannot isolate the effect of the changed arithmetic.

[Replay](replay_width.py) checked 5,045,056 cell comparisons and 559,104 certified replies in all four orders, with zero disagreements. The uncertified floating method differed on 0 of 46,592 replies. Per order, 432 of 11,648 budgets required a tradeoff between feasible masks. Counts include repeated budgets.

## Through delivery and disposal

Times are seconds. Ranges cover all four orders. The first two columns cover method work through delivery. Disposal is the service and activation cache release at 64. The resident total adds local operand reads and raw-array release. The cold total also includes captures, earlier budget acquisition, startup and outer polling. Each includes disposal. Fallback counts maps that upgraded a provisional answer to a complete solve during the ordinary calls. An early direct solve need not register such a switch.

| Method | Call 1 | Call 64 | Disposal | Resident total | Cold total | Cold mean | Fallback |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `direct` | 73.7302–74.4752 | 73.7368–74.4820 | 0.0056–0.0802 | 102.3520–103.0978 | 1023.2261–1023.9718 | 1023.5379 | 0 |
| `signed` | 73.8828–74.5010 | 73.8894–74.5076 | 0.0058–0.1071 | 102.5048–103.2243 | 1023.3788–1024.0983 | 1023.7997 | 0 |
| `cost_first` | 80.2733–81.5598 | 82.4096–83.6576 | 0.0072–0.1288 | 111.0265–112.2748 | 1031.9005–1033.1489 | 1032.7482 | 0 |
| `price_first` | 82.1527–84.0608 | 89.4134–91.1664 | 0.0087–0.1376 | 118.0541–119.7851 | 1038.9281–1040.6592 | 1039.6741 | 0 |
| `bounded_cost` | 70.6042–71.6091 | 70.6108–71.6156 | 0.4784–0.6096 | 99.8299–100.7037 | 1020.7040–1021.5777 | 1021.2669 | 1 |
| `bounded_price` | 78.4604–79.3030 | 81.3645–82.2142 | 0.2749–0.3535 | 110.2490–111.1180 | 1031.1231–1031.9920 | 1031.3949 | 37 |
| `decision` | 61.0061–61.5183 | 61.0205–61.5328 | 0.0959–0.1997 | 89.8298–90.2384 | 1010.7038–1011.1125 | 1010.9534 | 37 |
| `global` | 49.9029–50.6605 | 50.7229–51.5242 | 0.1542–0.2444 | 79.5769–80.2885 | 1000.4510–1001.1626 | 1000.6856 | 5 |
| `float` | 47.3153–47.5710 | 47.3214–47.5769 | 0.0043–0.0969 | 76.0278–76.1916 | 996.9019–997.0656 | 996.9557 | 0 |
| `global_price` | 74.1457–74.8606 | 78.1997–78.9319 | 0.4789–0.5714 | 107.2882–108.0822 | 1028.1622–1028.9563 | 1028.6871 | 5 |
| `limited` | 73.8669–74.7487 | 74.0418–74.9235 | 0.0059–0.1281 | 102.6573–103.6612 | 1023.5313–1024.5353 | 1023.9283 | 0 |
| `bank_price` | 68.2150–69.3385 | 69.8321–70.9554 | 0.1192–0.2320 | 98.5610–99.7970 | 1019.4350–1020.6711 | 1019.9977 | 1 |
| `bank_mask` | 49.0428–49.4427 | 49.0514–49.4514 | 0.1596–0.2450 | 77.8206–78.2521 | 998.6946–999.1261 | 998.9109 | 3 |

## Does the stopping point matter?

Here **direct minus exact first** is the mean difference in seconds at call 64. Each pair uses one run and one stopping point. The first experiment went on to test boundary budgets. Its eventual teardown cannot be used as the release time after call 64.

| Experiment | Through delivery | Including disposal |
| --- | --- | --- |
| Original | 16.2969 | unmeasured |
| Stronger control | 2.7699 | 2.2710 |

**The width rules at call 64.** Seconds saved against the fastest other eligible method, chosen afresh in each order, with its polling and reply encoding free. A negative value means that rival was faster. The price comparison can change sign in one order when the service is released. The shared read and raw disposal terms cancel in paired differences.

| Rule | Through | Order 1 | Order 2 | Order 3 | Order 4 |
| --- | --- | --- | --- | --- | --- |
| bank_price | Delivery | 0.5498 | 1.3277 | 1.6610 | -0.3500 |
| bank_price | With disposal | 0.9228 | 1.6869 | 2.0202 | 0.0275 |
| bank_mask | Delivery | 1.2688 | 1.9229 | 2.3896 | 1.3193 |
| bank_mask | With disposal | 1.2583 | 1.9165 | 2.3848 | 1.3186 |

## Exact mask and first price

At 64 with release, each entry is the fastest other eligible method's time minus the candidate's, in seconds. A positive minimum wins in all four orders. Poll and encoding discounts help only the rivals. The deep sensitivity also waives their recorded searches, gate checks, packet conversion and, for eager direct and signed arms, setup outside the initial product. The latter discount can overlap with polling. Every rival still pays the measured release. The order and layer counts use the polling and encoding discount. The last column restricts rivals to the [five direct methods](../README.md#the-comparison), excluding the candidate.

| Candidate | Recorded | Discounted | Deep | Orders / 4 | Layers / 26 | Direct rivals |
| --- | --- | --- | --- | --- | --- | --- |
| `direct` | -3.8163–-3.0314 | -3.8207–-3.0359 | -4.2799–-3.4983 | 0 | 0 | -0.0948–0.3539 |
| `signed` | -4.3271–-3.4273 | -4.3314–-3.4318 | -4.7735–-3.8942 | 0 | 0 | -0.5518–-0.1147 |
| `cost_first` | -13.7139–-12.2694 | -13.7183–-12.2739 | -14.1603–-12.7363 | 0 | 0 | -9.9386–-8.7641 |
| `price_first` | -21.2241–-18.3635 | -21.2285–-18.3680 | -21.6706–-18.8304 | 0 | 0 | -17.4489–-15.3761 |
| `bounded_cost` | -2.1427–-0.0329 | -2.1471–-0.0374 | -2.5892–-0.4998 | 0 | 3 | 1.6325–2.9545 |
| `bounded_price` | -11.6881–-10.6637 | -11.8394–-10.6682 | -12.3001–-11.1306 | 0 | 0 | -8.1470–-7.6763 |
| `global_price` | -9.4684–-8.2852 | -9.4728–-8.2897 | -9.9149–-8.7521 | 0 | 0 | -5.6932–-4.8816 |
| `limited` | -4.1334–-3.7189 | -4.1377–-3.8687 | -4.5798–-4.3311 | 0 | 0 | -0.8768–-0.2332 |
| `bank_price` | 0.0329–2.1427 | 0.0275–2.0202 | -0.3189–1.6736 | 4 | 18 | 2.9874–3.7752 |

Before disposal, each range below gives every prefix that wins strictly in **all four** orders. Even the recorded comparison charges the candidate for any missing early [activation preparation](../prefix.py). The alternative receives its observed bill without this extra charge. Prefixes describe delivery on a live service. They do not estimate the release cost at an earlier stopping point.

| Candidate | Recorded | Discounted | Deep | Direct rivals discounted |
| --- | --- | --- | --- | --- |
| `direct` | none | none | none | none |
| `signed` | none | none | none | none |
| `cost_first` | none | none | none | none |
| `price_first` | none | none | none | none |
| `bounded_cost` | none | none | none | 1-64 |
| `bounded_price` | none | none | none | none |
| `global_price` | none | none | none | none |
| `limited` | none | none | none | none |
| `bank_price` | 1-2 | 1-2 | 1-2 | 1-64 |

## Exact mask alone

At 64 with release, each entry is the fastest other eligible method's time minus the candidate's, in seconds. A positive minimum wins in all four orders. Poll and encoding discounts help only the rivals. The deep sensitivity also waives their recorded searches, gate checks, packet conversion and, for eager direct and signed arms, setup outside the initial product. The latter discount can overlap with polling. Every rival still pays the measured release. The order and layer counts use the polling and encoding discount. The last column restricts rivals to the [five direct methods](../README.md#the-comparison), excluding the candidate.

| Candidate | Recorded | Discounted | Deep | Orders / 4 | Layers / 26 | Direct rivals |
| --- | --- | --- | --- | --- | --- | --- |
| `direct` | -24.8530–-24.5222 | -24.9405–-24.5626 | -25.4678–-25.1008 | 0 | 0 | -0.0948–0.3539 |
| `signed` | -25.0674–-24.6750 | -25.0734–-24.7633 | -25.6115–-25.2895 | 0 | 0 | -0.5518–-0.1147 |
| `cost_first` | -34.4543–-33.1966 | -34.4602–-33.2850 | -34.9984–-33.8112 | 0 | 0 | -9.9386–-8.7641 |
| `price_first` | -41.9645–-39.9085 | -41.9705–-39.9949 | -42.5086–-40.5234 | 0 | 0 | -17.4489–-15.3761 |
| `bounded_cost` | -22.8831–-21.5779 | -22.8890–-21.6643 | -23.4272–-22.1928 | 0 | 0 | 1.6325–2.9545 |
| `bounded_price` | -32.8732–-32.2087 | -32.9607–-32.2951 | -33.4881–-32.8236 | 0 | 0 | -8.1470–-7.6763 |
| `decision` | -12.4178–-11.5777 | -12.4507–-11.6641 | -12.9769–-12.1927 | 0 | 2 | 12.0702–12.9547 |
| `global` | -2.4679–-1.3249 | -2.4739–-1.4113 | -3.0120–-1.9398 | 0 | 2 | 22.0477–23.3828 |
| `global_price` | -30.2088–-29.4584 | -30.2147–-29.5467 | -30.7529–-30.0729 | 0 | 0 | -5.6932–-4.8816 |
| `limited` | -25.4091–-24.8275 | -25.4956–-24.8797 | -26.0241–-25.4178 | 0 | 0 | -0.8768–-0.2332 |
| `bank_price` | -21.5450–-20.7404 | -21.6314–-20.7463 | -22.1599–-21.2845 | 0 | 0 | 2.9874–3.7752 |
| `bank_mask` | 1.3249–2.4679 | 1.2583–2.3848 | 0.7235–1.8506 | 4 | 3 | 24.4326–24.7261 |

Before disposal, each range below gives every prefix that wins strictly in **all four** orders. Even the recorded comparison charges the candidate for any missing early [activation preparation](../prefix.py). The alternative receives its observed bill without this extra charge. Prefixes describe delivery on a live service. They do not estimate the release cost at an earlier stopping point.

| Candidate | Recorded | Discounted | Deep | Direct rivals discounted |
| --- | --- | --- | --- | --- |
| `direct` | none | none | none | none |
| `signed` | none | none | none | none |
| `cost_first` | none | none | none | none |
| `price_first` | none | none | none | none |
| `bounded_cost` | none | none | none | 1-64 |
| `bounded_price` | none | none | none | none |
| `decision` | none | none | none | 1-64 |
| `global` | none | none | none | 1-64 |
| `global_price` | none | none | none | none |
| `limited` | none | none | none | none |
| `bank_price` | none | none | none | 1-64 |
| `bank_mask` | 1-64 | 1-64 | 3-64 | 1-64 |

## What fell back to arbitrary-width arithmetic?

Counts per order agree across the four orders. Attempts and passes count 32-column activation halves reaching the second split test. Rows counts exceptional vectors with an admissible cut, including any in a half that later fails. Later counts cuts beyond the first width-compatible shift. Old and new count arbitrary-width product chunks. Saved and added refer to matching requests, tasks and masks. Seconds are means of the corresponding fallback routine clocks. The last column counts projection traces with a changed product query or cell commitment before delivery. The original trace for a dispatcher's map uses the method selected on that map.

| Method | Attempts | Passes | Rows | Later | Old | New | Saved | Added | Old s | New s | Trace changes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `direct` | 15 | 14 | 155 | 0 | 88 | 8 | 80 | 0 | 34.5590 | 3.1318 | 0 |
| `signed` | 15 | 14 | 155 | 0 | 88 | 8 | 80 | 0 | 34.5433 | 3.1318 | 0 |
| `cost_first` | 15 | 14 | 155 | 0 | 120 | 8 | 112 | 0 | 37.3362 | 2.4800 | 0 |
| `price_first` | 15 | 14 | 155 | 0 | 192 | 16 | 176 | 0 | 59.3986 | 4.9446 | 0 |
| `bounded_cost` | 6 | 6 | 78 | 0 | 48 | 0 | 48 | 0 | 14.9306 | 0.0000 | 0 |
| `bounded_price` | 6 | 6 | 78 | 0 | 48 | 0 | 48 | 0 | 14.8274 | 0.0000 | 0 |
| `decision` | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.0000 | 0 |
| `global` | 1 | 1 | 1 | 0 | 8 | 0 | 8 | 0 | 3.1253 | 0.0000 | 0 |
| `float` | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.0000 | 0 |
| `global_price` | 7 | 7 | 79 | 0 | 56 | 0 | 56 | 0 | 17.9631 | 0.0000 | 0 |
| `limited` | 15 | 14 | 155 | 0 | 88 | 8 | 80 | 0 | 34.5296 | 3.1376 | 0 |
| `bank_price` | 6 | 6 | 78 | 0 | 48 | 0 | 48 | 0 | 14.8274 | 0.0000 | 0 |
| `bank_mask` | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.0000 | 0 |

Accepted vector shifts on `direct` with occurrence counts in order one — 13 (37), 14 (31), 15 (21), 16 (17), 17 (17), 18 (8), 19 (7), 20 (4), 21 (6), 22 (2), 23 (1), 24 (1), 25 (3).

Accepted vector shifts on `bounded_cost` with occurrence counts in order one — 13 (19), 14 (13), 15 (6), 16 (11), 17 (11), 18 (5), 19 (2), 20 (3), 21 (3), 22 (1), 23 (1), 25 (3).

## Which projections account for the difference?

Mean through-delivery seconds saved at 64 relative to direct in each study. Each column compares paired arms in its own study. A negative value favors direct. A family carries the activation conversions it actually performed. These are contributions to a shared run, so a single family in isolation may pay additional preparation.

| Family | Original exact-first | Original global mask | Rerun exact-first | Rerun global mask |
| --- | --- | --- | --- | --- |
| `q_proj` | -0.0661 | 0.9060 | -0.0579 | 0.9107 |
| `k_proj` | 0.0031 | 0.1306 | -0.0006 | 0.1292 |
| `v_proj` | -0.0018 | 0.1295 | -0.0008 | 0.1263 |
| `o_proj` | -0.1806 | 0.6198 | -0.2184 | 0.6120 |
| `gate_proj` | -0.9954 | 2.9751 | -1.7447 | 2.7965 |
| `up_proj` | -0.8060 | 3.5978 | -0.9136 | 3.7688 |
| `down_proj` | 18.3438 | 37.7150 | 5.7060 | 14.6659 |

## Ledger

The suffix `width_check` is the separate on-worker fixture replay and `width` is the comparison, including any interruptions. Both count against the additional 7,800 s inside the full 7B allowance. Stopped jobs are included once. Reusing the same inputs avoids a second physical capture but both cold comparisons pay for that capture. Charging every attempt to the worker budget avoids treating deployment estimates as measured job wall time.

| Entry | Seconds |
| --- | --- |
| Current capture | 404.1869 |
| Earlier capture | 404.7507 |
| Earlier ceiling | 111.3954 |
| Starts with completed layers | 0.3286 |
| Outer polls | 0.2125 |
| Weight reads | 28.4619 |
| Activation reads | 0.0817 |
| Raw disposal | 0.0660 |
| Width check | 0.7978 |
| Width comparison | 3690.5501 |
| Of both, stopped | 1239.1639 |
| Recovery on finishing attempts | 0.2607 |
| Journal on finishing attempts | 4.8028 |
| Other comparison time | 17.3736 |

The worker restored 279 completed visits. Its maximum reported resident size at a layer completion was 4,106,684 KiB. The bill for both jobs including retries was 3691.3479 s. Other comparison time subtracts disjoint measured intervals for setup, reads, outer polls, every arm through delivery, comparison with references and release. It includes journal work, reference loading, receipt production and interrupted work outside saved clocks. The [measurement boundary](arithmetic.md#measurement-boundary) describes what was retained.

The extra activation-preparation charges apply at these layer, method and prefix combinations — 3 `bounded_price` 1–2, 3 `cost_first` 1–2, 3 `global_price` 1–2, 16 `bounded_price` 1–2, 16 `cost_first` 1–2, 16 `global_price` 1–2, 19 `bounded_price` 1–2, 19 `cost_first` 1–2, 19 `global_price` 1–2.
