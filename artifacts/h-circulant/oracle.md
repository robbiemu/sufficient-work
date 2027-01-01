# Could another shift rescue the projection tails?

**Every fixed mask misses both tail limits in every cell.** This
retrospective diagnostic scores plain signs and all 128 cyclic shifts of
the [same word](projection-plan.md) directly on the already exposed
Sherlock keys. Expanding the [frozen menu](projection.md) from eight
shifts to all shifts and letting the selector see every evaluation
output still leaves at least 119 severe keys where two are allowed.

## Best fixed masks

Each column minimizes its metric **separately** over 129 masks for one
layer and transform. Parentheses give the shift, including both shifts
in the only tie. No minimum uses plain. The absolute gates require
normalized SSE at most 1.5%, p99 at most 2% and at most two keys with
relative squared error strictly above 3%. Failing even one rules out a
pass of the full plan, regardless of cost and comparisons.

| Layer | Transform | Normalized SSE | p99 | Severe keys |
| ---: | :---: | ---: | ---: | ---: |
| 0 | W | 12.74110% (28) | 88.99636% (28) | 1,894 (28) |
| 0 | C | 15.93427% (32) | 111.33774% (32) | 1,971 (119) |
| 0 | P | 16.50757% (39) | 115.39311% (117) | 1,972 (27, 39) |
| 13 | W | 0.93158% (43) | 11.43774% (120) | 280 (58) |
| 13 | C | 0.98468% (9) | 12.69887% (61) | 322 (9) |
| 13 | P | 0.94768% (61) | 11.38341% (118) | 295 (119) |
| 27 | W | 0.92663% (55) | 6.07788% (112) | 119 (55) |
| 27 | C | 1.06355% (26) | 6.54643% (89) | 158 (26) |
| 27 | P | 0.93540% (19) | 6.02124% (113) | 124 (19) |

## What if the mask could change on every key?

Let $e_{ij}$ be the squared error summed over all eight outputs on key
$i$ using mask $j$, and $b_i>0$ the reference energy. Give the oracle
$e_i=\min_j e_{ij}$ independently on each key. Its normalized SSE is
$\sum_i e_i/\sum_i b_i$. Its p99 is the 2,028th smallest $e_i/b_i$
among 2,048 keys. Since the denominators stay fixed, raising any
individual error cannot reduce the sum, order statistic or severe count.
One assignment therefore attains all three minima over per-key choices
in the computed error array. This grants access to the reference and
to differently transformed and quantized weights on demand.

| Layer | Transform | Normalized SSE | p99 | Severe keys | Absolute gates |
| ---: | :---: | ---: | ---: | ---: | :---: |
| 0 | W | 5.63037% | 29.56681% | 1,648 | fail |
| 0 | C | 6.73418% | 35.93785% | 1,754 | fail |
| 0 | P | 5.46286% | 28.09214% | 1,652 | fail |
| 13 | W | 0.15516% | 1.76475% | 3 | fail |
| 13 | C | 0.17478% | 1.79596% | 4 | fail |
| 13 | P | 0.15398% | 1.61162% | 2 | pass |
| 27 | W | 0.18356% | 0.97910% | 0 | pass |
| 27 | C | 0.21684% | 1.04244% | 0 | pass |
| 27 | P | 0.18557% | 0.86511% | 0 | pass |

Layer 13 illustrates the boundary. Walsh misses by one severe key
even though its p99 passes. The polar factor passes with exactly two.
In layer 27 every transform admits a different mask choice per key
that clears the limits. Whether a cheap rule can predict such choices
on fresh rows remains open.

## A key that defeats all 387 choices

Let the oracle also pick the transform for each key. Layer 0 still
has **1,434** severe keys, 4.22429% normalized SSE and 20.70156% p99.
Layers 13 and 27 have zero severe keys under this extra freedom.

The worst remaining layer-0 key is sample 1,143 at Sherlock position
9,601 (both zero-based). Its reference energy is 12.909053629. Here
are the best choices for that key alone.

| Transform | Shift | Squared error | Relative squared error |
| :---: | ---: | ---: | ---: |
| W | 64 | 11.418147677 | 88.450695% |
| C | 32 | 6.956321846 | 53.887156% |
| P | 27 | 9.813623528 | 76.021247% |

For C with shift 32 the integer codes for the key and the first Alice
query (position 4,096, head 0) have dot product 14. After dequantization
and scaling the output is 2.635305 against 0.372955. That coordinate
alone contributes about 5.11823 squared error, already above the
whole key's severe threshold of $0.03\times12.90905\approx0.38727$.
The exhaustive minima above establish the failure across the menu.

## Replay and scope

Run from the repository root with Python 3.12.16 and NumPy 2.5.4
(Accelerate, Darwin arm64 for this run).

~~~sh
python3 -B artifacts/h-circulant/oracle.py
~~~

[The script](oracle.py) uses [projection.py](projection.py) for pinned
BF16 captures, sampling, Alice queries, FP64 transforms (Walsh W,
circulant C, polar P), dual compensation and the same W4A4 grid with
step $9/70$ of each row's absmax. It checks that all 2,048 keys survive
the original overlap filter in each layer. The captures are from
`f01269e9b1b8ebae9712ad309817db0974443ef3`. The candidate order is
plain then shifts 0 through 127. There were 46 FP64 half steps across
the nine searches, rounded to even before clamping to $[-7,7]$.
No per-key minimum tied within a cell. Comparisons use unrounded FP64
values with no slack. Replay checks the two main tables' scores with
relative tolerance $10^{-10}$ and absolute tolerance $10^{-12}$ and
pins masks, codes, fixed minimizers, severe flags and within-transform
per-key decisions by SHA-256. For the pooled comparison it checks severe
counts and the worst layer-0 position and relative error. It prints the
other pooled metrics. Changes near rounding boundaries on other numerical
libraries can fail that check.

This is a finite diagnostic of one word and policy. It gives no bound
for other signs, scales or data. It measures neither calibration cost
nor inference performance and leaves [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md)
open.
