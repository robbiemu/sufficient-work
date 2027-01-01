# Cyclic signs lower aggregate error but miss the W4A4 tail targets

**None of the nine layer and transform pairs passed.** The cyclic menu
lowered held-out normalized SSE against plain signs in eight pairs and
selected plain in the ninth. Every pair met the calibration cost limit.
Every pair missed both tail limits. Even the best individual p99 across
all frozen choices, including the random searches, was 5.99% against a
2% target.

## What this measures

The [local plan](projection-plan.md) fixes the data, masks, gates and
cost comparison. The test combines the word from the
[planted W1A4 example](layer.md) with archived BF16 Qwen3-0.6B data.
At each layer, eight [Alice queries](../kv-cache-reuse/li-k-search/native-screen/README.md)
define the rows of a fixed projection $W$. On key $x$ its output is
$Wx/\sqrt{128}$. Fit on 256 Alice keys, then keep both $W$ and the
chosen signs fixed on 2,048 [Sherlock keys](../kv-cache-reuse/li-k-search/heldout-native/README.md).
No selected test key duplicated a calibration key in its layer.
The books share some text and each supplies correlated keys from one
prefix. This is an offline linear projection. Some query and key
pairs never occur together in a causal call. This screen measures
neither softmax attention nor decoder quality.

Use normalized Walsh (W), the supplied sign circulant (C) or its
orthogonal polar factor (P). Each mask signs the same coordinates
for every key and every weight row. Apply $T$ to signed keys and
$T^{-\mathsf T}$ to signed weights. Round both operands separately to
four-bit codes with one group of 128 per row, step $9/70$ of that
row's absmax, nearest even and saturation at $\pm7$. Dequantize and
score against the untransformed FP64 outputs. The Walsh rows below
directly test sign selection for a fixed Hadamard under
[H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md). The other
rows explore different transforms.

## Held-out scores

Each cell gives **normalized SSE (%) / p99 (%) / severe key count**.
Normalized SSE weights each key's relative squared error by its share
of total reference energy. The p99 is rank 2,028 in ascending order of
the 2,048 individual relative squared errors. Severe means strictly
above 3%. The limits were 1.5%, 2% and at most two severe keys.

Plain uses all positive signs. The menu adds eight cyclic shifts of
the supplied word. The shift column gives the winner. The +4, +8 and
+16 searches add that many random masks to plain. All searches take
the first minimum of actual calibration SSE. Random columns report
separate medians over the nine matched seeds, so a cell can combine
different winners.

| Layer | T | Shift | Plain | Menu | +4 | +8 | +16 |
| ---: | :-: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | W | 16 | 42.1842 / 204.472 / 2,047 | 20.4582 / 118.734 / 2,015 | 23.0426 / 143.853 / 2,039 | 17.8950 / 125.371 / 2,021 | 16.4269 / 125.371 / 1,969 |
| 0 | C | 32 | 28.6342 / 179.853 / 2,042 | 15.9343 / 111.338 / 1,976 | 28.6342 / 179.853 / 2,042 | 25.3093 / 157.441 / 2,032 | 21.8000 / 136.713 / 2,027 |
| 0 | P | 80 | 47.0573 / 245.027 / 2,048 | 24.0252 / 152.844 / 2,010 | 28.2006 / 159.015 / 2,040 | 23.4422 / 156.826 / 2,026 | 21.4777 / 140.336 / 2,024 |
| 13 | W | 48 | 1.4305 / 19.416 / 535 | 1.0144 / 14.022 / 342 | 1.0367 / 14.449 / 338 | 1.0141 / 14.707 / 345 | 0.9994 / 13.595 / 330 |
| 13 | C | 80 | 1.2804 / 15.454 / 443 | 1.1862 / 15.203 / 395 | 1.1512 / 15.129 / 393 | 1.1462 / 15.652 / 393 | 1.1374 / 14.825 / 388 |
| 13 | P | 48 | 1.1439 / 16.357 / 400 | 1.0800 / 14.412 / 368 | 1.0389 / 13.412 / 338 | 1.0341 / 13.291 / 334 | 1.0184 / 13.281 / 329 |
| 27 | W | 96 | 2.4384 / 13.543 / 685 | 1.0566 / 6.917 / 144 | 1.1250 / 7.310 / 172 | 1.0214 / 6.730 / 140 | 0.9924 / 6.640 / 142 |
| 27 | C | 16 | 1.2460 / 7.691 / 225 | 1.1366 / 7.271 / 168 | 1.1671 / 7.648 / 203 | 1.1414 / 7.558 / 183 | 1.1089 / 7.558 / 179 |
| 27 | P | plain | 1.0406 / 7.538 / 152 | 1.0406 / 7.538 / 152 | 1.0406 / 7.538 / 152 | 1.0406 / 7.538 / 152 | 1.0406 / 7.538 / 152 |

Only C at layers 0 and 27 both improved on plain and matched or beat
the +8 medians on normalized SSE and p99. In layer 0, C even beat
each of its nine +8 winners on both metrics, yet 1,976 of 2,048 keys
were severe. At layer 27, P kept plain, as did eight of its nine +8
searches. On Walsh the menu lost on normalized SSE to five of nine +8
winners in each layer. Layer 0 missed the absolute SSE target for
every menu. Layers 13 and 27 met that target for every menu.

**A failure in layer 27.** With Walsh and shift 96, the average
squared error was 3.79456 and average reference energy 359.14303,
giving the 1.0566% aggregate. At Sherlock key position 13,796
(zero-based), the Alice query at 16,384, head 0, contributed
$(-1.065049 - (-2.842504))^2 \approx 3.15935$ alone. Summing the
eight errors and dividing by that key's energy gives
$9.58372/56.74071 = 16.89\%$, the largest relative error for this
mask. Plain gave $4.10844/56.74071 = 7.24\%$ there. A drop in total
SSE can leave low-energy keys worse off. A follow-up could test a
calibration score that gives those keys equal weight on a fresh text.

## Calibration time

Median elapsed milliseconds over nine rounds on Darwin arm64 with
single-thread numerical library settings. Each arm pays for decoding
the selected BF16 words, reference and transform setup including the
dual, candidate construction and scoring, selection and a fresh
verification of the winner. Historical word design, file loading,
sampling, warmups, serialization and evaluation are excluded. All
arms use dense products. The menu cost 57.5–60.4% of the matching +16
median and 97.8–100.3% of the +8 median. These local times provide
no inference speed estimate.

| Layer | T | Plain | Menu | +4 | +8 | +16 |
| ---: | :-: | ---: | ---: | ---: | ---: | ---: |
| 0 | W | 0.3251 | 1.2800 | 0.8011 | 1.2855 | 2.2249 |
| 0 | C | 0.4575 | 1.4169 | 0.9332 | 1.4155 | 2.3465 |
| 0 | P | 0.3556 | 1.3110 | 0.8329 | 1.3100 | 2.2517 |
| 13 | W | 0.3397 | 1.3470 | 0.8663 | 1.3500 | 2.3162 |
| 13 | C | 0.4927 | 1.4378 | 0.9563 | 1.4697 | 2.4801 |
| 13 | P | 0.3652 | 1.3350 | 0.8639 | 1.3379 | 2.3167 |
| 27 | W | 0.3261 | 1.2942 | 0.8145 | 1.2923 | 2.2467 |
| 27 | C | 0.4624 | 1.4272 | 0.9510 | 1.4223 | 2.3807 |
| 27 | P | 0.3558 | 1.3216 | 0.8357 | 1.3223 | 2.2715 |

## Replay

From the repository root with Python 3.12.16 and NumPy 2.5.4
(Accelerate on the measured machine), run the [program](projection.py).
The second command is optional and requires an unused output path.

~~~sh
python3 -B artifacts/h-circulant/projection.py --check
python3 -B artifacts/h-circulant/projection.py --run /tmp/projection-new.json
~~~

The run writes and reloads all calibration decisions before opening
Sherlock, then adds evaluation to the [receipt](projection.json).
The frozen section's canonical SHA-256 is
`4a35940189fb788e7dfff1618f01cfc18451db6e33453d45d0c109bee2e35a00`.
Each trial stores ordered scores, the zero-based winning index,
mask (low bit for coordinate zero, one for negative), a digest
covering all candidate masks and codes, and phase times in ns.
Evaluation metrics use the transform letter followed by the mask as
key. The receipt contains all 405 timed trials and 151 distinct
layer, transform and winner combinations. Seeds 601–609 vary only
the random search. There were no tied calibration minima. Replay
counted 17 exact half steps over calibration candidate occurrences
including repeats and four over distinct held-out winners, all rounded
to even before clamping.

The check recomputes the calibration decisions and held-out metrics,
checks unquantized compensation, exact codes via digests, timing sums
and the [planned](projection-plan.md) floating tolerances. It does
not repeat the timings. Different numerical libraries can change
rounding near thresholds. A changed code fails replay. The results
limit this menu on these fixed projections and leave H2 open.
