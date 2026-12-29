# A shared polar mask on 284 held-out edges

One mask fitted on 123 calibration edges gave **zero severe errors**
on the 284 held-out edges, against 143 for plain polar and 127–157
for the polar search winners. Its median calibration time was
0.279 ms. All seven [planned gates](edges-plan.md) passed.

This is a deliberately constructed [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md)
example. The [original triples](transfer.md) failed with this polar
factor and the [W4A4 projection screen](projection.md) missed its
tail targets. Here the input class changed. We screened *unlabelled*
supports using the polar's quantized outputs, then froze a local plan
before generating this bank's signs. The test isolates the cost and
effect of exploiting a known rule. It provides no evidence for natural
data, learned weights or a mask advantage on a fixed Hadamard.

## Why a forest suffices

The weight is $e_0$. Each activation has the form
$x=e_0+k e_i+(32-k)\tau e_j$ with $0<i<j<128$. One hidden sign
vector gives every label $\tau=h_i h_j$. The calibrated rule builds a
graph from the nonzero entries in the numerical calibration rows,
reads the sign at $j$ and propagates $s_j=\tau s_i$ from the least
vertex of each component, starting at +1. The calibration edges
form a spanning forest, so multiplying their labels along the path
between any held-out pair gives its label. No pair occurs in both
splits. Coordinates recur and the same latent rule determines all
labels, so the 284 examples are dependent.

For the real orthogonal polar factor $P$ or normalized binary Walsh
$W$, apply the same signed transform to both operands. Quantize the
weight to $\pm 1/\sqrt{128}$ and round the activation to nearest even
with step $9/70$ of its absmax and saturation at $\pm7$. Use a single
group of 128. Score the resulting scalar dot product against 1.
The [edge certificate](edge-proof.md) and numerical screen agree on
the 407 supports and coefficients. With $s_0=1$, the screen requires
both orientations with $s_i s_j=\tau$ to give squared relative error
below 0.005 under $P$, and both other orientations to exceed 0.02.
Thus the screen and the forest already imply the target for any
consistent labels. The benchmark measures actual outputs, including
the errors *within* those limits.

The first held-out pair $(4,77)$ has $k=16$. Along the calibration
path $4,49,1,77$ the labels are $(+,-,-)$, giving $\tau=+1$. The
fitted signs at $(4,77)$ are $(-,-)$. The prediction is 0.962016
and plain polar is closer on this row at 0.999387. **Reversing the
label** in a separate regression changes the fitted output to
0.845875, a squared relative error of 0.023755. The product around
that cycle would be negative, so no mask can agree on all four edges.
A follow-up could test whether extra calibration cycles let a fit
tolerate corrupted labels while preserving the held-out tail bound.

## Measured comparison

The [receipt](edges.json) freezes mask
`963abc9fbbcdfbe10622d8f761948b10` (bit zero for index zero, one
means negative). Its held-out SSE is 0.415276 on reference energy
284. The table gives median calibration time, then normalized SSE
and nearest-rank p99 (rank 282) and maximum of squared relative
errors, all as fractions. A severe row exceeds 0.01. Each +budget
adds that many random masks to plain and selects the first minimum
calibration SSE. Ranges span seeds 601–615, which vary only the
search and share prefixes across budgets and transforms.

| Transform and rule | Median ms | Normalized SSE | p99 | Maximum | Severe rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Polar fit | 0.278625 | 0.00146224 | 0.00489312 | 0.00492375 | 0 |
| Polar plain | 0.198791 | 0.0641163 | 0.7792 | 1.68506 | 143 |
| Polar +1 | 0.259959 | 0.0480571–0.0704919 | 0.468761–0.837502 | 0.641322–1.68506 | 133–152 |
| Polar +2 | 0.314083 | 0.0480571–0.0704919 | 0.530174–0.837502 | 0.641322–1.68506 | 133–154 |
| Polar +4 | 0.422375 | 0.0476485–0.0672006 | 0.455153–1.16927 | 0.573636–1.68506 | 137–157 |
| Polar +8 | 0.640875 | 0.0461733–0.0672006 | 0.455153–1.16927 | 0.560041–1.68506 | 127–152 |
| Polar +16 | 1.075875 | 0.0469776–0.0659372 | 0.455153–0.7792 | 0.568621–1.68506 | 127–152 |
| Walsh plain | 0.172542 | 1 | 1 | 1 | 284 |
| Walsh +1 | 0.231500 | 1 | 1 | 1 | 284 |
| Walsh +2 | 0.284542 | 1 | 1 | 1 | 284 |
| Walsh +4 | 0.390542 | 1 | 1 | 1 | 284 |
| Walsh +8 | 0.603625 | 1 | 1 | 1 | 284 |
| Walsh +16 | 1.028041 | 1 | 1 | 1 | 284 |

The closest median costs were polar +1 and Walsh +2. The fit took
43.5% and 46.2% of the respective +8 medians. It beat both plain
arms and every measured search winner on SSE, p99 and maximum.
Every Walsh candidate predicted zero, so all 75 searches tied and
kept plain. No polar search had a tied minimum.

## Accounting and replay

The [program](edges.py) used Python 3.12.16 and NumPy 2.5.4 on
Darwin arm64 with single-thread numerical library settings. It
warmed every arm once and measured 195 trials in rotating order.
Each trial copied the numerical operands, computed the reference,
built the transform including an orthogonality check, constructed
the mask or candidate list, scored every candidate by dense products,
selected the winner and freshly verified codes, predictions and SSE.
The four fit phase medians (setup, construction, selection, verification)
were 86.875, 79.459, 52.083 and 60.333 microseconds. Timing comparisons
use medians of totals.

The common bank cost **61.847542 ms** once, including 61.454708 ms
to screen and split, 0.135667 ms for calibration inputs and 0.257167 ms
for held-out inputs. This cost dominates a single fit. The comparison
starts with the bank supplied to all arms. Historical design, startup,
warmups, serialization, replay, external proofs and evaluation also
lie outside calibration. Times are observations for these dense CPU
implementations.

From the repository root run `python3 -B artifacts/h-circulant/edges.py --check`
with NumPy. For a fresh measurement use `--run PATH` with an unused
path, then `--check PATH`. The run saves and reloads the calibration
decisions before generating labelled evaluation rows. The canonical
calibration SHA-256 is
`9df986901d849e4102b467fb4b60a8537c2f7999add87bdc6c8054c465e08af2`.
Replay checks the sources, edge digest, inputs, ordered candidate
scores, digests over masks and integer codes, first-minimum decisions,
fresh verification, positive phase times and sums, and all held-out
metrics. It reuses results only for repeated frozen transform and
mask pairs during evaluation (49 distinct pairs). Replay allows the
[planned](edges-plan.md) floating-point tolerance for scores and
requires identical decisions, counts and codes. It cannot authenticate
elapsed times.
