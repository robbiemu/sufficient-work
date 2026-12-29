# Can products of shifts and a scalar repair the tails?

**Every fixed transform and mask fails both tail limits in each layer.**
Even changing both on every key and optimally rescaling the eight outputs
together leaves at least 41 keys above 2% and five above 3% in layer 0.

This retrospective check extends the [shift oracle](oracle.md) on the same
[W4A4 projection](projection-plan.md). Use plain, all 128 shifts of the
word and all 8,128 pointwise products of two distinct shifts. The 8,257
masks are distinct even up to global sign. With Walsh W, circulant C and
polar P this gives 24,771 choices. For each choice keep the original
codes and dequantization. Given reference $r$ and prediction $y$ on
one key, grant a further scalar $s\in\mathbb R$ chosen with access to $r$.
The minimum relative squared error is

$$
\min_s\frac{\|s y-r\|^2}{\|r\|^2}
=1-\frac{(r^\top y)^2}{\|r\|^2\|y\|^2},
\qquad s_*=\frac{r^\top y}{\|y\|^2}.
$$

All tested vectors are nonzero. This corrects magnitude freely while
retaining the line through the prediction. Even a fixed mask gets a
fresh scalar on every key.

## A small panel suffices

In each layer take the 96 Sherlock keys with smallest
$\|r\|^2/\|x\|^2$ for input key $x$, breaking ties by sample order.
This targets weak projections where a given output perturbation can
cause large relative error. We chose the panel size after exploring
the exposed data. Counts on this subset lower-bound counts on all
2,048 keys. A pass permits at most 20 keys strictly above 2%
(nearest-rank p99) and two strictly above 3% (severe fraction).

Each table entry gives counts **above 2% / above 3%** after rescaling.
For each transform, minimize each count separately over masks held
fixed across the panel. The last column takes the best transform
and mask on each key.

| Layer | Fixed W | Fixed C | Fixed P | Per-key choice |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 94 / 92 | 94 / 93 | 94 / 92 | 41 / 5 |
| 13 | 76 / 61 | 77 / 62 | 76 / 59 | 0 / 0 |
| 27 | 29 / 16 | 34 / 15 | 28 / 15 | 0 / 0 |

Without rescaling, per-key choice gives 94 / 92 in layer 0 and 0 / 0
in both later panels. Even with rescaling, the 21st largest per-key
minimum in layer 0 forces full-sample p99 above 2.39115%.
The five severe positions remain severe for **every** choice.

| Position | Best transform | Shifts | Scalar | Relative squared error |
| ---: | :---: | ---: | ---: | ---: |
| 9601 | P | 35, 75 | 0.254780615 | 4.3993146% |
| 8820 | C | 36, 121 | 0.474835375 | 3.1554049% |
| 5496 | P | 43, 51 | 0.608247141 | 3.2748431% |
| 4220 | W | 6, 10 | 0.460058983 | 3.4069519% |
| 6989 | P | 13, 110 | 0.669315342 | 3.0046433% |

At [position 9601](oracle.md#a-key-that-defeats-all-387-choices) take
just outputs 0 and 6 of the winning pair. Their prediction is
$(-0.81544025,-3.45946144)$ against $(0.37295510,-1.16065233)$.
Optimizing even for these two alone costs at least
$(r_0 y_6-r_6 y_0)^2/(y_0^2+y_6^2)=0.39600645$ to displayed precision.
That exceeds the entire key's severe threshold $0.03\|r\|^2=0.38727161$.

## Replay and limits

Run from the repository root with Python 3.12.16 and NumPy 2.5.4
(Accelerate, Darwin arm64 here).

~~~sh
python3 -B artifacts/h-circulant/products.py
~~~

[The replay](products.py) uses [projection.py](projection.py) for the
pinned captures, transforms, duals, reference and scorer. It checks
that no evaluation key overlaps calibration, evaluates the residual
at $s_*$ in FP64 and checks that every scaled ratio is more than
$10^{-9}$ from either threshold. It pins the masks, panel positions,
integer codes, scaled threshold flags and per-key winners by SHA-256.
Different numerical libraries can change rounding decisions.

The counts give no upper bound outside these panels. This check leaves
[H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) open.
It measures no calibration cost and makes no claim for different signs,
requantization or independent rescaling of individual outputs. Could
changing the grid before rounding improve the prediction directions?
