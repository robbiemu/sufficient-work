# A frozen W1A4 test on edges selected for the polar factor

Local plan dated 28 December 2026, after screening **unlabelled**
supports and before drawing this bank's hidden signs, fitting or
evaluating them. The SHA-256 pin has no independent timestamp.
This is a new artificial [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md)
class designed for the polar after the [transfer failure](transfer.md)
and [W4A4 projection screen](projection.md). It changes the inputs.

## Policy and split

Use the width-128 orthogonal polar $P$ and natural binary Walsh $W$
of the [projection plan](projection-plan.md), built by
[projection.py](projection.py). For either $T$ use $V=\sqrt{128}T$.
The scalar layer has weight $w=e_0$ and input
$x=e_0+k e_i+(32-k)\tau e_j$, $1\le i<j\le127$. Reference $x^\top w=1$.
Use the same diagonal signs $D$ on both operands and one group of
128. Set $z=VDx$, $M=\max |z|$, $q=\operatorname{sign}(VDw)$.
W1 gives $q/\sqrt{128}$. A4 rounds $70z/(9M)$ to nearest even,
clamps to $[-7,7]$ and dequantizes with step $9M/(70\sqrt{128})$.
Score the dot product $9M\langle\mathrm{codes},q\rangle/(70\cdot128)$
in binary64.

For each pair take the first $k$ in $(16,18,20,22,24)$ for which
the **polar** squared relative output error with $s_0=1$ is below
0.005 for both $s_i=\tau s_j$ orientations and above 0.02 for both
opposite orientations. Drop pairs with no match. Greedily take the
first edges in lexicographic order joining distinct components for
calibration. Reserve the others for evaluation. Expect 407 edges,
123 for calibration and 284 held out. Check Walsh gives zero in
all four cases. Use one hidden vector $h$ drawn in order 0 through
127 by $1-2b$ from successive single-bit calls to
`random.Random(2026122807).getrandbits(1)`. Set $\tau=h_i h_j$.
Only generate labelled held-out operands after saving and replaying
all calibration decisions.

## Calibration and measurement

The fit receives numerical calibration rows and weight, knows the
input class, and propagates $s_i s_j=\tau$ over the forest read from
those rows. Give each component's least index sign +1, including
isolated vertices. Freeze one shared polar mask. Compare against
plain (+1) and plain plus 1, 2, 4, 8, 16 random masks for **each**
transform. As in [bench-plan.md](bench-plan.md) restart NumPy PCG64
at each seed 601 through 615, one int64 vector of 128 bits per draw,
$b\mapsto 1-2b$, same prefixes across budgets and transforms. Use
the first minimum actual calibration SSE, plain first.

Single-thread numerical library settings on CPU. Warm every arm once
on seed 601, then measure one round per seed. Start with fit, ascending
polar budgets from 0, then ascending Walsh budgets from 0. Rotate left
one place each round. Time each trial from dense numerical inputs
through copying, reference and transform setup including orthogonality
check, mask construction including reading and solving the forest or
random generation, common dense quantization and scoring of every
candidate, selection and fresh verification of winning predictions,
codes and SSE. Record elapsed phase and total ns. Charge bank synthesis
once separately for the common screen, split and generation of numerical
inputs. Exclude that common cost, historical design, startup, warmups,
serialization, replay, external proofs and held-out scoring from
calibration. Report median totals, closest search budget in each
family by absolute median difference (smaller budget on ties), and
both +8 medians. Keep all budgets and outcomes.

## Criteria and checks

Require fitted held-out normalized SSE (total SSE / total reference
energy), nearest-rank p99 and maximum of individual squared relative
errors each below 0.005 and zero severe rows (strictly above 0.01).
Require lower SSE than both plain arms, SSE, p99 and maximum no
greater than any random search winner, and median calibration time
at most each family's +8 median. Report all gates. This tests one
bank with disjoint pairs sharing a latent rule, coordinates and
weight. Seeds vary only the search. It cannot establish success on
natural data or a mask advantage for a fixed Hadamard.

Pin plan and programs, split, all candidate masks and integer codes,
decisions and held-out scores. Recompute on replay including tie
choices, verify positive phase times and sums, allow score drift
(relative $10^{-10}$, absolute $10^{-12}$) but require identical
codes, decisions and counts. Timings are observations. Check that
the fit agrees with all edge labels and that reversing the first
held-out label in a separate regression makes that row severe.
