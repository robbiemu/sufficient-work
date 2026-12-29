# Fixed eight-output W4A4 projection test

Local plan written 28 December 2026 before fitting or scoring this experiment,
without an authenticated timestamp. Use the existing captures in revision
`f01269e9b1b8ebae9712ad309817db0974443ef3`. No model runs. This is a finite
[H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) screen on natural
vectors. Only the Walsh comparison keeps a Hadamard fixed.

## Projection and split

Independently at each of layers 0, 13 and 27 of Qwen3-0.6B, form an $8\times128$
matrix $W$ from all [Alice](../kv-cache-reuse/li-k-search/native-screen/README.md)
post-rotary queries in archive order (positions 4096, 4097, 16384, 16385,
then heads 0, 1 within each position). The FP64 reference for a group-zero
key $x$ is $Wx/\sqrt{128}$ on the decoded BF16 operands. Keep $W$ fixed.
Choose key indices $1024+\lfloor15361j/(m-1)\rfloor$, $0\le j<m$,
with $m=256$ for Alice calibration and $m=2048$ for
[Sherlock Holmes](../kv-cache-reuse/li-k-search/heldout-native/README.md)
evaluation. Drop any evaluation key equal to any calibration key within
that layer. Keep repeated positions' values within a split with multiplicity.
These two books are distinct but share some text. Keys are correlated.
The queries and keys need not co-occur in any causal call. No softmax,
value aggregation, learned model weights or inference quality are tested.

## Policy and candidates

Test three fixed transforms separately. Use normalized binary-order
Sylvester–Walsh, the [supplied sign circulant](layer.md) $C$ with word
`4a3500296e72d94ccf9c364782abf20e` and its orthogonal polar factor $P$.
Use $a_i=1-2\operatorname{bit}_i$ from low bit up,
$C_{ij}=a_{(i-j)\bmod128}/\sqrt{128}$ and first column of $P$ equal to
the inverse FFT of $\mathrm{FFT}(a)/|\mathrm{FFT}(a)|$ componentwise.

For mask $D$ apply $TDx$ and $T^{-\mathsf T}Dw$ for each row weight
written as a column. Use the full dual of $C$ by numerical solve. For
orthogonal transforms the dual is the same matrix. Quantize and
dequantize each transformed key and weight independently with one
width-128 group, step $9/70$ times that row's absmax, nearest even,
clamped to $[-7,7]$, mapping zero to zero. Use FP64 throughout. Carry
a common factor $\sqrt{128}$ in transformed operands, rounding
$70z/(9\max|z|)$ before undoing normalization, to preserve exact
half steps on dyadic sign sums where representable. Score the eight
dequantized dot products divided by $\sqrt{128}$.

Always include plain (all positive) first. The deterministic menu adds
the eight masks $s_i=a_{(i-t)\bmod128}$ in order $t=0,16,\ldots,112$.
Random search adds 4, 8 or 16 sign vectors from NumPy PCG64 seeds
601 through 609, one length-128 int64 bit draw per vector, $b\mapsto1-2b$.
Restart each seed across budgets, layers and transforms for matched
prefixes. Choose the first minimum actual calibration SSE in each arm
and freeze one shared mask per layer, transform and arm (per seed for
random search). Serialize all decisions before opening any Sherlock
capture. Keep every budget and layer regardless of results.

## Cost and gates

Single-thread numerical library settings, CPU, one common dense scorer.
In each layer warm up all arms once with seed 601, then measure one
round per seed in ascending order. Rotate the 15 arms left by one per
round from Walsh, $C$, $P$, each in order plain, menu, +4, +8, +16.
Charge elapsed time for BF16 decoding of selected rows, reference,
transform and dual setup, candidate construction including word
expansion where used, all scores and selection, and fresh verification
of the winning predictions and score. Exclude process startup, warmup,
file I/O, row sampling, historical word design, receipt generation,
replay and held-out evaluation. Record phase times and use the median
of nine total times per arm and layer. Check masks, candidate scores,
verification and timing sums on replay. Require identical decisions
and counts, allowing FP64 score drift (relative $10^{-10}$, absolute
$10^{-12}$). Elapsed times are observations.

For each frozen winner report total held-out SSE divided by total
reference energy, nearest-rank p99 of per-key squared error divided
by that key's reference energy, and count strictly above 3%. Require
positive energy for each key. Adapt the [synthetic gates](../h-geometry/bank-plan.md)
per layer and transform. The menu must

* have normalized SSE at most 1.5%, p99 at most 2% and severe fraction
  at most 0.1%,
* strictly improve normalized SSE on same-transform plain and have
  normalized SSE and p99 each at most the corresponding median over
  the nine same-transform +8 winners,
* cost at most the median same-transform +16 time.

Require all three layers for a family to pass. Report +8 timing too
and retain plain Walsh as a common reference. Seed medians describe
search variability only. Include a per-key failure example if present.
