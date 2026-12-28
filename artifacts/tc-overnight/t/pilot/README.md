# Sharp risk for a fixed ranking pilot

For a fixed panel of 64 candidates, choose 10 head insiders and 22 outsiders
by a uniform shuffle. Approve when at most one sampled outsider–insider pair
reverses the head grouping. Among panels with top-16 recall below 3/4, the
**largest possible approval probability is 1189/25662**, strictly below 1/20.
Increasing the cutoff to two permits 231263/2360904 on the same bad panel.

The [corrected note](../theory/pilot-rank-revised.md) gives the written
argument. [Registered.lean](Pilot/Registered.lean) proves the numerical bound
and attainment for both uniform subsets and the shuffle used by the gate.

| Cutoff | Passing subset pairs on the worst panel | All subset pairs | Exact fraction |
| --- | ---: | ---: | ---: |
| 1 | 10,161,049,974,090,048 | 219,304,343,511,437,184 | 1189/25662 |
| 2 | 21,482,017,224,540,048 | 219,304,343,511,437,184 | 231263/2360904 |

The extremal full order is **I¹¹O⁵I⁵O⁴³**. There are 48 outsiders,
five in the first 16 and 43 below the missed insiders. The [archived
note](../theory/pilot_rank.md) printed 27 in the last block. The saved
[Python formula](../theory/pilot_rank.py) already uses 43.
[`Examples.four_blocks`](Pilot/Examples.lean) checks the rank ranges.
Taking insiders of ranks 0 through 9 and outsiders of ranks 21 through 42
gives a passing draw with zero reversals on this bad panel.

## What the probability means

Fix two total orders of the same candidate IDs before sampling. A key
includes its deterministic tie priority. The key observed on a probe must
agree with the key used for the full reference order. Represent each ID
by its zero-based full rank, with smaller rank better. A head order is now
a permutation of those ranks. The first `k` are insiders, the remaining
`m = N−k` are outsiders. Listing outsiders by full rank gives canonical
subset representatives. It requires no access to unprobed keys in the
deployed comparison.

For positive `k`, recall is `(k − misses) / k`. For a target `r/d` with
`0 ≤ r ≤ d` and `d > 0`, the first bad miss count is
`floor(k(d−r)/d) + 1`. In the general theorem Lean's `h` is this lower
bound or any other prescribed minimum. Misses above `min(k,m)` are
impossible. Sample sizes for a probability statement satisfy `s ≤ k`
and `t ≤ m`. The formal count inequalities use natural numbers and exact
cross multiplication. The denominator `choose k s * choose m t` is positive
for these sizes.

The randomness is a uniform permutation independent of the panel, or
equivalently independent uniform subsets within the two strata. The
bound controls the chance of issuing a false assurance on a fixed bad
panel. The error rate conditional on approval can be one. A particular
stored permutation alone gives no randomization guarantee. Repeated
testing, other endpoints, numerical score fidelity and runtime are
outside this result.

## Proof and correspondence

All names below are in the `Pilot` namespace. The main theorem
[`sharp`](Pilot/Sharp.lean) gives a universal upper bound and **one**
attaining order for every sample size and every nonnegative integer
cutoff simultaneously. It covers the area, the total pair count, and
any statistic lying pointwise between them on rank-sorted outsiders.

| Step | Lean declarations |
| --- | --- |
| Represent arbitrary head permutations of full ranks in both directions and balance the misses | [`panel_of_order`, `Panel.to_order`, `Panel.balance`](Pilot/Panel.lean) |
| Enumerate each size-constrained subset once and recover it from membership | [`mem_samples`, `samples_nodup`, `recover`, `samples_length`](Pilot/Samples.lean) |
| Justify the exact binomial recurrence, histogram and denominator | [`pascal`, `selected_count`](Pilot/Binomial.lean), [`marked_law`](Pilot/Hypergeometric.lean), [`product_law`, `pilots_one`, `draws_pos`](Pilot/Law.lean) |
| Select the marks and bound the maximum rectangle between their product and the pair count | [`Panel.mark_bad`, `upper`](Pilot/Sharp.lean), [`rectangle_lower`, `area_le_inversions`, `gate_iff`](Pilot/Rectangle.lean) |
| Realize the four-block panel and attain the product on every draw | [`worst_panel`, `worst_misses`, `worst_cross`](Pilot/Witness.lean), [`worst_draw`, `worst_distribution`](Pilot/Sharp.lean) |
| Treat the rational recall target and calibrate the lower-tail decision, including jumps and empty acceptance sets | [`below_target`, `Panel.automatic`, `calibrated`](Pilot/Calibration.lean) |
| Enumerate total orders, take the two prefixes, and prove joint uniformity by relabeling | [`mem_orders`, `orders_nodup`](Pilot/Orders.lean), [`canonical_sample`, `picked_map`](Pilot/Pick.lean), [`relabel`](Pilot/Relabel.lean), [`uniform_pairs`](Pilot/Fibers.lean) |
| Transfer the subset counts to the actual unsorted prefixes | [`shuffle_law`, `inversions_perm`, `shuffle_counts`](Pilot/Shuffle.lean) |
| Specialize to the registered target, gate, risk and witness | [`Registered.bad_iff`, `cutoff`, `gate`, `risk`, `attained`, `shuffle_risk`, `shuffle_attained`](Pilot/Registered.lean) |
| Check exact top-set behavior and the one-miss clean-pilot formula | [`perfect_head`, `one_miss`](Pilot/Boundary.lean) |

Mark any `h` missed insiders and `h` winning outsiders before the draw.
Every marked outsider beats every marked insider. If the sample includes
`X` and `Y` of the two groups, the last sampled marked outsider has
position at least `Y` and beats at least `X` sampled insiders. The area
`A = maxⱼ j bⱼ` is therefore at least `XY`, also when `Y = 0`. Sorted
outsiders have nonincreasing beat counts `bⱼ`, so their sum dominates
`A`. At the four-block order every reversal is in this rectangle. Both
statistics then equal `XY`.

Splitting the subset enumeration on its first element yields the weight
`choose h x * choose (n−h) (s−x)` for exactly `x` marks, with zero weight
when `x > s`. Regrouping the two sample sums by their marked counts
gives the product distribution. The registered numerical proof reduces
two six-bin histograms in Lean. The lists of all subsets and permutations
specify the sample spaces. The 64-row check never constructs either list.

The implementation in [`night_metrics.py`](../night_metrics.py) filters
one shuffled order by head membership and takes the first 10 and 22.
These are `picked` in Lean. For any two prescribed subset pairs, move
the chosen elements to the front of each stratum and match positions
between the resulting lists. This induces an injective relabeling of
orders sending the first event into the second. Exchanging their roles
gives equal counts. Summing over both strata proves that one positive
integer multiplies both the denominator and every passing count.
Counting crossings is invariant under permutations of either prefix.

## Small examples and boundaries

With two insiders and two outsiders in full order IOIO, a single probe
from each side misses the only reversal on three of four draws. Each
pair has six preimages among 24 shuffles. The clean fraction is 3/4,
as predicted by the one-miss formula `1 − st/(km)`.

At cutoff one the area and pair gates agree. Above that cutoff they can
differ even though their largest probabilities coincide. In the word
OIOI the outsiders beat two and one insiders, giving area two and three
reversed pairs. [Examples.lean](Pilot/Examples.lean) checks both words,
the 64-row passing bad draw, the 32-row always-abstain case at 5%, and
the change from cutoff seven to eight on the 128-row design.

## Verification

Use Lean 4.36.0 at commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`
with its Lake and leanchecker on `PATH`. Lean core and the Python standard
library suffice. The [recorded run](verification.txt) used Python 3.9.6.
From this directory run

```sh
shasum -a 256 -c SHA256SUMS
LEAN_NUM_THREADS=1 python3 -B verify.py
```

[`verify.py`](verify.py) copies only the pinned project sources into a clean
temporary directory. It runs `lake --no-cache --wfail build +Pilot.<module>`
in dependency order, then checks the default target. The project sets
`-j1 -M512 -DwarningAsError=true` and disables implicit variable declarations.
It replays each of 18 modules with `leanchecker --verbose` and invokes
`lean -j1 -M512 -DwarningAsError=true -DautoImplicit=false --run ReplayPilot.lean`.
All 83 public theorem reports use at most `propext`, `Classical.choice` and
`Quot.sound`. The numeric proofs use kernel reduction.

The [executable replay](ReplayPilot.lean) and Python checks cover the following.

- For `(k,m,s,t)` equal to `(0,0,0,0)`, `(2,2,0,1)`, `(2,2,1,1)`,
  `(2,3,1,2)`, `(3,5,2,3)` and `(4,6,2,4)`, enumerate all binary orders
  and all subset pairs. Python evaluates the rectangle at every cut in
  the merged word and counts pairs directly. Both worst tails match for
  every possible minimum miss count and threshold. This covers 289 panel
  and design combinations, 20,677 pilot draws and 92 tail comparisons.
- For sizes through five, check 1,489 total permutations across the
  designs using Python's independent permutation iterator. Check the
  multiplicities of subset pairs and the approval counts.
- For 32, 64 and 128 rows, check 62 tails by a subsequence recurrence on
  the full word. When adding outsider number `j` after `i` sampled insiders,
  keep the extension only if `j(s−i)` is at most the cutoff. This calculation
  uses no marked-count formula for the numerator. It includes every
  miss count from zero to 16 at 64 rows.
- Four synthetic 64-row fixtures use equal head scores, two full-score
  levels, and smaller-ID priority. Python compares score and ID tuples
  directly. The fixtures have zero, one, two and five reversed pairs.

## Evidence and local review

The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`.
The [manifest](SHA256SUMS) identifies this formalization separately.
The saved inputs under `artifacts/tc-overnight/t` have the following
SHA-256 digests.

| Input | SHA-256 |
| --- | --- |
| `theory/pilot-rank-revised.md` | `0503d5c0f5f508abc31cca180799b6865f0e8df908fc6e178e73db3e362ce419` |
| `theory/pilot_rank.md` | `87e88422a9aa01d75978d11684d4820c7b9b849a416676b20e2543c373405a5c` |
| `theory/pilot_rank.py` | `adb952bf9d196bfc26ead6ade537278504cd427ad61675436c36756374e67297` |
| `night_metrics.py` | `e7e9521730aa74aab90ec9d192aff4ccc3dc874927dce93a6a14afcb2724b117` |

- **Accuracy.** The four rank blocks, fixed-key comparisons and filtered
  shuffle match the corrected construction. The link from numerical keys
  to ranks assumes a single fixed order across direct and pilot scoring.
- **Correctness.** Kernel replay checked the finite count proofs and the
  exact gate. Synthetic checks exercise the rank encoding. They make no
  empirical claim about the scoring system or its randomness.
- **Elegance.** One pair of rectangle inequalities covers both statistics.
  The same finite-sum partition proves the marked-count formula and the
  shuffle transfer.
