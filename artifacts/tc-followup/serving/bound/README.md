# Will the search fit, and will its answer take fewer bytes?

**A sufficient check before solving from calibrated loss cells.** On the frozen [two-batch W4A8 problem](../../plans/clipping.md) with a shared weight mask and private activations, the check gives a bound on both state charges and retained wire length. Apply it after construction, before enumerating the frontier. For every map where it succeeds the [unchanged solver](../../calibration/block_search.py) fits its logical limits from an empty meter, and its complete decision list uses fewer bytes than the [single table](../README.md). If it abstains, the compact table still supports arbitrary-mask evaluations. No impossibility follows.

## Two counts

Apply the [signed elimination test](../README.md#before-running-the-search). At a fixed weight mask each task can minimize each of its four activation bits independently. There is exactly one *pair of minimum losses*, even if several masks attain it. Every efficient loss pair is realized by some remaining weight mask with these minimum losses. Therefore at most $n=2^u$ efficient pairs remain when $u$ weight bits are free. Sharing activation decisions across tasks would spoil the count. For example a single fixed weight and a common activation choosing between losses $(1,0)$ and $(0,1)$ gives two efficient pairs instead of one.

Let $m=2^v$ count the remaining activation assignments. The actual solver branches on them. For an individual branch, at most $u$ weight switches remain after reduction. The branch charges one initial state and at most $2+4+\cdots+n$ transition admissions, hence at most $2n-1$ in all. On branch $j$ the old list holds at most $(j-1)n$ points and the new branch at most $n$. Merging them costs at most $jn$ admissions from $j=2$ on. For a transition, the input list has at most $n/2$ entries. Three times that many slots plus the old list fit in $2mn$. The initial reservation and the merge reservation of twice the combined length fit too. Thus test
$$
              m(2n-1)+n\big(m(m+1)/2-1\big)\le 50{,}000{,}000,
     \qquad 2mn\le 1{,}000{,}000.
$$
These are bounds on the actual meter with no retained comparison list. They do not bound process memory or guarantee uninterrupted execution. A charged full search also optimizes discarded alternatives within the branches. Do **not** substitute the final knot count for $n$ in these bounds.

## If the weight count alone is too large

Consider two or three free weight positions, one pattern of their bits and the move flipping all of them. For each task, sum over its blocks the maximum possible loss increase on the flipped tiles, taking the maximum over the surviving activation choices for each block. The other tiles cancel. If both upper bounds are nonpositive and one is strictly negative, no efficient pair uses that pattern. This is true even if the improving pattern is itself excluded by another comparison. The move at the same activation mask already dominates the original point in the feasible set. Iterate only until the size test passes.

Count the surviving masks with bitsets over the $n$ free settings. For low-to-high position $j$ the bitset where that bit is zero is $(2^n-1)/(2^{2^j}+1)$, which repeats $2^j$ ones and $2^j$ zeros starting at the low bit. Intersect the pattern bits and remove those hits from the current set. If $h$ masks survive, test
$$
  56+\lceil 2h a/8\rceil+\lceil h(g+8)/8\rceil < L_T
$$
with $g$ total tiles, $a$ the [loss-width bound](../README.md#before-running-the-search) and $L_T$ the exact single-table length computed from the coefficients. This certifies the list of prices and attaining choices only. It cannot replace arbitrary-mask pricing. A conventional implementation uses $O((u+1)n)$ bitset bits and at most $4\binom u2+8\binom u3$ pattern trials. Each trial requires a bounded number of bitset operations and a constant number of loss additions for these eight blocks. Signed elimination scans $O(g)$ cells per sweep and fixes at least one bit per nonterminal sweep. Width and single-table counts take $O(g)$ more arithmetic operations. The implementation checks the state bounds before allocating bitsets.

## What happened on the Qwen tables

This [retrospective check](../../plans/serving-bound.md) follows the first size screen, which abstained on 16 projections. All results were known when refining the bound. The two workloads share the weight choice and often favor the same clipping prescription. In 83 maps signed elimination leaves no free bit at all.

| First sufficient stage | Development | Comparison | All |
|---|---:|---:|---:|
| Count the free weight masks only | 14 | 151 | 165 |
| Also exclude pair patterns | 0 | 2 | 2 |
| Also exclude triple patterns | 0 | 1 | 1 |
| Abstain or predict incorrectly | 0 | 0 | 0 |

The loose maximum charges over the 168 maps are 4,841,440 admissions and 524,288 logical slots, both on 131. There a weight-only count of 8,192 falls to 232 after pairs. Two three-bit exclusions cut it first to 216, which still costs up to 8,264 bytes, and then to 204. At 110 loss bits and 84 mask bits the list bound is 7,808 bytes against 8,052 bytes for the coefficient table. In fact the map has 58 knots. Maps 117 and 130 each need just one two-bit exclusion, cutting 256 to 192. A total of 375 nonempty pattern trials supplied 30 exclusions. The sum of list bounds is 73,834 bytes, above the actual 29,908 but below the 535,379-byte table sum. The [five-tile example](../README.md#a-valid-input-where-the-storage-recommendation-reverses) correctly triggers abstention. Four tiles pass.

[Two local passes](totals.txt) on identical saved loss tables put the screen at 0.063580 and 0.063386 seconds for the 154 comparison maps. The additional checks against the saved receipts, bit assignments and every surviving activation combination for each exclusion took 0.096060 and 0.093784 seconds respectively. The initial archive read and common preparation are excluded. These are charges for a separate run. The screen is optional, duplicates some later work and provides a storage and state guarantee. It makes no claim of a total time reduction. The [baseline comparison](../README.md#work-and-measurements) remains separate.

## Replay

[Implementation](screen.py) · [Case records including first sufficient exclusions](cases.json) · [Checks](check.py). Run with assertions on. Recompute every decision and check against the saved lists and meter. Reprint only archived times.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/serving/bound
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/totals.txt"
~~~
