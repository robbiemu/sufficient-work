# Keeping a challenger's extra observations

The [direction reader](../entry-direction/README.md) tests possible sets at the minimum visible depth $h$. Only the proposed winners and the members of a particular hypothetical set affect the difference of the two centered sums. If every hypothetical winner is visible to $j>h$, keep the exact squared difference from $h$ through $j$ and apply the [ellipsoid bound](../entry-direction/theorem.md#evaluating-3) only beyond $j$. Add the two squared quantities by orthogonality. Retain the original common-displacement check at $h$. The radius calculation is now sharp for one challenger or whenever all possible entrants **in this set** share their final observed depth, before outward rounding. The common shift need not be free if there are too few outsiders.

The [audit example](../reviews/entry-certificate/review.md#two-strict-boundaries) has two hidden coordinates, a challenger that could force a failure after 32 visits and a universal pass after 33. The last unknown coordinate then lies between zero and $4/3$ for entry. The old extension treats the already observed middle coordinate as movable when enclosing the ellipsoid. This can cost a 34th visit. We retain this example at two scales. At 4,700 the implementation rounds the squared boundary upward and still spends 34. At 14,100 the refined test stops after 33, correctly allowing both possible sets. [Control](summary.py)

[Plan](../plans/entry-refine.md) · [Implementation](refine.py) · [Breakdown](counts.txt) · [Receipts](prices.csv)

The priority path is unchanged through the new stopping decision. In a local process we temporarily replace just the hidden-difference subroutine. Only try the extra calculation if the previous one failed and the set permits it. Apply the same full fallback and [charges](../entry-direction/README.md#what-it-costs). With the deeper proxy the 104 first queries still cost 36,677 visits. The extra calculation covered 24 of 126 retried alternatives, without releasing a single request earlier. Across all 1,560 overlapping requests, 444 of 1,862 retried alternatives passed. Ten requests stopped earlier, saving 40 of 529,569 visits. The readout saved one of 46,473 visits on first queries and four of 706,769 across all requests. These are retrospective counts. The extra comparisons, including a repeated certificate test at deeper sets, may cost more than the saved work.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/entry-local
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/summary.py" | cmp - "$d/counts.txt"
python3.11 -B "$d/refine.py" | cmp - "$d/prices.csv"
~~~
