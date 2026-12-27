# Checking the price of a direction-only approval

**Supported after two boundary corrections.** This internal Codex AI audit
covers the [lower bounds](../../entry-lower/README.md) under [manifest](../../entry-lower/SHA256SUMS)
`623de77876f16b0780c89e2b603646d08b52eab909042706a4e4f9b0906f0b72`
and the [refined screen](../../entry-local/README.md) under [manifest](../../entry-local/SHA256SUMS)
`e4d21193767ba716533468c6852b219c3b91196f5c10e8870fd66b60369cd34b`.
The 104 first queries with a paid 90% energy proxy require at least
**36,351** visits. The screen paid **36,677**. The 326-visit gap is
0.897% of the lower bound. The prices match on 52 of 100 passing
requests. All four failures require full fallback.

## Scope of the lower bound

In the [ordered oracle](../../exact-set/README.md#the-observation-model)
the full query and all readouts are available, and all 64 candidates
must be bought through the chosen proxy depth. The direction compares
the two centered sums in the full space. Each candidate has coefficient
3 if selected and −1 otherwise. Every approval must be safe for **all**
consistent unrestricted real tails, independently chosen by row. A
refusal costs all remaining blocks. Each query starts afresh.

* The positive seventeenth score lets an unfinished proxy winner lose
  by taking a sufficiently large negative query multiple. A nonproxy
  row can enter with arbitrarily large length when its remaining query
  length exceeds the sixteenth score of the others. At equality a
  positive prefix dot also works. Each attack gives opposite leading
  coefficients and limiting cosine −1. The same argument at the
  shallowest depth forces at least 16 finished rows scoring at least
  the remaining query length. Otherwise make the other unfinished scores
  negative and let a shallow row dominate.
* Let $C$ consist of the actual outsiders also left out by the proxy.
  Two free rows of $C$ at the minimum depth can supply any prescribed
  common shift. Split their required sum in half and add opposite
  multiples of a perpendicular hidden unit vector. Their scores tend
  to zero. A positive winning cut and room for the perpendicular are
  essential to this construction. The [component checks](../ordered-census/review.md)
  give room throughout this bank. With one or two changed IDs, the
  number of those IDs in $C$ plus any new replacements from $C$ cannot
  exceed the number changed. A replacement requires losing an actual
  winner. Three or four shallow rows in $C$ therefore suffice for the
  respective tests.
* Removing both changed IDs leaves an actual ordered list. If $m$ enter,
  retain its first $16-m$ and compare **each** entrant to the next key.
  An open upper contact loses even with first priority. An attained
  contact uses ID priority. Exclusion by a negative score is possible
  through the last proper depth when the selected cut is positive.
  With one entrant and a nonpositive rival threshold, a large positive
  multiple wins and the other 15 selected rows still score positively.
  Two entrants face at least the actual seventeenth score.
* In the bounded case the [winning ellipsoid](../../entry-direction/theorem.md#which-rows-could-enter)
  has squared radius $a^2/(t-V)-p$ and axial stretch
  $\sqrt{t/(t-V)}$. Here $a,p,V,t$ are the prefix dot, squared prefix
  norm, remaining query energy and squared rival score. The hidden
  difference uses coefficient −4 on each entrant. For one entrant the
  squared axial fractions are feasible. For two, the common sign of
  their longest axes can make the linear term nonnegative. Their
  unnormalized axis dot is the smaller tail energy. In
  [the pair calculation](../../entry-lower/conflict.py), subtracting
  one from the absolute difference of floored magnitudes and clipping
  at zero is a valid lower enclosure. The minimum over common shifts
  decreases with squared difference. A strict failure at a lower
  enclosure persists at the trial and under sufficiently close strict
  approximations to a forbidden boundary tie.

## From failures to block counts

An adverse completion at depths $x,y$ also refutes any shallower pair.
Thus the branch must purchase through $x+1$ or $y+1$ on the respective
rows. Different constraints may have different adverse completions.
Endpoint branching covers every demand pattern. Within a pattern,
increasing the chosen depth restricts the feasible extensions. Dropping
unresolved demands at the search cap preserves a lower bound. A previously
smaller price may cap a branch when taking the minimum.

For the fourth smallest depth $r$ in $C$, extending every shallower row
on the actual panel preserves sufficiency. At least four rows of $C$
now have depth $r$. At most three in $C$ were extended. Only rows still
allowed at $r$ can have credit, each at most $r-b_i$ above its initial
minimum $b_i$. Refunding the three largest such amounts in $C$ and all
others outside $C$ can only overpay. Later forced purchases reduce the
available credit. At $r=L$ this argument starts at full cost. Taking
the larger of the ordinary and fourth-depth bounds separately on each
request is valid.

The [small controls](controls.py) exhaustively compared 960 count and
conflict minima on seven variable rows, varying eligibility and whether
rows belonged to $C$. The early stops at zero and two expansions were
conservative. All 120 credit checks passed, including 62 with feasible
extensions. The archived 500-node searches stopped early on three
ordinary branches and 19 fourth-depth branches across all views. None
stopped early on first queries.

## An instance requiring a pair

Use query $(2,1,0)$ with the first coordinate visible and the other
two in one final block. Use ID order, 14 copies of $(.02,.01,0)$,
four of $(1,0,0)$, then 46 of $(-79/1150,0,0)$. Proxy and full winners
are the first 16. Their completion is mandatory. Both challengers
are still free. The visible centered sum is 8 for every possible set.

A lone entrant with hidden coordinates $(u,w)$ must satisfy
$3u^2+4w^2<4u$ to beat the cutoff 2. Its norm is below $4/3$. The
hidden difference norm is therefore below $16/3$, the exact safe
limit for two identical visible sums of 8. For two entrants, set both
tails to $(1,0)$ and one negative-head tail to $(121/50,0)$. Both
beat the incumbents and the negative head still loses. The centered
sums become $(8,-4,0)$ and $(8,4,0)$, giving cosine $3/5$. This
completion agrees with the first 16 purchases. Buying one challenger
on the original panel leaves at most one entrant. In the
[integer replay](controls.txt) the single-change bound is 16, both
pair bounds are 17, and the reader stops at 17 with two possible sets.

## Guard corrections

The [initial replay](../../entry-lower-first/bounds.py) under [manifest](../../entry-lower-first/SHA256SUMS)
`128f9237fe01bdf031a8e4a2d261dd40cdba8163424ef4f326e16ec72cb9bca8`
asserted strict decrease of tail energy and applied a strict ellipsoid
guard before testing entry. The [regressions](controls.py) use 17
positive unit heads followed by 47 negative unit heads, with zero
candidate tails and two coordinates per hidden block.

* Cumulative query energies $(1,2)$ give an open upper endpoint of
  one on the negative heads, equal to the cutoff. The original
  `entry_break` raised an assertion. The revised replay excludes entry
  first and gives price 17.
* Energies $(4,4,5)$ have a zero increment with a positive final block.
  The original `check` raised an assertion. The revision allows the
  plateau and gives price 32.

Both controls pass in all three revised modes. The archived prices and
summaries reproduced byte for byte on both revisions.

## Independent price and approval checks

I used Python 3.11.15 with assertions and the standard library. The
[separate calculation](audit.py) reads [component Grams](../ordered-census/panels.py)
one bank at a time, checks positivity and reconstructs prefix keys,
visible moments and the actual verdicts. It forms each hidden center by
splitting the tail at all observed entrant depths. Within each segment
it adds a fixed signed row sum and a query multiple using a common
integer denominator. It checks angles using the [scalar weight test](../direction-cost/review.md#independent-test-of-the-threshold).

For lower estimates I enclosed the two signed linear terms on a
$1/256$ grid and used the distance of the interval sum from zero.
I checked each archived price by ruling out every cheaper profile.
To limit shallow common rows, first charge the necessary one-step lifts
to eligible rows where possible. All these rows initially have the same
completion price. To keep a minimum number shallow, reserve ineligible
rows first. Buy the cheapest 16 eligible completions, including zeros
for completed rows. For the pair search split at a median demand. Either
the chosen row meets it or every incident demand at least that large
must be met by the partner. This verification uses 36,126 conflicts
across the branches needing them and has no node cap. It corroborates
the reported lower estimates. A larger bound may hold.

For approval, suppose the minimum depth is $h$ and every hypothetical
winner is visible to $j>h$. All proxy winners are finished. Every
nonzero coefficient in the difference therefore has its coordinates
through $j$ paid. The squared norm from $h$ through $j$ adds exactly
to the remaining squared norm. Beyond $j$ the entering ellipsoids share
one shape if all entrants stop there. At mixed depths the enclosure by
a shared shape remains conservative. The common-shift check still uses
the moments through $h$. Both the old and new bounds enclose the same
difference, so their minimum is safe. In the [earlier boundary](../entry-certificate/review.md#two-strict-boundaries),
the sharp squared gap is $256k^2/9$ at scale $k$. Rounding up loses
the release at 4,700. At 14,100 the refined reader stops at 33 visits.

The independent screen uses [weighted Cauchy bounds](../entry-certificate/review.md#independent-calculation)
and rebuilds the priority path. It matched all 3,120 final depth
vectors, charges, menu sizes and test counts, including 2,026 retries
and 470 successful retries. The 1,318 early approvals covered 18,102
possible sets counting repetitions. Every approval passed the reference.
The supplied refinement replay and both reports also reproduced byte
for byte. [Independent counts](audit.txt) · [Lower counts](../../entry-lower/counts.txt)
· [Refinement counts](../../entry-local/counts.txt)

| Proxy and view | Pair | Fourth depth | Combined | Paid | Direct |
|---|---:|---:|---:|---:|---:|
| Readout first | 46,454 | 46,454 | 46,454 | 46,472 | 47,616 |
| Deeper first | 36,247 | 36,351 | 36,351 | 36,677 | 47,616 |
| Readout mean | 47,298 | 47,298 | 47,298 | 47,302 | 47,616 |
| Deeper mean | 33,116 | 33,232 | 33,232 | 33,675 | 47,616 |
| Readout all | 706,415 | 706,536 | 706,536 | 706,765 | 714,240 |
| Deeper all | 521,369 | 523,167 | 523,186 | 529,529 | 714,240 |

On the deeper first query for `160-program0`, the fourth-depth price
rises from 574 to 615. On `160-program2` views 11 and 13 the capped
fourth-depth results trail the ordinary pair prices by 13 and 6,
explaining the last row's 19 additional visits in the combined column.
The `best_seen` column uses a hindsight choice including breadth.
For the deeper first queries it gives 36,661, with 53 tight passing
cases. The actual priority rule used the same 36,677 before and after
refinement, despite 24 successes on 126 retries. Across all deeper
views it saved 40 visits on ten requests. Readout saved one visit on
first queries and four overall.

## What this establishes

The first deeper comparison includes 20,608 proxy visits, with exact
continuation, and completes 3,190 of 6,656 candidates. Restarting each
extension costs 120,220 visits. Add 744 query blocks to both sides for
first queries, 2,976 individual blocks for means and 23,808 across all
overlapping subsets. Forwards, readouts, activations, arithmetic and
computing an actual update require separate accounting. I ran no
timings, model inference or training. The observations for individual
requests cannot be reused across this benchmark.

This supports the ambiguous-set direction part of [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
and a frozen-gradient [LESSER diagnostic](../../papers/selection.md).
Membership under [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md)
can remain ambiguous. The sixteenth score varies by panel, leaving
[T's fixed score cutoff](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
separate. A stronger observation oracle or restricted model tails could
change the price. These results give no whole-gradient probe cap.
On the first deeper request for `openbook0-letter` the screen deferred
seven oversized menus and paid 173 against 150. Would testing three
simultaneous changes raise this lower bound?

## Reproduce

Run from the repository root. The [inputs](inputs.sha256) pin the
revisions, earlier checks and manifests used by the scripts.

~~~sh
r=artifacts/tc-followup/reviews/entry-price
(cd "$r" && shasum -a 256 -c SHA256SUMS)
bash "$r/commands.sh"
~~~
