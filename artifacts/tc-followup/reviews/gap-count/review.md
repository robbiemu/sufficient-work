# Independent check of the winning-mask lower bound

**Supports 9,068 necessary bits** for fixed length or worst-case prefix-free length under the [choice-only contract](../../interfaces/README.md#contracts). This internal Codex audit targets the [revised proof](../../interfaces/thresholds/README.md) with manifest `4c13ad840e41ad39d5a1be3977dec555a069899e2d62c08115d23f40af305da6`. The supplied replay matched byte for byte, including 1,600 small forced decisions. [Input hashes](inputs.sha256) · [Independent checks](check.py) · [Output](check.txt)

## What can change on the fixed bank

I used the [normal BF16 weights](../../normal-bits/construction.md) and the [registered quantizer](../../../tc-overnight/plans/shared.md). Deriving the low rates from the decoded products gives $2^{7j}$ gain ticks per digit step for $0\le j<11$. In each high field the 513 BF16 levels $r/4096$ for $-256\le r\le256$ all encode to zero, including the two nearest-even ties. Each translated interval touches or overlaps its predecessor. This recovers the claimed $M$ using only those levels. The four addresses per tile are disjoint and the two tasks have separate source batches. The special row has zero decoded difference. Its presence on one label leaves every private gain rate unchanged.

At zero common gain shift the [baseline argument](../price/lower.md) needs only $q=b=0$ before compensation. I checked the fine-root spacing through $2^{36}-1$, used the four-square theorem for the first $2^{72}$ loss sites, then bounded each jump in columns 4 through 12. In columns 13 through 15 the lengths $(a,b',-j)$ satisfy $a+32b'-4096j=0$. The linear drive terms cancel. For old and new displacements $s,t$, the remaining jump per regular row in one column is at most $|s-t|(|s+t|+7/8)$. Each stage fits the preceding interval even at the extreme private errors. Averaging the two signed endpoints removes the private linear term. The resulting count is the claimed $A$ for every price vector. Shared inputs can vary while their net gain shift stays zero. The [511-entry correction](../price-challenge/review.md) is valid and the compensated prefixes here reach only 497.

The spread is below $1{,}277{,}318$ in physical units. Each price and gain exceeds $85{,}766{,}148-640{,}000-1{,}277{,}318$, more than 37 spreads. Cancelling common labels proves strict separation of adjacent counts in both coordinates. These bounds suffice on the constructed sources without assuming the full-fiber capacity estimate. Infeasibility fixes the second baseline. At each count threshold the distinct prices force the entire cheapest prefix. Successive differences recover the labeled prices even if a first-gain change has moved the first baseline.

## Why the tests separate assignments

After cancellation against the top $q$ references, the selected lower positions and missing upper positions have equal size. Any cut between the two halves of an even pattern supplies a valid $q$. Different cuts can realize the same pattern. The count uses it once. With the two end coefficients set to zero, first differences of the gap coefficients recover the signed positions.

The rounding error in four times a reference gain deficit is at most $3m/2=51$, since each side has at most 17 residues in $[0,3]$. Thus separated price deficits give strictly ordered gain deficits more than one tick apart. The price gap leaves at least $284-51-4=229$ ticks beyond four times the corresponding cheap gain increment. Summing gives $a_k<M/4$. At a test ceiling the reference-only option costs too much. With $r\ge2$ cheap tiles the lost $r-1$ references cost at least $(r-1)M/2$ in private gains, exceeding the entire cheap contribution. A later cheap tile loses at least its extra price less 51 in fourfold reference gain. The slack of 229 excludes it. These comparisons also cover an empty pattern, with impossible counts omitted.

Only the previous cheap tile with the top references and the tested tile with its specified references remain. At the larger of two distinct assigned deficits the two sources force opposite answers. Their common price gap admits that test. Repeated prices are unnecessary in this subfamily. Ties elsewhere cannot help a decoder reuse a packet. For a zero-error scheme with a sure cap, fix coins simultaneously on the finite family and the finite separating queries. A binary prefix-free code of maximum length $B$ has at most $2^B$ leaves.

For a small check take private prices $(0,61,95,128)$ and gains $(0,z,151,160)$, adding 1,000 to every entry. Both spacing constraints are tight at the larger pattern. At 2,156 above baseline the one-based winner changes from $\{1,4\}$ for $z=1$ to $\{2,3\}$ for $z=10$. At $z=9$ the two tie.

I also generated seven full source batches with the [existing constructor](../price/replay.py), re-encoded them using the normal-bits encoder and summed both exact squared losses across 4,864 rows and 32 columns. The second price words include both endpoints. The 34 reference prices are a common translate of $281\cdot3^j$ for $0\le j<34$. Distinct patterns are separated by at least 281 because the highest differing ternary place dominates all smaller terms even with coefficients of magnitude two. At a common ceiling 2,246 pairs fit and three switches cannot fit. The two legal gap choices forced zero-based pairs $(0,72)$ and $(23,49)$. Reducing the larger choice by one tick tied precisely those pairs. The four second batches checked the starting baseline, the filled low columns with maximal square sum and both compensated endpoints. All public codes and all predicted gains agreed.

## Price-list count

For fixed patterns there are 43 unit coefficients and 33 reference-gap coefficients at most 715. Substituting the slacks gives constant term $1+41\cdot284+\sum C_\ell$, so rounding down in the stated simplex keeps the last digit at most $M-1$. The sorted list reconstructs every integer slack. Each rounded cell has volume at most one. For any pair of patterns a differing coefficient leaves at most 561 unit intervals in its coordinate after fixing all others. The projection volume ratio is $76C_\ell/N$. The union bound therefore holds before rounding. Strict prices allow all $76!$ labelings. Distinct assignments are separated by the tests above. Jensen's inequality applies since the reciprocal product is log-convex.

I recomputed the mean coefficients by complementing the $h$ positions right of a cut. The resulting size $t$ has parity $h$ and the original left count minus right count equals $t-h$. Summing twice the smaller count gives
$$
2E_{34-h}=34\cdot2^{32}-\sum_{t\equiv h\pmod2}\binom{34}{t}|t-h|.
$$
As a second check, directly cover the projected bad integer points by disjoint half-open unit cubes. Each fits in the projected simplex enlarged by $43+33\cdot715$ in weighted capacity. The same count then holds with the excluded fraction multiplied by $(1+(43+33\cdot715)/N)^{75}$. Both exact ratios to $2^{9067}$ round down to $1.592193422251$ at twelve decimal places.

This raises the [earlier lower bound](../window-check/review.md) for exact answers at every rational ceiling. The unrestricted minimum remains open. For [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) the result constrains retained information on one constructed bank. It establishes no savings in total calibration work, no trained-model frequency and no bound for a preselected short list of ceilings. For a given query limit, how many independent comparisons can a fixed set of ceilings preserve?

## Replay

From the repository root with Python 3.11.15 and assertions enabled.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/interfaces/thresholds
r=artifacts/tc-followup/reviews/gap-count
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
