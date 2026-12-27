# Independent check of the longer mask comparison

**Supports 8,358 necessary bits** for infeasibility or one optimal mask at every rational ceiling on the [fixed 76-tile bank](../../interfaces/README.md). The cap is fixed length or worst-case prefix-free length. This internal Codex review checks the [longer comparison](../interfaces/windows.md) at the [pinned revisions](inputs.sha256). The exact unrestricted minimum remains open. The result gives no setup or serving cost improvement for [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md).

## Forced answers

On the counted sources the minimum gain and minimum price each exceed 37 full spreads in their list. Cancel common labels of adjacent counts to leave at most 37 on the smaller side. This separates both coordinates by count. The first feasible ceiling gives the second baseline. Successive count thresholds on the finite $2^{-88}$ grid give distinct prices by subtraction and labels by forced cheapest prefixes. At the maximum price sum of each count plus baseline the forced best sets recover the strict gain order.

In that order, let $H$ contain the positions above $j$. At the proposed budget both $H+X$ and $H+Y$ fit. With $|H|+2$ switches, missing a member of $H$ costs at least the smallest gain in $H$ minus $a_j$ relative to $H+Y$. With $H$ fixed the best pair avoiding $j$ is $Y$. Every partner earlier than $i$ loses to $i$ even if cheaper. Every later partner costs at least the cheaper of the two prices in $Y$, so pairing it with $j$ exceeds both candidate costs. These comparisons leave the single tested gap inequality. The small gap lies below $d_{j-3}$, and the large gap exceeds all previous gaps combined. Thus each requested outcome is strict regardless of earlier decisions.

For prices $(1,2,6,3,4,5,7)$ and gains $(0,1,2,3,4,8,9)$ add 100 to every entry. At budget 314 above baseline, $j=6$ forces $\{2,6,7\}$. Choosing the leftmost eligible partner 1 would miss that winner. Dropping 7 gives at best $\{4,5,6\}$, one tick behind $\{4,5,7\}$. Replacing the final two gain offsets by $(6,7)$ ties the tested pairs. The construction avoids this equality. Across three six-tile price grids, 174 of 3,114 curves had optimum ties elsewhere. All 2,172 tested decisions were unique, including 380 with equal candidate costs. [Boundary checks](check.py)

## Independent count by cutting permutations

Let $F_n$ sum $2^K$ over price permutations with the proposed tests. Let $G_n$ waive the earlier-cheaper requirement, scoring every position from the third that exceeds both predecessors. Set $F_0=G_0=1$. Splitting $F$ at the minimum excludes that position and the next two. The minimum supplies a witness for every eligible triple wholly to its right. Splitting $G$ at the maximum excludes the next two, and doubles the weight at the maximum precisely when it has two predecessors. Choosing the left labels gives

$$
F_n=\sum_{l+r=n-1}\binom{n-1}{l}F_lG_r,\qquad
G_n=\sum_{l+r=n-1}\binom{n-1}{l}(1+[l\ge2])G_lG_r.
$$

For every distinct labeled price table each price permutation occurs exactly once as first-gain order varies. Forced queries separate these orders before reading the test bits. Hence arbitrary choices at other ties cannot collapse the count.

## Private words and second tables

Using the [11 low digits](../../normal-bits/construction.md), restrict each higher field to $k/4096$ for $-256\le k\le256$. All are BF16 with A8 code zero including nearest-even endpoints. One field with drive product $nh$ and weight sum $w$ has step $nhw\,2^{69}$ gain ticks. Each step fits the preceding interval. The first field alone extends $2^{77}$ sites past $76(2^{75}-1)$, the gap construction's upper bound. All 76 fields recover the full private interval.

I used the [baseline construction](../price/lower.md) with the [511-entry correction](../price-challenge/review.md). The check recomputes the interval sizes and enumerates only prefix pairs $(q,b)$ whose predecessor $(q-63,b+128)$ falls outside the rectangle. Along each progression the worst second-task squared-loss derivative after gain cancellation is positive. Bounding private target errors by $448$ in $2^{-10}$ units gives the endpoint increment directly. All 386,367 shifts including tails contribute. At a shift gap $h$ the new distinct labeled vectors number $76![\binom M{76}-\binom{M-h}{76}]$ since every earlier overlap is inside the preceding cube. The initial gap is taken as $M$.

The complete $N_2$ integer agrees with [counts.py](../price/counts.py). The [independent output](check.txt) gives $\lfloor10^6 N_2F_{76}/2^{8357}\rfloor=1{,}101{,}791$. Both replays matched byte for byte. This check used the existing low-digit and four-square realizations without rebuilding full tensors.

Run from the repository root with Python 3.11 and assertions enabled.

~~~sh
set -eo pipefail
r=artifacts/tc-followup/reviews/window-check
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/../interfaces/windows.py" | cmp - "$r/../interfaces/windows.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
