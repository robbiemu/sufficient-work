# A uniform pilot may accept 49 discordances

**Supported and reproduced.** For each fixed simple graph on 64 vertices with at least 505 edges, the probability that a uniform 32-subset induces at most 49 edges is at most $49{,}988{,}089/10^9<1/20$. This internal Codex review checked the [argument](../../pilot/alternative/research.md) and [verifier](../../pilot/alternative/verify.cpp) at the [pinned hashes](inputs.sha256). Both original replays matched byte for byte. [Verifier output](verify.txt) · [Example output](example.txt)

## Splitting the graphs by degree sums

Deleting excess edges can only increase approval. For the [shift argument](../../../tc-overnight/t/theory/pilot_kendall.md), the two counts for samples containing exactly one shifted vertex keep their sum and move apart. This increases or preserves a convex hinge. For example, shift edges $13,24$ to $13,14$. The four triple counts change from $1,1,1,1$ to $0,1,1,2$. Approval at one falls from $1$ to $3/4$, illustrating why direct shifting of the approval indicator would fail. Every effective shift lowers the sum of edge endpoint indices. At termination any edge touching the last vertex forces the first vertex to be universal. Otherwise the last vertex is isolated.

[The count replay](cells.cpp) adds the two inclusion branches as integer sums before dividing by the subset count. At radius 61 the unrounded upper sum is $1{,}185{,}067{,}062{,}696{,}872{,}321$, within the verifier's mean bound $0.646650366$. The same calculation validates all 16,689 constant bounds for 32-subsets.

The hinge difference equals 12 on approval and is nonnegative otherwise. Given $k$ marked draws, the three edge classes have counts $e,S_h-2e,505-S_h+e$. Maximizing the mean over the two feasible interval endpoints separately for each $k$ weakens the Jensen lower bound on the subtracted hinge, a safe direction. [Exact rational checks](check.py) reproduced 319 exclusions. The largest bound occurs at $h=8,S_8=442$. Only $k=0$ contributes, with mean at most $91\binom{32}2/\binom{56}2=1612/55$. The correction is at least $3705/79178$. Rounding down gives $46{,}793{,}301$ billionths and rounding $(646650366-46793301)/12$ up gives $49{,}988{,}089$.

For the survivors, $S_6\le30+\sum_{i>6}\min(6,d_i)$, so the penalty adds a nonnegative term. Processing degree values from 63 down to zero with repetitions, keeping the best penalized score at each length and sum, gives the same upper bound $W\le33780$. This relaxation can include nongraphical lists. [Results](check.txt)

## Checking the deletion table

Shifting also increases or preserves $W$ and every top degree sum. I checked the upper table by marking an arbitrary subset, then testing both choices of marking for each newly added isolate or universal vertex. Maximizing the marked sum gives the top sum. Adding a vertex of degree $d$ raises $W$ by $d^2+d$ plus twice the previous neighbor degree sum. This validates the specified-degree restriction. Balancing integer degrees gives the lower endpoint.

[The checker](cells.cpp) reuses the proposed cells, coefficients and affine functions. It tests omitted neighbor sums by minimizing $a^2/d+(2m-d-a)^2/(n-1-d)$ over each discarded integer interval with the child bounds imposed. Empty groups use the single remaining group. This checks the square-root pruning independently. For each child segment it holds the scaled child coordinate $x$ fixed. The possible parent interval is
$$
[l,h]\cap[x+16(d^2-d+2A_d),x+16(d^2-d+2B_d)].
$$
The inequality is affine in the parent coordinate. Both endpoints are piecewise affine in $x$, so checking the segment limits and both endpoint switches suffices. The replay compares exact cross products. At each parent endpoint it tests every one- and two-degree mixture with mean $2m/n$. These exhaust the extreme distributions under mass and mean constraints. Interpolating for the actual histogram recovers the correction $(q+r)W/n$ since $\mathbb E a=\mathbb E d^2=W/n$. Raising shared endpoints is safe.

Of 159,520 cells, 27,699 passed by the hinge alone. The other 131,821 passed 98,897,528 section checks. The root interval is $[15950,37134]$. At $33780$ in $[33162,34486]$ the interpolated value is $33009949495/662$ billionths. Including all earlier knots and rounding up gives $49{,}863{,}973$ billionths. [Results](cells.txt)

The verifier's signed ceiling division handles negative numerators by truncation toward zero. For the specified run $W\le63\cdot1010$, $a\le1010$, and scaled coordinates are at most $1{,}018{,}080$. With coefficient magnitudes at most $10^8$, each uncorrected endpoint in the gap calculation has magnitude below $1.04\cdot10^{11}$. Its weighted numerator is below $6.7\cdot10^{15}$. The gap is at most twice that endpoint bound, so the degree hull ordinates stay below $7.2\cdot10^{11}$ in magnitude and the hull weights sum to at most $64\cdot63$. These products fit signed 64 bits. The scaled Jensen numerator is at most $49\cdot32^4\binom{64}{32}10^9<10^{35}$, within signed 128 bits. Both sanitized runs completed without diagnostics.

## Scope and replay

With two orders fixed before sampling and ties resolved consistently, $\tau<1/2$ starts at 505 inversions. Every panel with at most 49 inversions passes, and an observed restriction with at most 49 extends to that promise by appending the other IDs in identical order. In the [pre-ranking model](../../../tc-overnight/t/theory/prehead.md), acceptance saves 32 full candidate probes with reuse. Fallback needs all 64. Head, query and checking work remain. This addresses the ranking question in the [local LESSER framing](../../../tc-overnight/reports/selection.md). It gives no conditional error rate among approvals, update guarantee or individual exact score-cutoff certificate for [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md). The [registered cutoff](../../../tc-overnight/plans/selection-supplement.md) remains 48. The block counts reproduce both the example and the [failure at 58](../../../tc-overnight/t/theory/pilot-cover.md), leaving 50 through 57 unresolved here.

Run from the checkout root with Apple Clang 21.0.0 and Python 3.11.15.

~~~sh
set -e
set -o pipefail
review=artifacts/tc-followup/reviews/pilot49
src=artifacts/tc-followup/pilot/alternative
tmpdir=$(mktemp -d)
shasum -a 256 -c "$review/inputs.sha256"
(cd "$src" && shasum -a 256 -c SHA256SUMS)
clang++ -std=c++17 -O3 -Wall -Wextra "$src/verify.cpp" -o "$tmpdir/verify"
"$tmpdir/verify" | cmp - "$review/verify.txt"
python3.11 -B "$src/example.py" | cmp - "$review/example.txt"
cmp "$review/verify.txt" "$src/verify.txt"
cmp "$review/example.txt" "$src/example.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
clang++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all "$src/verify.cpp" -o "$tmpdir/ubsan"
"$tmpdir/ubsan" | cmp - "$review/verify.txt"
clang++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all "$review/cells.cpp" -o "$tmpdir/cells"
"$tmpdir/cells" | cmp - "$review/cells.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
