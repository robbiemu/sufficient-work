# Averaged prices for two lines at 45 degrees

**Supported.** This internal Codex audit checks [the diagonal-line result](../../axes/diagonal-lines.md) at SHA-256 `8dae7740bd195af84ab0020dea105b9a052a3153a4a58d0ba5f99b637c3bba6f` under the [averaged contract](../../axes/averaged.md#contract). The encoder knows both columns. Conditional on the mode every scalar rounds adjacently with its prescribed mean. The two products share one weight draw and have the correct restored means across modes. [Pinned inputs](inputs.sha256)

## All second budgets

* The linear map $(a,y)\mapsto(a,(a+y)/\sqrt2)$ carries the unit circle arc and its chord to the stated elliptical segment boundary. Scaling by zero forces both coordinates to vanish. An equal mixture of long pairs exceeds both requirements even at unit lengths. Thus every requested pair lies inside the domain of the convex minimum weighted cost, whose subgradient has nonnegative entries by monotonicity.
* At the first multiplier cap, lengths $1,\sqrt2$ tie. The second multiplier at or below its cap admits an individual maximizer of length zero or one. The table realizes both maxima together with first length $\sqrt2$. With both multipliers reduced to caps one can take $(\sqrt2,1)$. Reversing the reductions raises the support by at least their sum, enough since $d_i\le1$. This also works with the tasks exchanged.
* At capped prices the score decreases above length $\sqrt2$. Two unit outputs occupy identical or perpendicular lines. Maximizing their directional score gives the same upper bound $\sqrt{p^2+q^2+\sqrt2 pq}$ in both cases, attained on the arc. This covers every ambient dimension and width. The feasible table costs form a compact convex set. Adding the nonnegative orthant gives a closed set, and a strict separating nonnegative weight stays separating after a small positive perturbation. This passes the bound to hard budgets including $B=N_2$. Below that floor the integer norm bound rules out feasibility.
* Reflection about each target line gives the two arc realizations equal and opposite transverse components. All used integer signs agree with the rotated targets. Independent erasures before rounding preserve alignment and reduce the second moments. Affine elimination on the four planar output entries and two squared norms leaves at most seven modes. The scalar lift uses four half-weight columns per active row. At desired integer zero their four input means are $T/2$. At nonzero $z$ the two pair means are $z\max(1/2,|T|)$ and $-z(1/2-|T|)_+$. Their sum is $T$, including $T=0$. Each cell has one allowed sign. The two products are linearly independent, so each input span meets its weight kernel trivially. Matching the two input columns, $k-r$ kernel vectors and $r-2$ further image lifts gives the invertible gauge. Thus $k\ge r+6$ suffices, including deficient row rank.

## Curve and checks

When $d_1+d_2\le1$ disjoint singles give both floors. Write $p=d_1+d_2-1>0$ otherwise. In (31) the arc mass is at most $\sqrt2 p$, ensuring nonnegative singles under the stated condition. Expanding the support identity gives $g<(\sqrt2-1)st/(s+t)$ in the interior. This suppresses both long singles and leaves both unit singles and the chosen arc tight. The first excess increases strictly since $\cot(x/2)>\tan(\pi/4-x)$, and the second decreases by reflection. The slope of first loss against second is $-t/s$, strictly decreasing with $x$. This proves genuine curvature. A fixed finite table gives only a polytope of losses by using joint masses for modes and ternary draws. The three mode bits allow a new preinstalled table per budget.

At $B=N_2$ the second output equals its unit direction with probability $d_2$ and vanishes otherwise. In the first event the first projection is at most its squared norm divided by $\sqrt2$, by separating the integer coordinate along the second axis from all others. In the zero event $\ell^2\ge\sqrt2\ell-(\sqrt2-1)$ for every integer-vector length $\ell$. Thus the first excess is at least $(\sqrt2-1)p$. Masses $1-d_2,p/\sqrt2,d_2-p/\sqrt2$ on the first single, first long pair and second single attain it for every $p>0$. In particular equal lengths $2/3$ give losses $(\sqrt2/3-1/9,2/9)$. At $3/5$ the excess is $(\sqrt2-1)/5$. The [conditional comparison](../../../tc-overnight/shared/theory/nuclear-axes.md#randomization-of-axes-changes-the-answer) gives the claimed sum bound by substituting singular pairs $(3/5,0)$.

The [independent replay](check.py) uses $(\cos x,\sin x)=(24/25,7/25)$ and $e=\cos(\pi/4-x)$. Equal lengths $2/3$ give excesses $(1-c,1-e)/(3(c+e-1))$ with $c=\cos x$. At unit lengths the arc mass in (31) would exceed one. Put $L=1+\sqrt2-c-e$. Masses $(\sqrt2-1,1-c,1-e)/L$ on the arc and the two long pairs give losses $(1-c,1-e)/L$. Take $P,Q$ from the proof of (31) and $s=c-1/\sqrt2,\ t=e-1/\sqrt2$. The arc and both long pairs tie at $1/\sqrt2-s-t$, exceeding the unit singles by $\sqrt2(1-c),\sqrt2(1-e)$. The other entries score lower. This certifies the higher price at that budget.

For Gram entries $(a,b,d)$ ordered as two squared norms and the inner product, the squared maximum directional score over common rotations and reflections is
$P^2a+Q^2b+\sqrt2 PQ(d+\sqrt{ab-d^2})$
from the sum and product of the leading two squared singular values of $[Pu\ Qv]Z^\top$, where $Z$ holds the integer pair. The replay checks all 1,400 Grams from 390,625 pairs of four-vectors with entries in $[-2,2]$, including cap ties. It also checks conditional scalar laws, gauges and restored losses at rank three and width nine, including unequal lengths in both orders. The finite tests illustrate the dimension-free proof. [Transcript](check.txt)

This settles the [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) price in this unclipped ternary model at $2k(m+2)+3$ bits with separate real-table costs. Minimum width and mode count, paid transform descriptions, unseen inputs, other angles, overload, vector codes and nested lattices remain outside this conclusion. Can one characterize the smallest sufficient width?

Run from the repository root with Python 3.11 and its standard library.

~~~sh
set -eo pipefail
q=artifacts/tc-followup/reviews/line-price
shasum -a 256 -c "$q/inputs.sha256"
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | cmp - "$q/check.txt"
~~~
