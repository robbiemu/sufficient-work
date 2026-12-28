# Cyclic slots for the seven-bit decoder

This internal Codex check supports the [decoder](../../cover/decoder.md) at the
[pinned revision](inputs.sha256). It uses the [32-site equality case](../../cover/thirty-two.md)
checked in [cover](../cover/review.md) and [cap-prior](../cap-prior/review.md).
It applies to the deterministic joint vector code within
[GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
No geometric source was reverified here.

## From real words to a finite test

Assume a positive number of labels, a **nonempty** second source and every pair
of targets possible. One label fixes both outputs. For circle tolerance
$0\le D<1$, projection and the radius $\sqrt{1-D}$ enlarge every allowed arc to
the same length $g=\arcsin(\sqrt D)/\pi$ in turns. Empty arcs may be replaced
arbitrarily. The sphere admits the same normalization at $0\le B<1$, once per
label across all windows. Independent block rotations implement these pairs
with the two fixed seeds.

For each second target retain its compatible labels. An empty subset rules out
feasibility. In each other subset the sorted arc starts cover exactly when all
forward gaps are at most $g$, including the wrap gap of 1 for a singleton.
There are finitely many subsets. The order inequalities keep every gap
nonnegative and the subset gaps sum to 1, even with tied starts at opposite
ends of a closed lift.

In the resulting difference constraints a simple cycle has slope equal to
its number of gap edges, at most $M$, and integer intercept. A feasible
placement rules out negative constant cycles. Each subset forces a positive
lower bound by summing its gap constraints. At the largest cycle bound
$p/d\le g$, all cycles have nonnegative cost and $d\le M$. Shortest distances
from an added source are feasible multiples of $1/d$. In the interior of cell
$j$ precisely the slots $j-p+1,\ldots,j$ are active modulo $d$. At a boundary
closed arcs retain the adjacent coverage. This gives necessity and sufficiency,
including empty slots and repeated words. The fallback at loss 1 requires
only the full list to cover the second source.

For algebraic $0\le B<1$, each assignment asks for $M$ unit directions such
that for every unit target each window has some dot product at least
$\sqrt{1-B}$. Finite disjunctions, conjunctions and algebraic coefficients give
a real polynomial decision problem with algebraic witnesses when feasible.
This gives no polynomial running time guarantee. At $B=0$ finite covers fail,
negative budgets are impossible and at $B\ge1$ a zero sphere word suffices.

## Exact endpoint

At $B=D_*$, 128 labels permit the four-by-32 table and averaging forces
$D\ge1/2$. With 127, equality in the width bound $32/127$ would give that
reduced slot fraction. Each 32-slot window must contain at least 32 labels,
so every count equals its mean 32. Adjacent differences force 32-periodic slot
counts, all one by coprimality. Each window then contains 32 distinct sites.
The equality configuration is antipodal, so the normalized directions sum to
zero in every window. Adjacent differences force the directions themselves
to repeat after 32 slots, contradicting distinctness. The next candidate is
$31/123$ since $31\cdot127-32\cdot123=1$ and any intervening denominator is
at least 250. This proves the stated lower bound only.

Closed budgets matter. Requiring sphere loss strictly below $D_*$ forces
at least 33 compatible labels per angle by compactness and continuity of the
minimum over each finite list. The equality argument for 127 labels uses
rigidity at $D_*$, which the 31-site exclusion alone cannot supply.

## Independent two-circle checks

For a second arc length $h=a/b$ in turns, floor every lifted second start
to the $1/b$ grid. Gaps at most $a/b$ stay so, including across the wrap.
Thus for a given slot fraction the [replay](check.py) can cover a cyclic
$d$ by $b$ grid by trying every translate of a $p$ by $a$ rectangle through
the first uncovered cell. Closed boundaries follow from the adjacent cells.
All [ten cases](check.txt) agree with the [archived formula](../../../tc-overnight/shared/theory/charged-circles.md)
with singleton books and free radii. For example, at $M=8,h=3/8$ the least
width is $3/8$. At $h=1/3$ some second direction has at most two labels,
forcing first loss 1.

Run from the repository root with Python 3.11.15 and its standard library.

~~~sh
set -o pipefail
shasum -a 256 -c artifacts/tc-followup/reviews/slots/inputs.sha256
python3.11 -B artifacts/tc-followup/reviews/slots/check.py | diff -u artifacts/tc-followup/reviews/slots/check.txt -
(cd artifacts/tc-followup/reviews/slots && shasum -a 256 -c SHA256SUMS)
~~~
