# Independent check of the two-switch cost bound

**Supported.** I checked the [all-sizes proof](../../exact-set-random/all-sizes.md)
and its [supporting argument](../../exact-set-random/README.md) at
[manifest](../../exact-set-random/SHA256SUMS) SHA-256
`046d46d5e22f2c009383dc29c2a185f635e9b65fdaff083bcaf8be23dc2263fb`.
This internal Codex review covers exact unordered membership in
[T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md).
The ratio counts continued candidate-block work with a common nonnegative
schedule of positive total. Switches count changes of search direction.
Mandatory purchases may interleave. Update alignment and runtime remain
separate questions.

## Price and information

Under the [completion model](../../exact-set/README.md), every unfinished
row can take either sign. Thus one entire side must finish. The opposite
side must reach its first separating prefixes, even if some blocks are
free. At equal numerical scores open endpoints settle the comparison
before the ID. Reversing the whole key preserves this test.

On the extreme base panel, two unfinished opposite rows admit a defect
on one and a crossing on the other. These finitely many witnesses also
work for probability-one correctness. For each seed completing one group
first, its last-block order agrees through the hidden defect. Averaging
its rank, then taking a fixed worst input, gives the two defect bounds.
Balancing them with the base bound gives the stated $1+r$.

Sharpness ranges over queries and panels for each schedule. With the
particular query $(0,1)$ and one purchase every realized score lies
strictly between $-1$ and $1$. All unfinished rows span that interval.
Both sides must finish and the factor for this query alone is one.

The [sampling proof](../../exact-set-random/sampling.md) uses the true
cut only in the analysis. The first missing reference block fixes a row
at equal depth in both states. Persistence and the least lower key among
unfinished active rows force the active sets to agree. The nested sets
of missing voluntary purchases track one label until it is full.
Conditional on the starting state the terminal reference labels are a
fixed bijection. Inverting direction preserves closure. The fresh pass
includes full rows, so its pivot rank stays uniform conditional on the
switch. Once the pivot is full in the active set, exactly $s-1$ upper
keys exceed it and the observable saving bound is exact.

## Cost inequalities

If $y<z$, a loser still challenging at $h=d(w)$ must have positive
visible dot. A nonpositive dot gives an open upper end at $Q_h$.
Hence $o>-Q_h$ numerically. At $g=d(-o)>h$ every winner first clears
the lower test and all losers have cleared the upper test. At a proper
$g$ the relevant endpoints are open, and at full depth IDs settle ties.
Consequently $tx\le sy$ in the directional notation. For $s=a$ this
forces $z=y$ whenever $x>y$.

In that case a threshold reaching $y$ gives $h=\lfloor a-y\rfloor\ge a/2$.
The pivot belongs to the first $\min(T,h)$ positions with probability
$h/a$. Every other winner has probability
$\sum_{j=1}^h(a-j)/(a(a-1))\ge1/4$. At $a=1$ only the pivot exists.
An earlier switch can only reduce the optional charge. This justifies
the deficit $(a-x)/4$. A switch from $b$ requires $y<x\le H_b\le C_b$,
so the fresh pass returns by its pivot with expected optional charge at
most $(x+1)/2$. With $H=H_b>0$, subtracting the proof's convex combination
from its target gives
$b(a-H)(x+1)/(2a(a+1)(H+1))\ge0$. When $H=0$ no positive $x$ qualifies.

For $y\ge x$ the total charge caps excess at $y$, and $y>C_b$ rules
out a return. The final polynomial $3/2+5f/8-f^2/4$ increases on $[0,1]$
to $15/8$. Negative thresholds never trigger. The size-one threshold
is deterministic.

## Exact checks

The [check](check_cost.py) minimizes each piecewise quadratic margin
at knots and interior minima for 2,084 size pairs. On 13,152 three-row
cases it enumerates all depth assignments against explicit finite
completions. Their lower bound matches the sufficient price, including
free first or last blocks and both priorities. The strict case $y<z$
occurred 2,248 times.

For seven of 22 I exercised the archived reader with guarded next-prefix
callbacks for each possible first large-side ID and all seven weak-winner
ranks. The first completed loser forces seven first blocks and moves the
bound from 7 to 6.93. The switch probability is $3/80$. Returning reduces
conditional mean excess from 6.93 to 3.96. Independent weighting gives
$123169/101380<45/37<493243/405520$. Deleting the return fails for this
policy. A different one-switch policy remains open.

Both archived outputs and the [additional results](check_cost.txt)
matched byte for byte. Run from the repository root with Python 3.11.15
and assertions enabled.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/exact-set-random
r=artifacts/tc-followup/reviews/switch-cost
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$d/general.py" | cmp - "$d/general.txt"
python3.11 -B "$r/check_cost.py" | cmp - "$r/check_cost.txt"
~~~
