# Earliest decisions for a strict gradient cosine

**Supported in the ordered oracle.** This internal Codex review checks the
[argument](../../progressive/theorem.md), [integer guard](../../progressive/strict.py)
and [revised allocation checker](../../progressive/ledger.py) at the exact
revisions in [inputs.sha256](inputs.sha256). The real-valued rule stops at
the earliest sufficient prefix. The finite checker can continue at a contact
or on a thin interval. I found one such interval that made the original guard
raise an assertion. The revised guard passes that regression.

## What has to be read

Let $A_j$ count candidates still admitting both outcomes after prefix $j$
on the actual input. Prefix zero includes the head, and prefix $L$ is full.
A completion with the opposite decision can preserve the entire transcript
through prefix $j$, including all retained fields. Independent rows let us
preserve every reply elsewhere. An error-free rule must therefore reach
block $j+1$ on that candidate, even when interleaving rows. Conversely the
two support tests stop every determined row. The unresolved sets are nested
since each purchase restricts completions.

For $n$ rows this gives $\sum_{j=0}^{L-1} A_j$ candidate block visits and
$n-A_{L-1}$ full evaluations saved, with exact full scores for survivors.
This answers [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
conditionally for the stated strict cutoff, including the version with no
record. It charges one visit per new block with continuation. Heads, the
full query, decision arithmetic, tape retention and any restarts cost extra.
A fresh full pass to acquire all words already spends every full row.
The lower bound concerns arbitrary real completions in orthogonal blocks
of positive dimension. Tied gradients, information from the model and
constraints relating candidates could change it. Nothing here validates
the panel inputs, census totals, Lean files, training effects or elapsed time.

## Positive, negative and zero cutoffs

Take the visible candidate energy $d>0$, query energy $Q>0$, visible dot
$a$ and hidden query energy $v$. At a positive cutoff any candidate can
reject by a sufficiently long tail opposed to the hidden query, with any
direction usable when $v=0$. To check for a pass at $t>0$ use $A=a$.
For a rejection at $-t$ use $A=-a$ and allow equality. If $v>0$, a
positive signed numerator $y$ requires tail energy at least $(y-A)^2/v$,
attainable by a parallel or antiparallel tail. Thus the independent test is
whether, for some $y>0$,
$$
(v-t^2 Q)y^2 + 2t^2 QA y - t^2 Q(A^2+dv)
$$
is positive or, in the reflected case, nonnegative. The constant is negative.
The leading coefficient, linear term and discriminant give the test in
[check.py](check.py). In particular, $v=t^2Q$ and $A\le0$ leave only an
unattained limiting contact. When $A>0$ the maximum signed cosine is
attained, so an exact tie rejects. For $v=0$ a positive maximum requires $A>0$
and is attained at zero hidden length. At cutoff zero only the sign of
$a$ matters if $v=0$, while $v>0$ permits either sign.

This verifies (1) and its reflected version. At $t=1/4$, $v/Q\le1/16$
is necessary for an early rejection. At equality the test rejects exactly
for $a\le0$. The argument is for a proper prefix with a missing dimension.

## All angle fields and contact

Write $d_i$ for a purchased prefix energy. Its fraction of total energy is
$(d_i/d)x_0$, so multiplying its cell by $d/d_i$ and intersecting gives
the exact bounds on $x_0$. Future fields bound cumulative fractions.
Conversely $x_0>0$ fixes the total $D=d/x_0$. Each remaining block can
have whichever of its two axial orientations maximizes a signed dot.
Even dimension one suffices. Mixing any closed solution with a positive
fraction of a consistent strict solution satisfies all open edges. The
objective tends to the closed value as the mixing fraction tends to zero.

Both kinds of additional fields can force a decision at $1/4$.

* At head $1$ with query $(0,1,32)$ the rows $(1,8,0)$ and $(1,0,8)$
  share current word 7 and give opposite answers. The former has next word
  0. Its last block takes less than $\sin^2(\pi/16)$ of total energy, so
  every compatible score is below $1/32+\sin(\pi/16)<1/4$.
* With purchased energies $100,190$ and a unit query entirely in the last
  block, remaining scalars 3 and 4 give opposite answers with current word
  1. The earlier word 3 for scalar 3 implies $D<200$. Every compatible
  score is at most $\sqrt{1-190/D}<1/4$.

At $(a,d,v,Q)=(2,1,1,8)$ word 3 forces $x_0>1/2$. The lowest score
at a given $x_0$ is $(2\sqrt{x_0}-\sqrt{1-x_0})/\sqrt8$. Its infimum
is exactly $1/4$, excluded. The exact rule accepts. The numerical guard
continues without claiming necessity. Word 4 includes $1/2$ and allows
both decisions.

When weights vanish, contact depends on whether any maximizer is feasible.
Take $(a,d,Q)=(-1,1,8)$, two zero query energies, words 4 and 3, and
cutoff $-1/4$. A maximizing allocation for the negated score is
$(1/2,0,1/2)$ in the closure. It misses the second field's open edge.
Another maximizer $(1/2,1/8,3/8)$ satisfies both fields and really rejects
by equality. Smaller feasible $x_0$ can pass. The allocation checker
declines zero powers.

## Allocation and finite arithmetic

For signed $a\le0$, transferring excess $x_0$ to the next block preserves
all later sums and can only help. With positive remaining weights, a
consistent record supplies a path with positive masses. Mix a feasible
strict path slightly toward cumulative fractions
$\epsilon,2\epsilon,\ldots,1$ small enough at every proper upper edge.
The strict lower bounds survive. Transfer the first excess afterward if
needed. Mixing toward this positive path would improve any optimum having
a zero positive-weight mass, with gain of order $\sqrt{\delta}$ against
loss of order $\delta$.

On a free interval the maximizing masses are proportional to weights.
For successive slopes $s,t$ the coefficient of a cumulative displacement
is $(s^{-1/2}-t^{-1/2})/2$. An increase requires upper contact and a
decrease lower contact. These signs give the global concavity certificate
and strict concavity gives uniqueness. After committing an upper contact,
the old line still fits up to the first conflict, which then demands a
larger slope. The next commitment must have at least the old slope.
The reverse applies at a lower contact. The fixed start and every lower
contact lie below all subsequent upper bounds by positive feasibility.
Their next slopes are positive. An upper contact inherits positivity
from the preceding slope. Each restart advances at least one edge.

The integer table uses even scale $2^{192}$, so the half-angle division
by two is exact before the directed roots. With $G=2^{112}$ the signed
objective in (2) is multiplied by $\sqrt{dG}$. For the outer maximum,
positive segment roots round up and the subtracted root rounds down.
Inner witnesses reverse those directions. The map $s\mapsto16s|s|$
preserves sign and order. The target is $QdG$. The strict guard uses
the analogous rational comparison with a positive denominator. These
checks require truthful fields and consistently scaled exact integers.

**Fallback regression.** At total $D=2^{120}$, purchased energies
$D/2,D/2+1$ encode words 4 and 3. The current fraction is in
$(1/2,1/2+1/D]$, with no interior tick at resolution $1/G$. For
$a=0$, $Q=v=1$ both tail orientations give strict alternatives.
The original ledger at SHA-256
2cb488443bb7bf01d4de20b1f9250fbb2ed168dcce1ad1612b187b9864e6ad49
raised an assertion here. In the pinned revision the internal **certified**
call still stops and **decide** returns (None, False), correctly leaving
the decision and necessity open.

## Reproduction

The [checks](check.txt) include 99,372 no-word comparisons and signed
single-word tests on all 126 cells from one to six bits. For 5,676
four-weight paths and 60 six-weight paths they enumerate possible contacts
and compare objectives at distinct feasible positive interpolations using
256 extra root bits. The four-weight cases include 952 paths with both
slope changes. For 972 records they check the inner and outer edges by
exact double-angle radical comparisons, enumerate signed support paths
and compare releases with direct scores. They also check one-unit changes
around equality at scale $2^{600}$.

From the repository root with Python 3.11.15 and assertions enabled, run

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/progressive-proof
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
