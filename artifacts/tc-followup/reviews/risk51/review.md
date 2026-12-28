# Uniform 32 of 64 at cutoff 51

**Supports and reproduces.** This internal Codex review covers the
[proof](../../pilot/stronger/research.md) and
[verifier](../../pilot/stronger/verify.cpp) pinned in
[inputs.sha256](inputs.sha256). For every fixed simple graph on 64
vertices with at least 505 edges, the probability that a uniform 32-set
induces at most 51 edges is at most $49907093/10^9$. Deleting down to
505 edges only enlarges the event.

## Checks on the cases

* When $S_7\ge432$ the seven marks miss at most nine distinct pairs.
  Two sampled marks force at least $61-9=52$ edges. Given one mark,
  counting its missing neighbors among **all** ordinary rows makes $D$
  independent of the ordinary sample. For $0\le z\le9$ the minimum
  mean bound for $R-D$ is $13175/532$. Since $p_3-p_4>0$, maximizing
  the squared degrees bounds the ordinary variance by
  $246522757/778316$. Adding $81/7$ keeps the variance below 329.
  Cantelli gives a conditional bound below $17/18$ and total bound
  $1069/21594$ including the zero-mark case.
* Shifting spreads paired counts and endpoint degrees at fixed sum.
  This supports both the hinge and the squared-degree recurrences.
  Exact integer recurrence gave the hinge upper sum
  $1185067062696872321$ at radius 61 and validated every fallback.
  Checking both internal-edge endpoints and rounding the subtracted
  hinge down excludes 100 prefix cases. The largest bound occurs at
  $S_8=469$. Both penalties are nonnegative since crossing incidences
  are at most $\sum_{i>j}\min(j,d_i)$ and internal incidences at most
  $j(j-1)$. A backward suffix optimization gives $W\le34757$.
* For $t$ high vertices their degree sum $s$ counts internal edges
  twice. Thus $s\le m+\binom t2$ and at most $m-s+\binom t2$ edges
  lie within the low group. The low inequality follows by writing
  $d^2=d(d-r)+dr$ with $d-r\le t$ and $d\le z$. The high chord
  follows from $(d-a)(d-b)\le0$. The centered high sum is nonnegative,
  so testing the upper square root suffices. Empty groups force sums
  zero or $2m$. When the slope is negative the code uses
  $-\lceil-x\rceil=\lfloor x\rfloor$ for the upper endpoint.

The [boundary check](check.py) shows why 432 matters. Start with all
420 pairs touching seven marks. Remove ten pairs from one mark to ten
of 30 chosen ordinary vertices. Add 95 edges inside the other 27
ordinary vertices. Then $S_7=431$. Sampling that mark, a second mark
and the chosen 30 gives exactly $61-10=51$ edges.

## Independent grid check

[grid.cpp](grid.cpp) reuses the [older source](../../pilot/alternative/verify.cpp)
for graph bounds, candidate degrees, coefficient proposals and affine
enclosures. It checks each enclosure by cross multiplication at every
rectangle corner and every child knot on each side. Parallel knot lines
leave only these polygon vertices to check. The [run](grid.txt) covered
7,323,829 rectangles in 159,136 cells.

The second optimizer finds hull contacts by maximum slope and checks
feasible sums by binary search. Spending the degree sum in decreasing
marginal slope order across both groups maximizes the unrestricted
score. Concavity allows clipping this optimizer to the permitted interval.
In the original search the real affine pieces attain their maxima at
a knot or endpoint before rounding. Separate upward rounding is safe.

Each endpoint bounds the same actual histogram, even with different
splits. The deleted degree squared and neighbor degree sum each average
to $W/n$, giving the stated linear correction. Raising shared endpoints
preserves the bound. All 17 [grid entries](verify.txt) agree. The
[rational check](check.txt) at $W=34757$ gives $65988233291/1324$
billionths, rounding up to 49,840,056. The unrestricted grid alone
reaches 51,886,836 and misses the 5% target.

## Scope and replay

Fixed total rankings with consistent tie priority give
$\tau=1-2m/2016$. A bad panel starts at 505 inversions. Every panel
with at most 51 inversions passes surely. Appending unseen IDs in common
order realizes the [extension](../../../tc-overnight/t/theory/prehead.md).
The [example](example.txt) crosses from 51 to 52 by one replacement.
Independently grouping equivalent vertices confirmed both its count and
the [58 obstruction](../../../tc-overnight/t/theory/pilot-cover.md).
Cutoffs 52 through 57 remain open here.

The risk is per fixed bad panel. It gives no conditional error rate among
approvals, deterministic per-example certificate or savings guarantee
for [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
The [registered rule](../../../tc-overnight/plans/selection-supplement.md)
is unchanged.

Run from the repository root. The [commands](replay.sh) compare both
ordinary and undefined-behavior sanitizer builds plus the Python checks.
The [transcript](replay.txt) records the tools and results.

```sh
sh artifacts/tc-followup/reviews/risk51/replay.sh
(cd artifacts/tc-followup/reviews/risk51 && shasum -a 256 -c SHA256SUMS)
```
