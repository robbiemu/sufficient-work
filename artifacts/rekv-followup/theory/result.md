# When paying to refresh Eq. 4 beats free switching

**Result.** On four equally likely synthetic BF16 caches, one paid refresh
needs 224 exact prompt pages on the 16-page grid. Any reader switching
among the original Eq. 4 head and shared lists needs at least 315, even
with every-page stopping and advance knowledge of the cache. A single
arbitrary permutation common to all four caches needs at least 307.5
pages on average. Both lower bounds are attained. Charging those readers
only for raw prompt pages still leaves the refresh ahead.

The earlier quartet allowed a cheaper switch to an initial head list.
Here the 96 decoy pages precede every target in every initial list.
The exact expansions make the matching target outrank the decoys on
a light head, so a refresh can bypass those pages.

## Information and legal actions

Use the [quartet's observation model, Eq. 4 certificate and resident
ledger](../../../drafts/refinekv-mixed-state-rescoring.tex). Initially
the reader knows the queries, page summaries, layout, IDs, exact suffix
and distribution. An opening retrieves a whole original prompt page
for all sharing heads. A closed page continues to use its summary even
if the reader can infer its contents. All arms observe exactly the
pages they open and use the same certificate. There is no advance
signal of the world.

For head $h$, write $Z_h$ for mixed mass, $M_h,D_h$ for the
remaining margin and distortion sums, and $T_h=Z_h+M_h$. An unopened
page has score $r_{hp}=m_{hp}/T_h+d_{hp}/Z_h$. A stop requires
$E_h=2(M_h/T_h+D_h/Z_h)\le 1/20$ on every head. Opening $p$
adds $g_{hp}\in[0,m_{hp}]$ to $Z_h$ and removes $m_{hp},d_{hp}$
from the sums. This cannot increase $E_h$. The mathematical counts
use exact reals. The replay also checks issuance of the rounded BF16
vector.

The switching reader gets the six descending initial head orders and
the descending initial order by $\max_h r_{hp}$. Ties can be
resolved separately on each list before the world is revealed. At
each step it chooses any list and opens the first unread page on it.
It may switch arbitrarily often and use all its feedback. For the
lower bound even list construction, feedback processing and switching
are free.

## Which sets can switching reach?

This is the prefix representation of a learning space. See David
Eppstein, [*Learning Sequences*, §§3.2–3.3](https://arxiv.org/pdf/0803.4030#page=10).
Here the actions are individual page openings.

For a family of permutations $L_i$, let $P_i(k)$ be the first
$k$ entries as a set. Ignoring early stopping, $S$ is reachable
exactly when it is a union of such prefixes. Equivalently, define
$b_i(S)=\max\{k:P_i(k)\subseteq S\}$. Then

$$
 S=\bigcup_i P_i(b_i(S)).
$$

Indeed, each chosen page and all its predecessors on the chosen list
belong to the final $S$. Conversely, consume each specified prefix
in turn, skipping entries already open. Every new entry is then the
first unread on its list. Using maximal contained prefixes gives the
same union. Maximizing the rank of an arbitrary member of $S$ on
each list would incorrectly fill gaps.

For a known world and every-page checks, minimizing cardinality over
passing unions gives the exact optimum. If a trace to a minimum union
passes earlier, that earlier set is itself a smaller passing union.
For hidden worlds these separate minima give a lower bound. A single
feedback policy may have to make identical decisions on still
indistinguishable histories. Here one policy attains all four minima.

A useful sufficient condition for switching to reproduce fresh
max-score choices follows from $T_h r_{hp}=m_{hp}+\lambda_h d_{hp}$
with $\lambda_h=T_h/Z_h$. The update bounds imply $T_h$ cannot
increase and $Z_h$ cannot decrease. Thus
$1\le\lambda_h\le\lambda_h(0)$. If each initial head list is also
nonincreasing in $m_{hp}+d_{hp}$, its order is valid throughout that
interval. Every adjacent score difference after scaling is affine in
$\lambda_h$ and nonnegative at both endpoints. Deleting opened pages
preserves the order. Compare the current scores of the first unread
pages on the participating heads to get a shared maximizer, also for a
batch with frozen denominators. This gives a maximizing choice in the
presence of ties. To reproduce a particular shared tie rule, require
a common page-ID tie rule consistent with the head orders at both
endpoints. The endpoint test takes one pass over the lists. The
construction below violates it.

## BF16 construction

There are 512 pages of 32 rows, dimension 128, and one exact suffix
row with zero key and value. Heads $h=0,\ldots,5$ query coordinate
$j=h\bmod 4$ with coefficient $+8$ for the first four heads and
$-8$ for the last two. The query has no other nonzero entries.
Write $u=(1,-1,\ldots,1,-1)$ of length 32. The world is
$w\in\{0,1,2,3\}$. Coordinates omitted below vanish.

| Block in ID order | Pages | Key columns | Value column 0 |
|---|---:|---|---|
| $A$ | 160 | Column $w$ has $(12,-12,0,\ldots,0)$. The other three of columns 0–3 have $12u$. | $u$ |
| $B_j$, in increasing $j$ | 64 each | $8u$ on column $j$ | $u/16$ |
| $C$ | 96 | $u$ on each of columns 0–3 | $u$ |

All inputs are exactly representable. The global value cap is one.
All means vanish. Permuting the sparse column preserves the ranges,
counts and norm bounds. The replay compares every header field,
including mean-error bounds, byte for byte across worlds. One opening
of $A$ identifies $w$.

A head on coordinate $w$ is *light*. All others are *heavy*.
A page of key amplitude $x$ on the queried coordinate and value cap
$v$ has deviation $x/\sqrt{2}$, base mass 32, margin
$32(\cosh(x/\sqrt{2})-1)$ and distortion
$32v\tanh(x/(2\sqrt{2}))$. Write $(m,a),(n,b),(c,f)$ for these
pairs on $A,B_j,C$ respectively, using $B_j$ only on its matching
head. Nonmatching $B$ pages have zero gain, margin and distortion.
Each opposite-sign pair gains one sixteenth of the full margin. Thus
gain equals margin everywhere except light $A$, where it is $m/16$.

The integer intervals below are strict. To verify them, enclose
$\sqrt{2}$ between consecutive multiples of $10^{-15}$ by
squaring. For $0<t<61$, add to the degree-60 Taylor sum for
$\exp t$ at most its last term times $t/(61-t)$, by a geometric
majorant. With $y=\exp(x/\sqrt{2})>1$, the functions
$16(y+1/y-2)$ and $32v(y-1)/(y+1)$ are increasing.

| Page | Margin | Distortion |
|---|---:|---:|
| $A$ | $(77455,77456)$ | $(31,32)$ |
| matching $B_j$ | $(4548,4549)$ | $(1,2)$ |
| $C$ | $(8,9)$ | $(10,11)$ |

## Exact passing sets and rankings

**A set passes precisely when all 160 pages of $A$ and at least 59
pages of $B_w$ are open.** Put $Z_0=16385$, $L=Z_0+10m$ and
$U=Z_0+160m$. On a light head the dense mass is
$Z^*=L+64n+96c<1082945<\min(39m,240n)$.
Passing implies $40M\le T$, hence $39M\le Z\le Z^*$.
One closed $A$ would violate this inequality. With all $A$ open,
every remaining gain equals its margin, so $T=Z^*$. Six closed
$B_w$ would imply $40M\ge240n>Z^*$, even with all $C$ open.

For sufficiency open exactly $A$ and 59 pages of $B_w$.
For $(z,k)=(L,5)$ on light heads and $(U,64)$ on heavy heads,

$$
 E=2\left(\frac{kn+96c}{z+64n+96c}
           +\frac{kb+96f}{z+(64-k)n}\right).
$$

Using the interval endpoints and dropping $96c$ from the first
denominator gives $E<0.045652$ and $E<0.046175$ respectively.
More openings preserve the pass.

Initially $A$ dominates in both terms. On each head,
$Z_0r_B<16385\cdot4549/(160\cdot77455)+2<10<f\le Z_0r_C$,
also for nonmatching $B$. Thus **every** supplied list puts all
of $A,C$ before every $B$, including the shared maximum list.
After opening $A$, the mixed mass is $L$ or $U$. The matching
light score is at least $n/Z^*>1/240$. A heavy matching score
is at most $(n+b)/U<1/1000$, and every $C$ score is at most
$(c+f)/L<1/1000$. Refreshing once now ranks all of $B_w$ first.

## Optimal counts and bytes

* One refresh reaches the minimum 219 at every-page checks, or 224
  on the grid.
* Every passing union contains a $B_w$ page and therefore all 96
  of $C$. Its size is at least $160+96+59=315$, regardless
  of ties or feedback. After $A$, switching to a light head's
  initial list reaches 315, or 320 on the grid.
* For any common permutation, sort its four stopping counts. The
  $i$-th prefix contains $A$ and at least 59 pages from each of
  $i$ disjoint $B$ blocks. It needs $160+59i$ pages for
  $i=1,2,3,4$. Opening $A$ then 59 pages per block in turn
  attains all four bounds, including after grid rounding. The
  every-page counts are $219,278,337,396$, the grid counts
  $224,288,352,400$. Randomization independent of the world
  cannot improve the mean.

The resident refresh pays the original fixed bill
$1120272+16177K$, the extra coefficient transfers $48(512+K)$,
the second ranking $124\cdot352+512$, and 1536 bytes to emit BF16.
There is one candidate. For the two lower bounds waive **all** costs
except 16,384 bytes per exact prompt page.

| Policy and checks | Mean pages | Charged bytes | Excess over grid refresh |
|---|---:|---:|---:|
| Paid refresh, grid | 224 | 4,824,944 | 0 |
| Best switching, every page | 315 | 5,160,960 | 336,016 |
| Best common permutation, every page | 307.5 | 5,038,080 | 213,136 |

The switching gap holds in every world. The common-order gap is a
uniform-world expectation. Reading and writing 12-byte sort records
at every binary merge level would add 186,624 bytes to the refresh,
preserving both gaps. Spilling and reloading its 24,096-byte running
totals after each of 14 batches would add 674,688 bytes, exceeding
both gaps. These are logical transfers with prebuilt summaries.
They do not establish device latency or natural-state frequency.

The supplied-list restriction matters. For example, an initial
list per head ordered by margin alone or by $m+d$ would put matching
$B$ ahead of $C$. Feedback plus either set of additional lists could
match the refreshed count.

## Reproduction and extent of the search

Run with Python 3, NumPy and assertions enabled from the repository root.

~~~sh
python3 -B artifacts/rekv-followup/theory/bounds.py
python3 -B artifacts/rekv-followup/theory/replay.py
~~~

[The rational sweep](bounds.py) varies the three key amplitudes and
the $B$ value cap. The ranges are $8$ through $16$ for $A$,
$4$ through $A-1$ for $B$,
$\{1/2,3/4,1,5/4,3/2,2\}$ for $C$, and
$\{1/32,1/16,1/8,1/4,1\}$ for the cap. Among 2,160 combinations,
129 satisfy the sufficient tests for an exact-real separation
including both raw-only gaps. Of these, 53 require 54 matching pages
and 76 require 59. The tests leave other cases undecided.

[The row replay](replay.py) checks the displayed construction and
$(16,12,3/2,1/8)$ in all four worlds with both checkpoint schedules.
It reuses the existing Eq. 4 reader and BF16 output guard, refreshes
after 160 openings, and verifies the emitted vector against a separate
rational dense enclosure. A full matching page contributes
$16v(y-1/y)$ to the positive-query numerator, with a sign change
for negative queries and a factor $1/16$ on light $A$. All other
output coordinates vanish. On the displayed construction the largest
issued bound is below 0.047057 and the dense error below 0.022240.
The replay prints the detailed ledger and asserts every count.
Offline raw precomputation, fresh-score cross-checks and dense checks
are diagnostic. Selection only uses the initial summaries and opened
observations. Full header and numerical output checks cover just the
two replayed constructions.
