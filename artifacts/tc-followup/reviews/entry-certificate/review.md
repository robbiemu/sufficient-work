# Certifying direction while winner sets vary

**Supported after a reader correction.** This internal Codex AI check
covers the [theorem](../../entry-direction/theorem.md) at SHA-256
`500043faaa64a3375e9903344ce177a97f85b10c2049418e1c004d66f399711f`
and the [study](../../entry-direction/README.md) under
[manifest](../../entry-direction/SHA256SUMS)
`603ca108a3ddfbb27801b4f961ca98991b6d3d0e39012b9a366c5c25f753373b`.
The mathematical criterion is exact at common depth with the cut above
the remaining query length, positive visible lengths of both updates
for each possible set, and two unfinished outsiders for each such set.
The examples below use scalar hidden blocks to show separately why common
depth and two free outsiders matter.

The [original reader](../../entry-direction-first/reader.py) under
[manifest](../../entry-direction-first/SHA256SUMS)
`e12c3a0aed910e1b5317aec11b484264cb0c9718c655c42e415b7af48959ae0e`
rejected query energies $(4,4,5)$ at proxy depth zero and $(0,4,5)$ at
depth one. Both leave positive energy after every proper prefix and
have positive energy at the proxy. The [revised reader](../../entry-direction/reader.py)
accepts both [controls](boundaries.py), paying 32 and 80 visits. It
still rejects an undefined proxy, an empty final query block or a drop
in cumulative energy. The guard was the only code change. Both revisions
reproduced the saved controls, counts and 9,360 receipts byte for byte.

## Selection and geometry

Write $w$ for the sixteenth finished score and $v$ for the query beyond
the shallowest unfinished depth $h$. All proxy winners have finished.
When $w<\|v\|$, a shallow row with tail $Mv$ beats the cut for large $M$.
All other unfinished scores can be made negative. The coefficients of
this new winner are $-1,3$, so the limiting cosine is $-1$. At equality
the difference of squared scores has the sign of
$2Ma\|v\|^2+a^2-p\|v\|^2$ for large $M$, with prefix dot $a$ and
squared length $p>0$. A positive dot still obstructs approval. With
$a\le0$ the upper endpoint is open even for the first ID.

Assume $w>\|v\|$. For $m$ entrants the other winners must be the best
$16-m$ finished rows. All entrants must beat the next finished key.
This suffices because all other unfinished rows can score below zero
independently. For cut $\sqrt t$ and individual remaining query $v_i$
let $V_i=\|v_i\|^2$. Entry requires $a_i>0$ and the attainable maximum
is $\sqrt{V_i+a_i^2/p_i}$. At equality a favorable ID is essential.
Completing the square in the score constraint gives center
$a_i v_i/(t-V_i)$ and squared radius $a_i^2/(t-V_i)-p_i$ in the
quadratic form $I-v_i v_i^\top/t$. The wrong sign after squaring is
impossible since $\sqrt{V_i}<\sqrt t$. Radius zero thus means a single
winning tie. At positive radius strict wins approach every boundary
point. The [coordinate tests](boundaries.txt) include both ID orders.

In the difference of the centered sums, a selected unfinished row has
coefficient $-4$. At common depth the centered ellipsoids share a shape.
Any deviation in their summed ellipsoid can be split in proportion to
the radii, including the zero-total case by taking all deviations zero.
At mixed depths each deviation satisfies the larger quadratic constraint
by zero extension. For a fixed difference the two remaining hidden
updates differ only by a common translation. Two unfinished outsiders
at $h$ can supply any prescribed sum by adding large opposite scalar
multiples of a hidden unit vector to its two halves. Their limiting
scores are at most $\|v\|<w$. This works on a line.

The [common-shift test](../../ordered-direction/theorem.md#one-quartic-is-enough)
minimizes the margin on that line even in higher dimension. At fixed
shift norm, balancing the completed lengths maximizes their product.
After balance first becomes feasible, the balanced margin increases
with squared shift norm. The first balancing shift is collinear.
For zero difference any axis works. Increasing the squared difference
by $\delta$ in an extra dimension reduces the dot by $\delta/4$ and
increases each squared length by $\delta/4$. The dimension reduction
therefore gives monotonicity even in one dimension. A failed test gives
a strict failure, which persists along allowed approximations to a
forbidden tie. Equality of the cosine to $4/5$ passes.

I checked the [radius calculation](../../entry-direction/ellipsoid.py).
Completing squares against a multiplier $\mu>\lambda$ gives (4).
Its derivative is increasing. At the stated upper bracket the negative
terms sum in magnitude to at most $r^2$. At an interior zero the proposed
deviation uses exactly the allowed radius. At $\mu=\lambda$ a finite
minimum requires $B=0$ and $C\le r^2(\lambda-1)^2$, leaving the parallel
component free to fill the constraint. The axial maximum uses parallel
alignment. Outward radius rounding and evaluating a feasible dual
multiplier preserve sufficiency. Candidate cross terms use only the
shallower paid depth and the center cross terms use paid query dots.
The 256-set cap and integer rounding can defer a valid approval.

## Two strict boundaries

**Unequal depths.** Modify the [study control](../../entry-direction/README.md#exact-control)
at $a=8$. Use $q=(2,1,1)$ with only its first coordinate initially
visible, fifteen $(.02,.01,.01)$ winners, a sixteenth $(1,0,0)$ and
a later challenger $(1,0,0)$. The other 47 rows are $(-51/470,0,0)$.
After the 32 winner visits, a challenger tail $(1,1)$ and one loser
tail $(1.45,1.45)$ give centered vectors $(8,-2,-2)$ and $(8,2,2)$,
hence cosine $7/9$. The actual best outsider is positive, so every proxy
winner must finish. Thus 32 visits cannot suffice.

At 33 visits the challenger's middle coordinate is known zero. It can
enter only with last coordinate $0<u<4/3$. Both visible sums are 8, so
the common-shift condition $4\cdot8^2\ge9(4u)^2$ holds throughout.
The enclosing ellipsoid at $h=0$ uses $v=(1,1)$, $t=4$,
$d_0=(0,-8/3)$ and $r^2=16/3$. It includes $z=(-2/3,-8/3)$ with
quadratic cost $43/9$ and $\|d_0+z\|^2=260/9>256/9$. That deviation
changes an observed coordinate. The reader pays 34. Keeping the known
part of the difference through the shallowest entrant would close this gap.

**One free outsider.** Use $q=(2,1)$, the first fifteen $(.02,.01)$
winners, a sixteenth $(1,0)$ and two later challengers with visible
coordinate one. Only their second coordinates are unobserved. The other
46 rows have visible coordinate $-609/4600$ and hidden coordinate zero
except for one at $67/60$. The first fifteen attain $\sqrt5$ with ID
priority. At most one challenger can enter. Either can do so.

Call the entrant's tail $u$ and the other tail $v$. Again $0<u<4/3$.
The centered vectors are $(a,z-2u)$ and $(a,z+2u)$, where
$a=799/100$ and $z=u-v-2/3$. Comparing the dot with $4/3$ times the
absolute determinant gives exactly
$$
 z^2\ \ge\ 4u^2+16au/3-a^2.
$$
The right side is nonpositive up to $u=a/6$ and stays below $1/9$.
For $u>a/6$, having $|z|<1/3$ would force $1/4<v<1<u$. The score
$(2+x)/\sqrt{1+x^2}$ increases to $x=1/2$ and decreases thereafter.
Its value at $1/4$ exceeds its value at one. Thus $v$ would outrank
$u$, a contradiction. All completions pass, including the unchanged
set. A free common shift would allow $z=0$ at $u=1333/1000$ and fail.
This establishes the role of the second free outsider.

## Independent calculation

The [checker](check.py) uses the archived [Gram loader](../../cutoff/bank.py)
and the [dual weight angle test](../direction-cost/review.md#independent-test-of-the-threshold).
It computes signed squared keys, counts how many finished leaders each
potential entrant could outrank and builds each hidden center block by
block. It uses a different upper bound on the squared gap.

Take a unit direction with squared projection $y$ onto the query axis.
Write $B,C$ for the squared parallel and perpendicular center components
and $r$ for the sum of deviation radii including the factor four.
The support of the translated ellipsoid in that direction is at most
$$
 \sqrt{By}+\sqrt{C(1-y)}+r\sqrt{1+(\lambda-1)y}.
$$
The last term follows by scaling the parallel axis by $\sqrt\lambda$.
For positive weights $i,j,m$, Cauchy bounds the squared norm by
$$
 (i+j+m)\max\{B/i+\lambda r^2/m,\ C/j+r^2/m\}.
$$
Indeed the weighted sum of squared terms is affine in $y$, hence
maximized at an endpoint. Bisection in floating point proposes integer
weights only. The checker rounds each radius upward, evaluates the
bound with rationals and rounds up to integral Gram units. Thus a poor
choice of weights could make the checker more conservative.

For the one-row price, the seventeenth reference score is positive
throughout. Any unfinished proxy winner can be driven out by a large
negative multiple of its remaining query. For any other row, freeze
the others and compare with their sixteenth score. A large positive
multiple can enter until the remaining query length falls below that
score or ties it with nonpositive prefix dot. Either change forces
opposite leading coefficients in the centered updates. On passing
requests the lower bound sums these necessary depths, including the
compulsory proxy. On failing requests the required refusal costs full.
Simultaneous changes could demand more work.

## What the receipts establish

The [separate calculation](check.txt) matched every field of the 9,360
receipts, including the final depths, approvals, recovered set counts,
geometry test counts, both schedules and waiting. There were 3,954
early approvals covering 38,721 possible sets counting repetitions.
All approved requests passed the full reference. The reader receives
query energies and paid prefixes. Its prefix moments stop at the
minimum paid depth. The full reference is an additional check. Waiting
agrees with the [joint yes procedure](../../ordered-direction/README.md)
on cost and restart charges, and on each row's depth for passing requests.
The joint procedure trying no can stop earlier on some failing requests.
The current service instead charges full for every refusal.

I recovered all six rows of the [comparison](../../entry-direction/README.md#what-it-costs).
For the first 104 deeper requests, 100 passed and 76 stopped early.
Of these 76, 73 still allowed several top sets and 23 had different
actual and proposed sets. The lower bound was attained on 49 passing
requests. The 36,677 visits include 20,608 proxy visits and finish 3,190
of 6,656 candidates. The lower bound was 35,568, waiting cost 37,027
and direct scoring cost 47,616. Thus early checks under uncertainty
saved 350 visits over waiting, leaving 1,109 above the lower bound.
The 569 bounded menus and 282 oversized deferrals involved 3,017
alternative sets among 3,106 geometry tests. Breadth cost 36,712 and
released 74 times under ambiguity. The [plan](../../plans/entry-direction.md)
separates that sensitivity. The files cannot establish design chronology.

Each comparison uses the same candidates, query, prefix definition,
precision and ties. Restarting every extension costs 120,220 visits for
deeper priority on the first requests. Full query blocks add 744 for
first requests, 2,976 for means and 23,808 across overlapping subsets,
in 744, 744 and 11,160 batches respectively. Forwards, readouts, storage,
restarts of other operations, menu construction and arithmetic have
additional costs. I ran no models or timings.

This supplies the ambiguous-set direction guarantee requested in
[T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
for a known full query and unrestricted independent ordered tails.
It can approve a proxy even while the membership tested by
[T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md)
is unresolved. It addresses the [LESSER diagnostic](../../papers/selection.md)
on frozen gradients. It gives no new whole-gradient probe cap,
post-training endpoint, or solution to [T's fixed cutoff](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
The sixteenth score is panel-dependent. Further constraints on actual
gradients can invalidate the adversarial lower bound. A next question
is how often charging only the uncertain coordinates of possible
entrants can close part of the 1,109-visit gap.

## Reproduction

Run from the repository root with Python 3.11 and assertions enabled.
I used Python 3.11.15 with its standard library. The [input list](inputs.sha256)
pins both revisions and the additional dependencies. The two calculations
stream one bank at a time.

~~~sh
r=artifacts/tc-followup/reviews/entry-certificate
(cd "$r" && shasum -a 256 -c SHA256SUMS)
bash "$r/commands.sh"
~~~
