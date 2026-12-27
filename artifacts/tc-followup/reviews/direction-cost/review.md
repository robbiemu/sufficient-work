# Joint direction and selection prices

**Supported after a domain correction.** This internal Codex AI review covers the
[theorem](../../ordered-direction/theorem.md) at SHA-256
`b15d424b12dee83c984f59308dec2910f036d1bcfc739659d50e80132d7951c7`
and the [replay](../../ordered-direction/README.md) under
[manifest](../../ordered-direction/SHA256SUMS)
`704912c6798c8de26cb11e86bbb92dfdec203b100e536cf82eb3f11c539ab5f2`.
Every field of all 3,120 receipts matched a separate calculation.
For the 104 first queries at the 90% energy prefix, 36,939 visits suffice
for membership and 37,027 for membership with direction. The latter
price is certifiably minimal on each request.

The [first theorem](../../ordered-direction-first/theorem.md) at
`1612eb63cc5efaf7a5cc0d9a5df857cd0e64cf05fecdcc509be7c6b9f0e53f21`
allowed $b=0$, a query $(0,1)$ with the second coordinate hidden and a
distinct private visible unit tag on every candidate. Set all candidate
query-axis entries to zero in the visible part and one in the hidden part.
The candidate Gram is positive definite, yet the proxy cosine denominator
vanishes. The revised theorem requires positive query energy through $b$.
The [regression](check.py) checks the replay's existing assertion and its
positive-energy control. No script or numerical result changed in this fix.

## Necessity and sufficiency

The comparison fixes the common depth $b$ for all 64 candidates and buys
whole additional blocks with exact continuation. Both returned centered
sums have nonzero projections at $b$. Correctness is required on every
consistent completion, including competing sets with degenerate updates.

* With independent unrestricted row tails and positive remaining query
  energy, two unfinished rows can take opposite score signs. A certificate
  fixes every winner or every outsider completely. At each numerical contact
  an inversion requires attainment and favorable ID priority. Reversing
  the whole order preserves this rule for the lower search. The
  [nested endpoint argument](../../exact-set/README.md) gives the least
  depths on either side. Once membership is forced, **every** remaining
  tail assignment preserves it.
* Write the proxy and reference coefficients as $x_i,y_i\in\{-1,3\}$.
  An unfinished row can dominate both sums by growing in one hidden direction.
  Its limiting cosine is the sign of $x_i y_i$. Thus a yes forces all
  disagreements and a no forces all agreements. With winners complete,
  the possible remaining pairs are $(-1,-1)$ for yes and $(3,-1)$ for no.
  With outsiders complete they are $(3,3)$ and $(-1,3)$ respectively.
  The two no cases require multiplying the second or first sum by three.
* Let $m_i$ be the maximum of the membership and forced depths. At any
  proposed stopping depth $h=\min_i h_i<L$, the hidden difference for
  yes or sum for no has zero coefficient on every unfinished row. The
  paid complete rows therefore fix $d$. A single row still at $h$ can
  cancel every deeper observation of the others and realize any common
  or opposite displacement. Every transcript with this minimum and
  $h_i\ge m_i$ faces exactly the same universal test.

Consequently the cheapest transcript on a side for the actual verdict
has depths $\max(m_i,h)$ at the first successful $h$, taking $L$ if all
proper depths fail. At a failed test both answers are possible, since
a remaining row can also force the attempted sign in the limit. An attempt
at the wrong verdict reaches full depth. Minimizing over the four charges
gives the hindsight benchmark. If the best outsider scores at least zero,
an unfinished winner could fall below it. This forces completion of every
winner. A nonpositive last winner gives the reverse statement.

The upper yes policy can lose only to a lower certificate costing at
least $48L$ or to an upper no certificate. The latter completes 16 winners
and $32+|S\cap F|$ common outsiders. The numerator never exceeds $64L$.
For sharpness the private tags make the two extreme scores
$\pm2/\sqrt3$, strictly beyond the opposite open endpoints $\pm1$.
Follow the path with all hidden signs matching their heads. Flip the reply
that first completes either sign group. Earlier replies stay unchanged and
the changed row scores zero. Every unfinished opposite row could cross
zero. All 64 must now finish. The unchanged group
alone certifies membership in hindsight, and equal selections with nonzero
visible sum certify direction. I checked all 64 changed IDs. Inserting
zero intermediate blocks preserves the argument. This establishes the
deterministic worst case over the stated class, including $b=0$.

## Independent test of the threshold

I checked the original collinear reduction. At fixed radius the opposite
case minimizes the length product at an endpoint. For common shifts the
worst product is largest at equality, or at the endpoint nearest equality.
The balanced margin increases with squared radius and the first balanced
radius is itself collinear. In the original quartic the
positive leading coefficient makes an odd-multiplicity root necessary
and sufficient for a negative interval. The separate dot test is essential.
To certify a no, the endpoints of the positive-dot interval have strictly
negative quartic because both lengths are positive. **Every** internal
root invalidates that certificate, including a double root. The signed
Euclidean remainders preserve Sturm variations. Successive gcds reduce
each multiplicity by one, giving the alternating count in
[the implementation](../../ordered-direction/extremes.py).

For a separate test I optimized a positive scalar weight. Use the theorem's
scaled $P,Q,T,D,A,B,C$, with $s=1$ for common and $s=-1$ for opposite.
Write $R=\|z\|^2$, $w=z\cdot d$. Then
$$
 A=P+D/4+R+w,\quad B=Q+D/4+R-w,\quad C=T+s(R-D/4).
$$
The margin $M=5C-4\sqrt{AB}$ is the maximum over $\lambda>0$ of
$G_\lambda=5C-2(\lambda A+B/\lambda)$, attained at $\sqrt{B/A}$.

For $D>0$ and common shifts minimize $M$ over $R\ge w^2/D$.
A minimum exists since $M$ grows at least as $R$ plus a constant.
An interior minimum would require $A=B$ by differentiation in $w$,
then $\partial_R M=1$. Thus a minimizing point is on the boundary,
realizable even in one hidden dimension. At this point the maximizing
$\lambda$ gives an affine $G_\lambda$ with the same gradient as $M$.
Every feasible segment from the minimum has nonnegative directional
derivative, so this affine function has its minimum there too. This
justifies maximizing the minimum over weights. For opposite shifts we
maximize over both $z$ and $\lambda$ to look for any passing completion.
The margin tends to minus infinity as $\|z\|$ grows, so its maximum is
attained.

Completing the square in $w$ gives the relevant extremum as the maximum of
$$
 5T-2(\lambda P+Q/\lambda)
 -\frac{9sD}{4(5-2s(\lambda+\lambda^{-1}))}.
$$
Require the denominator positive. For common shifts any other weight has
unbounded negative infimum. After swapping to $P\ge Q$, replacing
$\lambda>1$ by its reciprocal only improves the expression. Clearing
denominators gives
$$
 H_s=4(5T\lambda-2(P\lambda^2+Q))(5\lambda-2s(\lambda^2+1))-9sD\lambda^2.
$$
For common shifts a universal yes holds exactly when $H_1$
has a root on $[1/2,1]$. For opposite shifts a universal no holds
exactly when $H_{-1}$ has no root on $[0,1]$. Both left endpoint
values are strictly negative. When $D=0$ the common threshold is
$5T\ge4\sqrt{PQ}$ if $P\le4Q$ and $5T\ge P+4Q$ otherwise, by optimizing
the weight on $[1/2,1]$. Opposite shifts pass somewhere exactly when
the unshifted cosine passes.

[The independent code](dual.py) uses rational subdivision and removes
repeated factors before subdivision. Mapping a nonnegative argument onto
each interval and clearing denominators lets coefficients of one sign
exclude roots. Simple roots eventually give a sign change or endpoint
zero. The two checks agreed on [4,288 small integer cases](dual.txt).
Two extra contacts use $P=20250,Q=8100$ and give $\sqrt{B/A}=2/3$.

| Attempt | $T$ | $D$ | Equality shift | Certificate at $D-1,D,D+1$ |
|---|---:|---:|---|---|
| Yes | 10476 | 320 | $-5d/4$ | true, true, false |
| No | 7236 | 62720 | $5d/56$ | true, false, false |

## Cases requiring all four orientations

Take $q=(1,2,1)$ with one query coordinate at each depth $0,1,2$.
Add a private visible unit tag per row, orthogonal to the query.
All candidates have the same first coordinate and zero last coordinate.
The middle entry depends on membership in $F$. Ties give the first 16
IDs at depth zero. The [checks](check.txt) realize four different optima.

| First | Middle inside / outside | Hits | Upper yes | Upper no | Lower yes | Lower no |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 / −1 | 15 | 81 | 128 | 128 | 128 |
| 1 | 4 / −1 | 4 | 128 | 116 | 128 | 128 |
| −1 | 1 / −4 | 15 | 128 | 128 | 113 | 128 |
| −1 | 1 / −4 | 4 | 128 | 128 | 128 | 116 |

For example the first row costs $16\cdot2+48=80$ to determine the set.
The proxy-only row costs one more. The middle entries of the centered
vectors are $20(|S\cap F|-4)$ and 240. With 15 hits they agree closely
enough even under every common shift, as $D=0$. At four hits their dot
including the tags is zero. An opposite shift cannot raise it. The second
case needs all 36 common outsiders completed to exclude a passing direction.

## What the saved charges establish

I reran the [planned analysis](../../plans/ordered-direction.md) and
reproduced controls, prices and counts byte for byte. [The verifier](check.py)
uses the existing packed Gram reader and full reference cut keys. It
independently calculates every required depth, both sides, the forced
purchases, the common depth floor, opposite price bounds and restart
charges. All 7,374 upper certificate decisions agree. Every 17th score
is positive, so both lower attempts reach full depth on these data.
The source replay executes the two upper attempts. The independent
calculation also evaluates the two lower prices.

The simulator prepares complete matrices and cached sums. The search
uses row dots and lengths only through purchased depths. The prefix
moments are accessed only where every row has been paid, and the hidden
quadratic form uses only complete rows with nonzero coefficients. For
the self-check, the largest observed outsider lower key cannot exceed the
true best outsider. Replacing the latter by this bound and adding the
forced winner costs gives a valid lower bound on the other side. When
a wrong attempt finishes every row its own observations also permit
reconstruction of the matching procedure.

Of the 88 extra visits, 23 completed proxy-only rows and 65 advanced common
outsiders. On the 104 first requests, 100 passed and 65 selections were
exact. Direct scoring costs 47,616 visits. Restarting from the top at each
new depth costs 121,844 for upper yes. All policies additionally owe 744
query block visits, forwards and readouts including 6,656 candidates.
The 15 subsets overlap. These are retrospective counts with retained
coordinates or sufficient sums. Arithmetic, tape storage, any additional
forwards on restart and production of an actual centered update require
separate accounting. I performed no model runs or timing.

This sharpens the ordered refinement in
[T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md).
It addresses the direction diagnostic in the
[LESSER framing](../../papers/selection.md) for a fixed proxy after
exact membership is known. [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
also asks about direction with ambiguous membership. The 16th score
depends on the panel, leaving [T's fixed cutoff](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
separate. Additional structural constraints on gradients can invalidate
the adversarial lower bound. A follow-up is whether the direction verdict
alone can be certified while several full sets remain possible.

## Reproduce

Run from the checkout root with Python 3.11 and assertions. I used 3.11.15.
The [input list](inputs.sha256) pins both revisions and their dependencies.

```sh
r=artifacts/tc-followup/reviews/direction-cost
(cd "$r" && shasum -a 256 -c SHA256SUMS)
bash "$r/commands.sh"
```
