# How much robust margin can an angle word lose?

**Supported under the stated observation model.** This internal Codex review
checks the [theorem](../../angle-bits/theorem.md), [encoder](../../angle-bits/encoder.py)
and [cutoff verifier](../../cutoff/intervals.py) at the revisions in
[inputs.sha256](inputs.sha256). I found no counterexample to the exact
minimax formula. The verifier deliberately stops on some valid boundary
inputs. The [small checks](check.py) preserve those cases.

I read “nonempty real hidden space” as dimension at least one. A hidden
space consisting only of zero would make the visible row complete and
the loss zero. The theorem assumes a nonzero visible row, an orthogonal
split, arbitrary unit queries, a positive finite alphabet, deterministic
coding before the query and sound decisions. It allows the encoder to see
the entire candidate. The tested score compares the full cosine strictly
to the cutoff. Equality is a rejection.

## Sharpness and hidden directions

At a known angle the two extrema follow by taking the hidden vector
parallel or antiparallel to the hidden query. Either choice works when
that query component vanishes. In one hidden dimension the score set
can consist of two isolated points. The decision needs just its extrema
and whether the lower one belongs to the set. For instance with
$h=1$, $q=(1,1)/\sqrt2$ and $|u|=1$, the scores are zero and one.
At cutoff zero the positive example has realized margin one and robust
margin zero. Even an exact length leaves the decision ambiguous.

Write $t=|\tau|$, $\beta=\arccos t$ and $\Delta=\pi/(2m)$.
If a cell contains an opposite decision, keep that witness's hidden
direction and change only its angle to the actual angle. The arc length
is $s<\Delta$. For a true row with positive robust margin, every
direction there has the same decision and is at least that margin from
the cutoff. Its angle to the query changes by at most $s$. Negating
both scores for a negative cutoff reverses the side containing equality.
Allowing contact on either side gives the valid bound
$$
\max\{t-\cos(\beta+s),\ \cos((\beta-s)_+)-t\}.
$$
The first term dominates by $2t(1-\cos s)$ for $s\le\beta$.
Beyond $\beta$ the second term is constant and the first increases.
Here $\beta+\Delta\le\pi$. Thus even a margin equal to
$R_m=t-\cos(\beta+\Delta)$ is safe with the exact half-open cells.
The loss is a supremum.

For the converse hold the visible vector and one hidden unit ray fixed.
Color $m+1$ equally spaced angles from zero through $\pi/2-\epsilon$
with the messages. A repeated color gives separation
$s\ge\Delta-\epsilon/m$, regardless of any use of hidden signs.
Choose the query on this same plane at angle $\theta_2+\beta-\eta$,
where $0<\eta<\min(s,\beta)$. Its hidden coefficient is positive,
so both scores on that ray maximize over orientations. The later score
is $\cos(\beta-\eta)>t$. Even the earlier maximum is
$\cos(\beta+s-\eta)<t$. Negating this query gives the negative
cutoff witness with both inequalities strict. The two limits prove the
claimed lower bound without assuming a measurable or connected cell.

The same partition works for each cutoff, including cutoffs unknown at
encoding. At $m=8$ and $\tau=1/4$ the bound is about $0.193699$.
As a check, maximizing $R_m$ over $t$ gives the norm of
$(1-\cos\Delta,\sin\Delta)$, or $2\sin(\Delta/2)$. This agrees
with the endpoint variant. Transporting a fixed hidden direction bounds
each endpoint change by the chord length. For two colliding angles use
the unit query parallel to the later normalized candidate minus the
earlier one. Its hidden component points along the fixed ray. It realizes
both upper endpoints and their chord difference. Negation handles lower
endpoints.

## Panels and the question's criterion

With $M$ panel messages and $m=\lfloor M^{1/n}\rfloor$, a collision
among $(m+1)^n$ panels leaves at least one separated coordinate. Its
witness is one common query for both entire panels. A product code
needs only $m^n$ messages. This proves the pre-probe claim for the worst
individual margin. For a limit on extending it, encode two rows by the
XOR of their one-bit cells. In the example above with cutoff zero, XOR
zero permits both angles zero or both $\pi/4$ with negative hidden
signs. Both decisions are initially ambiguous. A probe finding the first
angle zero puts the second in the first cell, where every score is positive.

For a separate angle word per row, accept if the infimum exceeds the
cutoff or equals it without attainment. Reject if the supremum is at
most the cutoff. In every other case there is a rejecting completion
and a strictly passing completion. Varying one unprobed row preserves
every other reply by the independence assumption. Consequently with
$A$ ambiguous rows, exactly $A$ full probes suffice and are necessary
for that information. If several cutoffs are requested together for the
same query, buy the union of their ambiguous rows.

This gives a conditional answer to [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
It saves $n-A$ full evaluations under the model. The zero-bit rule needs
no setup. Extracting nontrivial words from a full pass costs that pass.
The visible block, query, storage and comparisons also require work.
The [90% projection rule](../../cutoff/bank.py)
can restrict the normalized hidden query norm to at most $\sqrt{0.1}$.
The upper bound still applies there. The lower witness can violate that
restriction. Access to multiple suffix words, earlier replies or a known
query bank can also change the optimum. Whether the energy restriction
allows a better code remains open here. I did not replay panel counts,
validate archived inputs or measure runtime or training outcomes.

## Arithmetic and reproducible controls

The integer grid encloses cosines by reflection and half angles.
$Q=2^{192}$ is even, so the division by two inside each square root is
exact. Reversing the grid encloses the sines. Encoding compares
$d/(d+r)$ with squared boundaries for visible and hidden squared
lengths $d,r$. Equal lengths go right at an internal $\pi/4$ boundary.
The cap rounds $d\tan^2\theta$ up at the right boundary, with an
unbounded tail.

For visible dot $a$ and hidden query energy $V$, the derivative of
$(a/\sqrt d)\cos\theta+\sqrt V\sin\theta$ is nonnegative
throughout for $a\le0$. For $a>0$ its sign is the sign of
$Vd\cos^2\theta-a^2\sin^2\theta$. The outer computation can
use the global peak in doubt. The inner computation uses it only with
a proof of containment. Otherwise endpoint limits suffice. Signed
rounding chooses the cosine bound according to the rounded coefficient's
sign. At fixed length the numerator is $a+\sqrt{Vr}$ with positive
denominator $\sqrt{d+r}$. Applying the bounds again with $-a$ and
negating brackets the infimum. The map $x\mapsto16x|x|$ is increasing
on both signs and gives the quarter-cutoff comparison in Gram ticks.
In the [direction pilot](../../gate/safety.md), a remaining unbounded
switched row prevents release. Unbounded common rows cancel in the
difference. With only finite caps the inherited refinement uses zero as
the common lower bound and requires the projected winners bought first.

The [census](../../cutoff/run.py) insists on two **strict** witnesses
before counting a numerical overlap as proven necessary. With
$(a,d,V,\|q\|^2)=(Q,Q,Q,2Q)$ and first one-bit cell, the lower limit
zero is unattained. The exact rule accepts at zero. With exact $r=Q$
a rejecting equality really is possible. Both calls stop at the census
assertion. Also, encoding $d=Q,r=Q+1$ with one bit raises an arithmetic
error. In deployment unresolved cases need a finer comparison or full
fallback, with any extra probes counted separately.

The [checks](check.txt) compare grid points by repeated double angles,
independently of the half-angle code. Squaring signed endpoint comparisons
after resolving signs reduces them to quadratics in $\cos^2\theta$.
All 134 grid points, 127 bins and 7,254 returned decisions agreed.
There were 41 deliberately stopped iterators among 1,834 synthetic row
cases. Two synthetic projections exercise masks and two pilot paths
exercise the tail logic.

For an exact finite challenge use normalized rays $(1,0),(4/5,3/5)$
and $(7/25,24/25)$ and their hidden reflections. Each can have the
same visible row by rescaling. For each pair the check maximizes lost
robust margin over a finite rational query set with opposite decisions.
A code's loss is the largest such value among its colliding pairs.
All 32 binary encoders were tried. At cutoff $-3/5$ the optimum was
$3/5$. For two rows on a fixed positive hidden ray the checks tried all
81 three-message codes for two angles per row and all 262,144 four-message
codes for three angles per row. Their optima were $6/5$ and $3/5$
respectively.
These finite tests exercise the collision argument. The continuum
constant follows from the limiting proof above.

## Reproduce

From the repository root with Python 3.11.15, standard library and
assertions enabled, run

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/angle-theorem
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
