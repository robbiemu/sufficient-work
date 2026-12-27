# Does a 90% suffix change the best angle code?

**Supported for a single selected field.** This independent internal AI review
by OpenAI Codex checked the [claim](../../capped-queries/README.md) at the
[pinned revisions](inputs.sha256). For eight labels the minimax lost robust
margin lies strictly between 0.136987108795 and 0.136987108796. The uniform
code loses up to 0.193699072. On the first queries the smaller bound cost
152 additional full evaluations.

## Collision proof

A positive robust margin fixes the decision for every hidden direction
at that angle. Any opposite decision in its cell must occur at another
angle. For the converse, fix nonzero visible data and a hidden unit ray
before labeling. For two angles $x<y$ sharing a label, align the hidden
query with the ray in a $U$ case and against it in an $L$ case.
One extra visible direction fills the unit norm. This realizes both scores
on the prescribed rows even in hidden dimension one.

I get the three terms of $G$ by fixing $b$. On $U_y=t$ the slope of
$U_x$ in $b$ is $-\sin(y-x)/\cos y$. Along $a=-\sqrt{1-b^2}$,
$U_x$ increases. Thus the best $b$ for $A$ is the smaller
of the cap and $t\sin y+c\cos y$. On $L_y=t$ the slope of $L_x$ reverses,
and on the positive semicircle $L_x$ decreases. For $y>\beta$ the point
$(1,0)$ already rejects at $y$. For $C$ the slope of $U_y$ on $U_x=t$
is $\sin(y-x)/\cos x$, so the smallest feasible $b$ works. Passing
robustly at $y$ forces $a>0$ and $L_x\ge L_y$. This exhausts both orders.

To get strict witnesses, mix $(a,b)$ slightly toward $(1/3,3/10)$ when
a pass is needed at the contact. Its $U$ is at least $3/10$ everywhere.
For rejection mix toward $(0,1/10)$. Both points lie strictly inside
the disk and cap. Any positive margin survives a sufficiently small mix.

For $A$ the capped contact has $da/dy=(t\sin y-\gamma)/\cos^2 y<0$.
The other branch increases with the separation. For $B$ the optimizer has
$a\ge0$, so raising $y$ relaxes its constraint. For $C$ the expressions
agree at $\beta$. All three positive parts decrease weakly with $x$ and
increase weakly with $y$. They have continuous limits at $\pi/2$ and
vanish on the diagonal. Thus a label pays its closed hull cost by limits.
Finitely many hulls cover the closure. Greedy extensions dominate each
successive endpoint of any covering chain by monotonicity. Half-open
intervals attain the resulting minimum by the exact extremum rule.
The lower bound permits direction-dependent and disconnected labels.

For a first qualifying suffix, put the visible construction in two axes
of the newly included block. Earlier prefixes then have zero query energy.
If necessary, tilt the visible row slightly into the earlier prefix before
labeling. Strict witnesses permit small adjustments with fixed visible
query norm. This is a worst case over visible rows. Using multiple depth
records or earlier answers changes the observation model.

## Independent checks

* [Disk optimization](bounds.py) intersects the circle, two horizontal
  boundaries and one score line in pairs. A linear objective's free
  maximizing direction has nonpositive hidden component. Any feasible
  circular maximum therefore occurs at a listed boundary. Exact signs
  in quadratic fields verified all [95 upper and 2,266 lower tests](bounds.txt)
  without the proposed formulas or floating search. The original outward
  root bounds also have the correct direction in each active branch.
* [Row replay](rows.py) rebuilt the first qualifying depths, full truth,
  zero-bit and uniform masks from the archived dyadic entries. Squaring
  after checking signs gives a quadratic in $\cos^2 z$ at each endpoint.
  The replay compares its exact sign even at the uniform nested radicals.
  For positive visible dot $a$ and squared visible length $d$, the
  stationary point has $\cos^2 z=a^2/(a^2+dv)$ with hidden query energy
  $v$. All 99,840 new answers matched the tested decoder and every
  cohort total [reproduced](rows.txt).
* If the first interior cosine is $c_1$, take $b=0$ and $a=1/(4c_1)$.
  The first cell passes everywhere and the next rejects throughout.
  Equality belongs to the right cell. The census stops on the first
  cell as documented. Production needs exact contact handling or charged
  fallback. With visible dot 10, visible squared length 1, hidden query
  energy 4 and total energy 1,648, both first-cell endpoints reject at
  their upper scores while an interior maximum passes.

For [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
the rule saves 5,647 of 6,656 first-query full rows given the fields.
Both decisions have strict witnesses on each purchased row. This establishes
necessity under independent completions. Charge three bits per retained
depth per row, a common 376-bit boundary table plus identifiers, partial
work and acquisition. Direct first acquisition across the 15 requests
gives 26,191 full rows and 465,974 restart or 407,292 continuation visits.
These are logical costs on stored summaries. I did not verify derivatives
of the underlying networks, train a model or measure execution speed.

I also checked the separate [key-line correction](../../cutoff/README.md#acquisition-and-reuse)
against the [first table](../../cutoff-first/README.md#acquisition-and-reuse).
Deferred acquisition gives $276480+6(3397)+12(6332)=372846$ restart
visits. The earlier 360,750 is the supplied-field total. Only that entry
changed.

## Reproduce

Run at the repository root with Python 3.11.15 and assertions enabled.
The nested manifest pins the underlying panels. The optional floating
proposal also reproduced the pinned knots locally.

~~~sh
set -eo pipefail
a=artifacts/tc-followup/capped-queries
r=artifacts/tc-followup/reviews/cap-code
shasum -a 256 -c --quiet "$r/inputs.sha256"
shasum -a 256 -c --quiet "$a/inputs.sha256"
(cd "$a" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$a/check.py" | cmp - "$a/certificate.txt"
python3.11 -B "$a/test.py" | cmp - "$a/counts.txt"
python3.11 -B "$r/bounds.py" | cmp - "$r/bounds.txt"
python3.11 -B "$r/rows.py" | cmp - "$r/rows.txt"
~~~
