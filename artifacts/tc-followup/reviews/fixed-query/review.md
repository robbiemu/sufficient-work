# Exact membership at a fixed query

**Supported.** This internal Codex review checks the [proof](../../query-price/README.md)
at [manifest](../../query-price/SHA256SUMS) SHA-256
`db77bfee4d25c985aff0fa1b5e82e224583769c5aa36f7d1cf49165809a986eb`.
It addresses membership in [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
with independent real completions, positive readout lengths, exact ordered
continuation and common prices. Update direction, runtime and the competitive
ratio with positive cost after the last query signal remain open here.

## The third price

For a hidden query of zero, varying the hidden length gives exactly the
stated intervals. A zero dot fixes the score, so two such rows follow ID
priority. For example at query $(1,1,0)$ and top one, rows $(1,-1,u)$
and $(-1,1,v)$ always elect row 0 after one purchase each. At prices
$(0,1,4)$ the menu is $5,5,2$. Changing a zero dot to a positive dot
makes the lower end open at zero, even for a worse ID.

With an unfinished row on each side, any row short of $j$ can choose
the wrong sign and the opposite unfinished row can get closer to zero.
These two changes preserve every observed reply. Once all reach $j$,
an unfinished winner can still lose to a positive outsider. Negation
gives the other necessary sign. At a straddling cut the signs and the
zero IDs suffice. Finishing a whole side requires exactly
the opposite separating prefixes by the [tagged comparison](../../exact-set/README.md).
Free blocks can tie these prices.

## Fixed-query lower bounds

Before the first signal every row can approach both extreme scores.
No actual row attains either when the readout is orthogonal to the
query. Thus the common prefix is compulsory and can be moved first.
For $j=L$ and positive remaining cost the first signal strictly precedes
the last. Adding a small readout preserves the strict gap between the full
positive score and the remaining query norm by continuity. A final-block
zero defect therefore keeps the base head and forces the opposite group.

Fix the coins. A reader that first finishes one group on the base has
the identical path through any defect in that group, up to its reveal.
The last such reveal forces all 64, giving deterministic excess at least
16 in remaining-row units and ratio at least $(64+\lambda)/(48+\lambda)$.
Upper search matches both guarantees since the other certificate costs
at least 48 before the common charge.
For a small-first path, summing excess over the 16 small defects gives
at least $1+\cdots+16=136$. A large-first path incurs at least 32 on
the base. Give the base weight 136 and each small defect weight 32.
Every path has weighted excess at least $136\cdot32$. Averaging over
coins and dividing by total weight or by weighted optimum yields
$544/81$ or $r$, respectively. This uses fixed inputs. Free final reveals
still require payment for their preceding blocks.

## Attainment

I checked the [label argument](../../exact-set-random/sampling.md)
and the [return rule](../../exact-set-random/all-sizes.md). A missing
reference step fixes one active row at equal depth, forcing equality
of the active sets by closure and the least lower key. The nested missing
voluntary purchases track one label. A fresh pass includes full rows,
so its pivot is uniform conditional on the history before the pass.
The initial mixture leaves these conditional laws unchanged.

For $x>y$, the [saving comparison](../../exact-set-random/README.md)
forces $z=y$ on the small side. A strict $y<z$ would give $48x\le16y$.
On a threshold hit $h=\lfloor16-y\rfloor\ge8$. The pivot is among
the charged positions of the unswitched bound with probability $h/16$.
Every other winner appears there with probability at least
$(15+14+\cdots+8)/(16\cdot15)=23/60$. Thus the quarter deficit survives.
A large-side switch has $y<x\le16$, so the fresh pass returns by its
pivot and pays at most $(x+u_{\rm pivot})/2$ in conditional expectation.
For $y\ge x$, the total cap gives $e_b\le y$ and $y>32$ precludes return.
The single-switch estimate therefore still gives $e_b\le32$.
The two weighted inequalities combine for every nonnegative common charge.
Rational prices including setup suffice for rejection sampling with fair
bits. A fixed bit limit cannot realize the unique balancing probability
$192/209$ at zero overhead. A completely free bill has zero excess and
no quotient.

## Replay

The source replay matched byte for byte. The [independent checks](audit.py)
use a finite suffix grid on three rows. Its lower bound matched all
16,464 menu prices, including 672 zero ties before varying prices.
For query $(0,1,0,1)$ and rows $\pm(1,1,0,1)$ the decision tree tracks
how many rows on each side reached either of the last two stages.
Until a defect appears all replies follow the base. On discovery the
excess is the amount already paid on that side, since finishing the
opposite side is necessary and sufficient. Minimizing worst excess over
both defect types and weighted excess over the fixed mixture separately
gives 48 and 13,056 at remaining row cost 3 for all three schedules.
The last check minimizes the exact quadratic margins between threshold
and rank knots, including interior minima. All six minima are zero.

Run from the repository root with Python 3.11.15 and assertions enabled.

~~~sh
set -eo pipefail
p=artifacts/tc-followup/query-price
r=artifacts/tc-followup/reviews/fixed-query
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
python3.11 -B "$r/audit.py" | cmp - "$r/audit.txt"
~~~
