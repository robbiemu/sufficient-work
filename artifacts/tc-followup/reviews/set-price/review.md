# What a set decoder has to buy

**Supported for independent row completions.** This internal Codex review checks the
[pointwise price](../../set-price/README.md) at SHA-256
727e49acd4d14b9ff317e4a157396ecff4beb6b1173a98847f9e2d8c0edc0120
and [checker](../../set-price/check.py) at
c04fdfda2412674a53bdb0561d3341c2d4dcfc60c8399b6716f131e9219d9440
against the [plan](../../plans/set-price.md). I checked the arguments and
small exact cases. The saved-panel counts and underlying Gram data are
outside this review. The numerical routine needs a resolvable cut.

## What a transcript certifies

Fix a real panel, $0<k<n$, and finite nonnegative row costs. In the
[oracle](../../gate/safety.md), each unbought row may still take any
permitted hidden vector, irrespective of the full vectors already bought.
The common query is fixed. Thus every choice of individual scores can be
realized together. This assumption concerns feasible alternatives to the
observations. It requires no statistical independence in training.

For distinct IDs the upper endpoint of $j$ beats the lower endpoint of $i$
exactly when some admissible pair puts $j$ first. A strict numerical gap
allows choices within less than half that gap of the extremes. For equal
numbers an open upper end ranks below every actual tie and an open lower
end above every actual tie. Only two attained endpoints admit reversal
by ID. This handles disconnected score sets as well.

Any changed top set reverses at least one original winner and outsider.
If one row alone can do it, that singleton is mandatory. Otherwise both
rows must change and can do so exactly on the stated edges. Consequently
the minimal adverse supports are precisely the singletons and the edges
after deleting their incident vertices. A transcript forces the set
exactly when it intersects them all. Adaptivity preserves the lower bound
since a missed support gives the same transcript on a fixed alternative.
For zero error with coins take a finite union over one alternative per
support, together with the error event at the reference.

On a sufficient transcript take the smallest final winner lower key.
It is one of the listed thresholds. All original lower keys below it
among winners and upper keys reaching it among losers must have been
bought. Buying just these rows suffices if the actual keys clear that
threshold. Minimizing gives the exact price $C$. A policy can install
the chosen IDs for one reference and check separation after purchase,
finishing in full when needed. Different references can favor different
first purchases.

## Real costs and binary approval

The greedy transfers work directly for arbitrary nonnegative real prices.
Remove paid singletons. In the residual graph start from every winner with
unused capacity. Follow every compatible edge to outsiders and every
positive transfer back to its winner. All reached outsiders are saturated.
This holds at the first step since a winner with capacity left exhausted
all its neighbors. When a transfer to reached outsider $j$ leads back to
winner $i$, compatible outsiders earlier than $j$ in upper order were
already exhausted before that transfer. Later outsiders were reached
along with $j$ since they also beat the lower key that reached $j$.
This proves the assertion by induction.

Unreached winners and reached outsiders cover every edge. They are all
saturated and every positive transfer touches exactly one of them.
Thus the transferred amount equals a cover cost. Adding the singletons
gives packed charge $C$, including when some prices vanish.

For a designated set correct at the reference, fix a wrong panel for
each packed support. On seeds missing it after fallback the reference
must have been approved. The same seeds approve that wrong panel.
Each missed-support probability is at most $\alpha$ under the
[per-panel contract](../../omission/theorem.md). Expected covered charge
is therefore at least $(1-\alpha)C$ and fits inside expected payments.
Blind approval with mass $\alpha$ and the installed certificate otherwise
attain equality. The cap applies on each fixed failing input, before
conditioning on whether approval occurred.

For example take $k=1$, query $(1\mid1)$ and two rows $(1\mid\pm1)$
with fixed hidden lengths one and ID 1 first on ties. The possible keys
are $0,\sqrt2$. At realized signs $(+,-)$ either single purchase certifies
ID 1. The unique minimal adverse support is the pair. With unit prices
$C=1$ and the simultaneous pair rule pays two. A public promise that the
first sign is at least the second preserves this reference and both
individual score sets, yet makes ID 1 certain at cost zero.

Return to independent completions. For a decoder allowed to guess the
identity, guess either ID uniformly
with probability $2\alpha$ for $\alpha\le1/2$ and otherwise test row 1
first, finishing if ambiguous. Error is at most $\alpha$ on every input
and cost at $(+,-)$ is $1-2\alpha$. This explains why the binary price
requires the fixed designation.

## Why the pair policy works with a strict box certificate

The argument extends to nested boxes even if paid intervals have width.
Use the weakest tentative winner $i$ by lower key and strongest remaining
outsider $j$ by upper key. Suppose $L_i\le U_j$. Add all prior probes to
any strictly separating certificate. If it avoids the unbought members
of the pair, their current endpoints stay unchanged.

* With $i$ alone selected, $L_i\le U_j$ contradicts separation.
* With $j$ alone selected, $L_j\le L_i\le U_i$ does the same.
* With neither selected, another row outside the tentative list wins.
  Its final lower key is at most its current upper key, at most $U_j$.
* With both selected, another member of the tentative list loses.
  Its final upper key is at least its current lower key, at least $L_i$.

Hence each unbought group intersects every such certificate. Unit groups
are disjoint. For unequal costs buy free rows first and increase the
group charge until a row reaches its price. Buy all newly tight rows.
The total charge fits inside any certificate since row loads stay within
prices. Payments are at most twice the charge since each group has size
at most two. Exact keys always admit a separating certificate. With
rounded keys this bound is relative to the cheapest strict box certificate.

## Numerical scope

Let $a$ be the visible dot, $b$ the hidden query length and $d$ the
squared visible row length. At fixed hidden radius $r$ the upper key is
$(a+br)/\sqrt{d+r^2}$. The derivative
has sign $bd-ar$, giving the interior maximum or limiting supremum used by
the [implementation](../../gate/rule.py). The checker floors the radical
in the numerator then floors the signed quotient for its inner estimate.
Ceilings give an outer estimate. Negating the visible dot and reversing
sign gives the opposite endpoint. The outer boxes contain the paid
intervals. Strict inner comparisons permit genuine adverse changes even
for unattained extrema. In a packed pair both rows can actually change.
If a winner already attained its infimum, its paid ceiling would be at
most the inner lower tick. A larger inner upper tick would have forced
the outsider as a singleton. The symmetric argument applies to an outsider
at its supremum. Equality between the inner pack and outer cover
therefore transfers the factor two to the exact price. The code uses
only public endpoints and already purchased replies in its adaptive path.
Its [reference order](../../scales/panels.py) assumes distinct scores.

For a boundary in tick units take $q=(8\mid1)$ and fixed hidden lengths.
Use 15 rows $(h\mid1)$ for $10\le h\le24$, then $(1\mid\sigma)$ and
$(1\mid-2\sigma)$, then 47 rows $(-h\mid1)$ for $10\le h\le56$.
The first cut row always beats the second since $7/\sqrt2>10/\sqrt5$.
The true price is zero. Rounded endpoints are 4 and 5. For $\sigma=1$
the paired routine buys both and succeeds. For $\sigma=-1$ the paid
intervals still overlap and the routine stops at its assertion that an
unbought member exists. Both panels have distinct actual scores.
The source replay checks for a matching price and successful paths.
New data could require finer bounds or exact comparisons.

## Scope and replay

This prices the membership question in [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
under the supplied observations. The [LESSER framing](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
also concerns ranking and direction. Membership alone leaves the
[centered direction](../panel-limit/review.md#fixed-lengths-and-the-limits-of-axial-changes)
undetermined. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks for individual decisions at a fixed cutoff. Here the cutoff depends
on the panel. The price counts distinct full candidates after fallback.
Acquiring lengths, validating a cap, scoring the query and forming an
update cost extra. A useful next check is whether acquiring length bounds
selectively preserves the advantage over direct decoding.

The [check](check.py) exhausts 6,561 four-row panels and 130,321 legal
representative draws across nine row specifications. It compares every
probe subset at 19,683 cuts with the minimal adverse supports and
thresholds, and tests 59,049 adaptive paths. Every 53rd cut starting at
the first is padded to 64 rows for 1,116 source cover and packing checks
at rational prices. Four equiprobable seeds give binary minimum costs
$3,9/4,3/2,3/4,0$ at risks $0,1/4,1/2,3/4,1$ on a singleton plus pair.
The check also tests 5,000 radical enclosures and reproduces the two
rounding boundaries above. Use Python 3.11.15 with assertions from the
repository root.

~~~sh
set -e
d=artifacts/tc-followup/reviews/set-price
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py"
~~~
