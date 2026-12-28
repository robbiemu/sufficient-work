# Seven universal rows and an almost regular remainder

Suppose seven IDs disagree with every other ID, and deleting them leaves
maximum disagreement degree at most three. On a bad order the uniform
32-of-64 pilot then satisfies
$$
 \Pr(X\le57)\le448317/8997500<0.04983.
$$
This population class gives a different test case from the
[twelve-row](pilot-global.md) and [nine-row](pilot-residual.md) deletion
conditions. The pilot itself only counts the sampled disagreements.

The seven universal rows touch 420 pairs. Bad orders have at least 505
disagreements, so at least 85 remain on the 57 ordinary rows. The degree
cap forces exactly 85. One ordinary row has ordinary degree two and
the other 56 have degree three. Call the unique degree-two row special.

Charge all samples with no universal rows. Two or more universal rows
already contribute at least 61 sampled disagreements. Exactly one
contributes 31, and the 31 sampled ordinary rows form a uniform subset.
Write $s$ for its number of ordinary edges and $l$ for whether it contains
the special row. It suffices to show that $s\ge27$ occurs often enough.
Charging all samples with at most one universal row would give a risk
above 5%.

## A stationary swap

Delete a uniformly chosen sampled ordinary ID and add a uniformly
chosen ID from the 26 originally outside the sample. Each move is as
likely as its reverse. Thus under the uniform law, every function
$f(l,s)$ has the same expectation before and after. We use this even
though the transition probabilities can depend on the entire graph
and selected set.

For a table $v(0),\ldots,v(h)$ write $L(v,b,n)$ for the floor of the
smallest possible mean of $v$ under any distribution on these indices
with mean index $b/n$. Compute it by trying every single index and
every pair bracketing the mean, interpolating linearly. Three or more
positive probabilities can be perturbed in a nonzero direction
preserving mass and mean. Move in the direction that does not increase
the objective until one probability vanishes. This justifies the
two-point computation. In particular $L$ lower-bounds the average for
any list of $n$ indices summing to $b$.

For a fixed sample, the sum of inside degrees is $2s$ and the number
of crossing edges is $93-l-2s$. If the deleted row has inside degree
$x$ and total ordinary degree $d$, then $d-x$ crossing edges disappear.
The possible added rows have degrees $y$ into the thirty retained rows
summing to $93-l-2s-d+x$. The new count is $s-x+y$.

For example, take $l=1,s=25$ and delete a degree-three row with two
inside neighbors. The crossing count drops from 42 to 41. All 26
possible added rows have degree three, so the mean next value of $f$
is at least $L((f(1,23+y))_{y=0}^3,41,26)$.

The [integer replay](pilot_swap.py) implements the following lower
bound on the conditional mean after a swap. Every division is rounded
down. The table has two rows and 47 columns since $2s\le93$.

* When $l=1$, let $K(x)$ be the lower average over the 26 added rows
  for a deletion of total degree three and inside degree $x$. Use $L$
  on $f(1,s-x+y)$ for $0\le y\le3$ with total index $92-2s-3+x$.
  Let $D(x)$ use $f(0,s-x+y)$ and total $92-2s-2+x$ for deleting
  the special row. If that row's inside degree is $x$, the average
  after the deletion choice is bounded below by
  $(D(x)+30 L(K,2s-x,30))/31$. Minimize over $x=0,1,2$.
* When $l=0$, all deletions have degree three. For each inside degree
  $x$, try each possible added special degree $y=0,1,2$. One choice
  contributes $f(1,s-x+y)$. Bound the other 25 choices by applying
  $L$ to $f(0,s-x+z)$ for $0\le z\le3$ with total index
  $93-2s-3+x-y$. Average the 26 choices and minimize over $y$ to
  get $G(x)$. The final lower bound is $L(G,2s,31)$.

The replay allows impossible cases in minima and clips out-of-range
indices to the nearest endpoint. Every feasible case has its true
indices and totals. Extra cases in a minimum can only weaken the bound.

## Certificate and example

Let $Tf$ be the lower bound just computed plus
$10^6\mathbf1_{s\ge27}$. Starting at the zero table apply $T$ eighty
times to get $f$. The replay verifies $Tf-f\ge48650$ on all 94 states.
By stationarity and the direction of the bound,
$$
 48650\le\mathbb E(Tf-f)\le10^6\Pr(s\ge27).
$$
Consequently the full pass probability is at most
$$
 \frac{\binom{57}{32}+7\binom{57}{31}(1-48650/10^6)}{\binom{64}{32}}.
$$
The finite inequality is sufficient regardless of convergence of the
iteration.

For a strict permutation take the initial order $0,\ldots,63$. Start
the other order with $63,\ldots,57$. Reverse each successive block of
four among $0,\ldots,51$, then append $55,56,53,52,54$. The 85 ordinary
edges consist of 13 four-cliques and seven edges on the last five IDs.
Every nine deletions leave at least 79 edges. If all seven universal
rows are deleted, at most six ordinary edges can be deleted additionally.
If any universal row remains, deleting up to nine ordinary rows leaves
at least 58 ordinary edges plus the remaining universal row's edges.
Similarly twelve deletions still leave at least 49 ordinary edges.
The [projection](pilot-projection.md) has $V=280399/16$ and
$H=-199654$ in this example.

Run `python3.11 -B pilot_swap.py` here and compare with
[the transcript](pilot_swap.txt). The calculation uses no observed
model outcomes. The ordinary degree cap is essential to this argument,
which relies on having only one exceptional degree. Extending the
swap calculation to more general degree profiles remains open.
