# What the one-bit sender can infer

**Supports.** This internal Codex review supports the [bounded separation and
all-budget formulas](../../moments/separation.md) at the [pinned
revisions](inputs.sha256). The review covers the one-bit optimization,
including its use with overload. The infinite moment construction is
outside this check.

## All budgets and installations

Write $E_i=D_i-d_i$. The correct unit sign minimizes each ternary loss
pointwise, so $E_i\ge0$ and $B<d_2$ is infeasible. Sending $R$ with both
private words fixed to one gives $(E_1,E_2)=(C,0)$. On a reversal, switching
to $-R$ trades $4T$ of second excess for $4Z$ of first gain. Taking a
constant fraction gives $E_1=C(1-b/Q)_+$, optimal once $b\ge Q$.

For $0\le b<Q$ the following exhausts the allocations.

* A singleton shared book or zero fixed private word leaves a constant
  product. Its excess is at least $H_i$ by the fair sign. This either
  excludes feasibility or cannot improve on sending $R$.
* With a two-word shared book missing one sign, each target lacks its
  desired sign on half the draws conditional on $Z,S$. Hence $E_i\ge H_i/2$.
  Feasibility requires $b\ge Q/2$, where the constant fraction already
  gives $E_1\le C/2\le H_1/2$.
* With both shared signs and opposite private signs, agreements alone
  cost at least $4\mathbb E[Z\mathbf1_{S=1}]=4\mu-C$ in summed excess
  since $T\ge Z$. Thus $E_1\ge4\mu-C-b\ge C$.
* Equal nonzero private signs leave only the reversal trade. Condition
  on $Z,S=-1$ to average over $R$ and coins. At a threshold $\lambda$
  for $Z/T$, the maximizing rule takes every ratio above $\lambda$ and
  splits ties to spend $b$. Relative to any feasible competitor, its
  gain difference minus $\lambda$ times its spending difference is
  nonnegative pointwise under the spending measure. This proves (2)
  including atoms and continuous laws. Take no switches at $b=0$.

For separate senders, $X$ supplies $R,Z$, hence $T(Z)$ and the reversal
in law B. In A, a singleton shared book hides $R$ from the first private sender,
giving $E_1\ge H_1$. Otherwise the first prediction uses just $X$ and
independent coins. The conditional mean $3X/4$ has magnitude at least
$9/16$, so $R$ is optimal even without the second constraint. Freezing
source-independent shared coins preserves these lower bounds.

## Bounded check and boundary

The parity difference annihilates each power below $m$ by finite
differences. For the angle construction, averaging over $m$ equally
spaced shifts preserves the reversal indicator and removes frequencies
$1$ through $m-1$. Its value is determined by $\cos\Theta=8Z-7$.
In both constructions the mixed monomials reduce to powers of $R,S,Z$,
with $Z$ exponent at most their degree. The variances of $Z$ are
$1/(64m)$ and $1/128$ respectively, giving the stated floors.

At $m=3$ the four magnitudes have masses $(7,3,21,1)/32$.
B reverses on the second and fourth. Thus $Q=C=7/16$ and $d_i=1/48$.
At budget $1/2$, separate B sends $RS$ from $X$ alone, attaining
$1/48$ against A's $11/24$. The common summary forces worst absolute
error at least $7/32$ by the triangle inequality. At the second floor
the gap vanishes. For these bounded laws the joint prices agree at every
feasible budget.

Requiring each field to use its nearest word also removes this gap.
Above magnitude $1/2$ every ternary subbook lookup depends only on sign.
A varying shared word then sees just $R$, so averaging over $Z,S$
gives the same losses in A and B by first-moment matching and the
common second moment. A varying private book still costs at least
$H_1$ in first excess. Both laws therefore keep $d_1+C$ at every
feasible budget. This distinguishes the mechanism from the
[earlier separation at the floor](../../../tc-overnight/shared/theory/one-bit-moments.md).

## Independent controls

The [check](check.py) minimizes each supporting weighted sum by observation
class for all 108 installations. The two axis bounds and one normal per
segment certify the entire proposed curve. Explicit policies verify its
vertices using a single installation, so coins interpolate each segment.
The [transcript](check.txt) includes finite overload and equality cases
for (1). The supplied script's lower hull also works since there is at
most one varying index and dominated points remain dominated under
addition. Its transcript matched exactly.

Run from the root with Python 3.11.15 and the standard library.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/onebit-books
m=artifacts/tc-followup/moments
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$m/separation.py" | cmp - "$m/separation.txt"
~~~

This gives partial evidence for [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
under exact observations, fixed public books and unrestricted measurable
index rules. At most four trits and the split are installed in advance,
with one transmitted bit per draw. The result leaves
general vector books, clipping and charged transforms open. How does the
gap change under a fixed precision limit on the encoder observation?
