# Correcting a short list of bad projections without finding every erroneous row

A row that spoils a proposed sign mask can buy another binary pivot.
With noisy pivots several such rows might be poorly predicted for the
**same** reason. We find a new row or column from a batch of errors.
When that fails the batch is small enough for one simultaneous correction
of the scored move. Orthogonality bounds its cost through conservation
of the total squared response.

OpenAI Codex developed this argument from [learning on failed
tests](growth.md), the [disjoint bases in the action learner](actions.md),
[quadratic comparisons](../hs-structure/discount.md) and
[clipping](../hs-transcripts/clip.md). The aim is to allow many more
generating bits than a full enumeration of their words could afford.

## Claims

Let $A$ be a raw sign Hadamard of order $n$. We have scalar access
and count one call for a product by $A$ or $A^\top$ on polynomially
bounded integers. Use the [exact-real arithmetic model](../kh-sprint-2026-12-19/h1/scan.md#statement),
including long registers. Calls on the actual table always have short
integer entries. No preprocessed circuit is supplied.

In bits, negative equal to one, suppose some unknown binary matrix
of rank at most $r$ differs from $A$ in at most $b$ entries per row
and column. We are given upper bounds $r,b\ge1$. One may charge two
extra dimensions to absorb arbitrary row and column signs. Take $r$
polylogarithmic in $2n$. In particular $2^r$ need not be polynomial.
The algorithms below use $\widetilde O(m)$ calls and
$\widetilde O(mn)$ additional arithmetic and probes including setup,
for $1\le m\le n$.

* **Polylogarithmic $b$.** Return a [sharp HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
  for arbitrary banks or solve a single [scored request](lift.md#the-request-and-the-shifts)
  with the walk's affine tests and inverse-polylogarithmic $0<\nu\le1$.
  Here the approximation hypothesis on one axis alone suffices.
* **More errors.** Fix $0<\gamma<1/4$ and suppose $mb\le n^{1/4-\gamma}$.
  Take a nonempty set $J$ of $k$ live coordinates. Use unit vectors
  $v_i$ supported there and tests
  $$
            t_{ip}=v_i\odot A[p,:],\qquad
            f_{ip\sigma}=U_i+\sigma c_i t_{ip},\quad \sigma=\pm1 ,
  $$
  with $U_i$ supported there, $0\le c_i\le1$ and
  $\||U_i|+c_i |v_i|\|\le1$. Either orientation may be omitted. Assume
  $$
    \max_i\|v_i\|_\infty\le u=\mathrm{polylog}(2n)/\sqrt n,\qquad
    |\langle t_{ip},t_{jq}\rangle|\le\mu
            \ \ ((i,p)\ne(j,q)),\qquad
    |\langle U_i,t_{jq}\rangle|\le\mu,\qquad
    \mu\le n^{-1/2+\gamma/2}.                                      \tag{1}
  $$
  Supply arbitrary nonnegative weights $w$ of sum one on the $f$
  tests. For $G=\sum_f w_f ff^\top$, $Q=G-\operatorname{diag}G$
  and inverse-polylogarithmic $0<\nu\le1$, return $x$ on $J$ with
  $$
       \|x\|_\infty,\ \max_f |f^\top x|\le1,\qquad
       \|x\|^2\ge k/\mathrm{polylog}(2n),\qquad
       x^\top Qx\le (2\nu/k)\|x\|^2 .                              \tag{2}
  $$

For one flat full bank take $v_j=1/\sqrt n$ in coordinate $j$,
$U=0,c=1$. Then $\mu=0$ works by orthogonality. This handles **every**
scoring half, including zero score by taking uniform weights on all
outputs. For a flat restriction to half the columns, condition (1)
asks for small row-pair correlations on those columns. If these
correlations are bounded as there, all scoring halves still work.
The returned point before a common scaling is within
$\widetilde O(n^{-\gamma})$ of a sign at every live coordinate.

These conditions concern a single move. The proof does not maintain
(1) as the live set and bank change, convert the near-sign point for
polynomial $b$ into an exact mask, or supply the bounded products on
unrestricted raw inputs.

## Learning one side

Let $h=(r+1)b$. Keep full measured rows as generators over the binary
field. Whenever a row is known to differ from their span in **more**
than $h$ positions, append it. There are at most $r$ append operations.
Indeed among $r+1$ corresponding ideal rows some nonempty subset sums
to zero. The last of its measured rows differs from a sum of earlier
ones on at most $(r+1)b$ positions. The same argument works for
independent column generators under the column hypothesis.

Here is a useful way to get many observations of the same coefficient
vector. Write the current measured rows as a binary matrix $W$.
With $N_0=8h$, remove a set $E_W$ of at most $r^2 N_0$ coordinate positions
and form $N_0$ disjoint bases among the remaining columns of $W$, all
spanning the remaining column space. Greedily take bases away until
$N_0$ are found. If the rank drops earlier, discard the bases taken
so far and restart on the remaining columns. Every restart lowers
rank. A zero space uses empty bases. This costs $\widetilde O(n)$
even for large $N_0$.

In each pass keep $N_0$ partial bases. Insert each column into the
first basis whose span does not contain it, if any. The spans stay
nested in decreasing order, so binary search suffices. Every column
outside the initial full bases lies in the span of the first
incomplete one at the end. This justifies the rank drop on discarding
the full ones. Only $O(r)$ passes are needed.

Fix coordinates on the remaining column space. Each basis gives
a linear decoder, taking the observed entries of any physical row
there and returning a functional on that space. A row within $h$
of the original row span therefore gives its correct functional on
at least $N_0-h$ bases. On retaining that functional, its predictions
differ from the row in at most
$$
                  H_0=h+|E_W|\le h+r^2 N_0
$$
positions, using bit zero on $E_W$. If the same prediction is ever
shown to have more errors, the row can be appended. We do not need
to find a closest word. The transposed construction uses a matrix
$C$ of measured columns and exceptions $E_C$ on the row axis.

### Polylogarithmic error

Here we only need $W$. Read every row of the table on the $N_0$
bases. Use the most frequent functional, breaking ties consistently.
To the predicted sign matrix add sparse corrections of at most
$H_0$ entries per row by the [prime bucket calculation](actions.md#estimating-an-action-and-learning-from-a-wrong-row).
In detail, for each of the first $1+\lceil H_0^2\log_2(2n)\rceil$
primes, measure on each residue class also with each individual
position bit as a mask, subtracting the predicted sums.

If the error row is $H_0$-sparse, some prime separates it, since
each pair collides at most $\log_2(2n)$ times. Every prime maximizing
the number of nonzero buckets then separates. In each nonzero bucket
divide the bit sums by the plain sum for the index and retain the
plain sum for the correction. Drop the corrections on that row if
sizes, indices or signs would be invalid. Thus the resulting sign
table is exact on every row within $h$ of the span.

Use the [binary factor codes](../kh-sprint-2026-12-19/h1/factor-codes.md)
to represent this table. The sparse changes cost one addition of a
scaled row idempotent to a column per change. These codes can also
compute a predicted product on any short integer input by a single
packed sum and one decoding. In the opposite orientation swap the
two factors and transpose the sparse corrections. In the model of
the claim this costs $\widetilde O(n)$ per product.

For HS run the [scan](../kh-sprint-2026-12-19/h1/scan.md) on the
prediction. Orthogonality of the prediction is unnecessary. For a
scored move sign the live coordinates by its capped merge, retaining
the nonincrease of the predicted weighted squared projections from
their sum of weighted row norms squared, to error $o(\nu)$.
The [implementation below](#a-signed-comparison-on-the-predictor)
applies, also for arbitrary affine tests in the walk with no
coherence restrictions. With signs on the live positions that
initial sum is exactly the diagonal term. Scaling by a common
polylogarithmic cap gives the required length.

Compare actual with predicted products on the proposed signed
inputs, including the cross terms of the norms in the scored
case. Use a common grid of denominator $n^{40}$ on normalized
inputs and the terms after multiplying by signs, so the absolute
error per projection is at most $n^{-39}$ on either table. An
integer mismatch names a wrong row. Read it and append it to $W$.
Otherwise the true answers retain the peak or score. For HS the
scan leaves slack $\ln(4/3)/\sqrt{2\ln(4mn)}$ by its final
potential below $1.5$. For a move the $o(\nu)$ allowance is
absorbed by $2\nu$ before scaling. Allow one extra unit in the
peak cap for moves. At most $r$ restarts suffice.

With the hypothesis on columns use the same learner on $A^\top$
and orient its prediction back for the check. Any mismatch at an
output can be turned into a differing column by reading that
physical row and comparing with the prediction. Thus either
promise suffices. If the side is unknown, cap both runs and
take a verified answer.

## Learning from a whole batch

For larger $b$ we can afford a square of side $\widetilde O(b)$
once, but cannot read $N_0$ full bases. Maintain both $W$ and $C$.
At the start of an iteration obtain their disjoint bases as above.
Read the rectangle of all the $W$ basis columns against all the $C$
basis rows. Fit each such physical column to the column generators
using the mode of its $C$ decodings. Denote the resulting predictions
on this panel of columns by $Y$. On rows outside $E_C$ any physical
column within $h$ of the column span of $C$ differs from $Y$ in at
most $h$ entries.

For each physical row use the **bitwise majority** of the $N_0$ basis
decodings on $Y$ as its predicted functional. Use bit zero on ties,
and use any functional on $E_C$. Extend to all columns
as before and return to signs, obtaining $\widehat A$. The entire
matrix remains in binary factor form.

Here $Y$ need never be written out. Each decoded bit on each
basis is a parity of at most $r$ common row features, the bits of
$C$. Precompute these parities as
linear forms by composing the two small binary maps. Encode the row
features using one [residue axis](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis)
over the physical rows. For each bit of the functional sum its $N_0$
packed parity values using the integer XOR formula. Decode once
with moduli larger than $2N_0$ and take majorities. Each parity has
formula size $O(1+r)$ and uses $\widetilde O(n)$ bits in one
register. Summing $N_0$ of them adds only $O(\log(2N_0))$ bits. The
initial cross reads, the compact maps and all votes therefore
cost $\widetilde O(n+b^2)$.

Suppose we can name rows with **more than $H_0$** errors in this
prediction. Call them failures. We can also change a failed row's
functional to the mode on its true $W$ bases, reading those entries
of the actual row. Remember both the old and new choices. If
the mode frequency is less than $3/4$ of the bases, or a row
with the new choice still fails, that physical row can be
appended. This includes rows in $E_C$.

**Batch rule.** If more than $R=|E_C|+4rh$ distinct original
rows have failed since the last restart, one can append a row
or column. Read the true $W$ bases on $R+1$ such rows. The work
is $\widetilde O(b^2)$ plus the full line.

Indeed discard $E_C$ for this count. If on any remaining row the
mode on true entries has frequency below $3/4$, or that mode equals
the original predicted functional, append the row by the distance
test. Otherwise, on each remaining row a bit of the true mode differs
from the original bitwise majority. At least $N_0/4$ bases have a
discrepancy between the true entries and $Y$. The bases are disjoint,
so this gives more than $rhN_0$ discrepancies over at most $rN_0$ panel
columns. Some column has more than $h$ outside $E_C$. Append that
column. The argument also covers rank zero, since in that case
there is only one functional and no disagreement of bits can occur.
There are at most $2r$ restarts.

This rule does not claim that only $R$ rows differ substantially
from a low-rank model. It applies to failures we actually find.

## A signed comparison on the predictor

We use a [capped sign merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
on tests formed from $\widehat A$. The construction signs the
$k$ live coordinates with peak $D=\mathrm{polylog}(2n)$ on all
tests. We may use **signed** weights in one common energy comparison.
The global reversal at a merge level makes the change in the
weighted sum of squares nonpositive, regardless of signs. The
cap test is unchanged by this reversal.

In particular, for any scalar $0\le a\le1$ this gives a sign $s$
on $J$, zero elsewhere, for which
$$
 \sum_f w_f (\widehat f^\top s)^2-a\|\widehat T s\|^2
 \le \widehat V-a mn+n^{-10},\qquad
 \widehat V=\sum_f w_f\|\widehat f\|^2.                              \tag{3}
$$
Here $T$ stacks the $mn$ rows $t_{ip}$,
and hats denote the use of $\widehat A$. Each $\widehat t_{ip}$
has norm one, even on this potentially nonorthogonal table.

For clarity, divide all test coefficients by two and round the
known terms and sign multipliers on a common grid of denominator
$n^{40}$. The row norms remain at most one. Compute the merge
queries by the same binary factor codes, using a separate slice
for each label and orientation. The energy decisions can use the
decoded arrays with the given real weights. At any sign word the
error in the original scale is $O(n^{-39})$ in a scalar of size at
most $\sqrt n$, hence $o(n^{-10})$ in the sum of at most $3mn$
weighted squares with weights of magnitude at most one. Averaging
over fair signs bounds the error on the initial energies as well.
Take $D$ to be three times the merge cap and at least two.
This proves (3) with both sets of peaks at most $D$ in
$\widetilde O(mn)$ arithmetic.

## Paying for the correction

Take $e=4H_0 u$, with $u\ge1/\sqrt n$ a supplied bound. Start by
comparing the $mn$ true and predicted inner products of $U_i$
with $t_{ip}$. These require a product on $U_i\odot v_i$ per
label. As before use denominator $n^{40}$ and compare on the
grid. A measured difference greater than $3H_0 u$ proves a
failure, because $H_0$ changed signs could contribute at most
$2H_0 u$ in exact arithmetic. If at most $R$ rows fail, update those
rows from their true bases and repeat this check. All other
predictions are unchanged. A second failure at an updated row
or too many failures gives a new generator and a restart.
On passing, with $V=\sum_f w_f\|f\|^2$, we have
$|\widehat V-V|\le2e$.

Use (3) with
$$
       L=mR D^2+2mn D e,\qquad a=\nu/(16L).
$$
Compare $z=Ts$ with $\widehat z=\widehat T s$ by products on
$v_i\odot s$ at the same threshold. A detected failure on an
updated row or more than $R$ failures again yields a restart.
Otherwise let $F$ contain **all** test indices $(i,p)$ at any
detected row. Then $|F|\le mR$ and
$|z_j-\widehat z_j|\le e$ off $F$. We do not need another vote.

Here the true table matters. Exactly $\|z\|^2=mn$ by orthogonality,
regardless of the signs just computed. Since $\|\widehat z\|_\infty
\le D$,
$$
          \|\widehat z\|^2-mn\le L-\|z_F\|^2.                        \tag{4}
$$
Indeed on unmarked positions $\widehat z_j^2-z_j^2\le2De$,
and the marked predicted squares sum to at most $mR D^2$.
Consequently (3) gives **both**
$$
    \sum_f w_f (\widehat f^\top s)^2\le V+2e+\nu/16+n^{-10},
           \qquad \|z_F\|^2\le 33 L/\nu.
$$
For the latter, drop the nonnegative weighted term and use
$\widehat V\le1$, $0<\nu\le1$. The negative coefficient of the
total predicted energy in (3) was chosen precisely to obtain
these two conclusions from a single comparison.

Let $d_F$ be $z-\widehat z$ on $F$ and zero elsewhere. Then
$$
          \|d_F\|_1\le 7\sqrt{mR L/\nu}=:E
            =\widetilde O(mb\, n^{1/4}).
$$
Use the full correction
$$
                      x_0=s-T^\top d_F .
$$
The vector stays on $J$. Use one bounded transpose product per
label and multiply locally by $v_i$. Using the measured projections
and rounding the correction coefficients to denominator $n^{40}$
changes $x_0$ in Euclidean norm by $o(n^{-10})$ since there are
at most $mn$ unit rows. Work with this implemented version below.

The diagonal of $TT^\top$ equals one. By (1) the following bounds
hold up to $o(n^{-10})$,
$$
 \|x_0-s\|_\infty\le uE,\quad
 \|T x_0-\widehat z\|_\infty\le e+\mu E,\quad
 |U_i^\top(x_0-s)|\le\mu E .
$$
Here $uE=\widetilde O(n^{-\gamma})$ and $\mu E=
\widetilde O(n^{-\gamma/2})$. Thus all true affine projections
are within $o(\nu/D)$ of the predicted ones. Their weighted
square is at most $V+\nu/4$ at large $n$, while the diagonal
contribution on $x_0$ is at least $V-o(\nu)$ by nonnegativity
and the coordinate bounds. Hence $x_0^\top Q x_0\le\nu/2$
and $\|x_0\|^2\ge k/2$. Set $x=x_0/(D+1)$ for (2).
All claims here are asymptotic. At bounded widths use the scan
for HS or enumerate sign words on $J$ to minimize the quadratic
and divide by $\sqrt k$. The diagonal-subtracted quadratic has
mean zero, so this convention covers the finite range.

## What the rank hypothesis buys

Two checks from independent review help locate the promise.

First, take rows $(u,a)$ and columns $(v,b')$ of $t$ bits per index,
$n=2^{2t}$, and entries with exponents
$$
 u\cdot v+a\cdot b'+\sum_{j<l}u_j u_l b'_j b'_l .
$$
Sum over $v$ then $b'$ to check orthogonality. The binary rank
is $2t+\binom t2$ by independence of the squarefree monomials
on both sides. This example works with no errors but goes beyond
[enumerating the small row span](growth.md). Indeed even on a set
of $n/\mathrm{polylog}(n)$ columns, allowing
$\sqrt n\,\mathrm{polylog}(n)$ exceptions per row, select the
zero row, the $2t$ unit rows and rows $u=e_j+e_l,a=0$.
Delete their exception columns. The remaining columns realize
$M\ge 2^t/\mathrm{poly}(t)$ distinct $b'$ and the selected rows still
generate the linear and quadratic features of $b'$. Their dimension
is $\Omega(t^2)$. For $l=\lfloor t/2\rfloor$ take ordered independent
$l$-tuples of those $b'$ as the columns of a matrix $B$. There are
at least $(M/2)^l$ choices. Each $BB^\top$ is a sum of the feature
matrices $b'(b')^\top$ and determines the column span of $B$,
allowing at most $2^{l^2}$ tuples. This proves the dimension bound,
which tolerates a constant number of extra dimensions for signs
and a reference row. This is a separation from that enumeration
hypothesis. The table also has a direct two-stage transform.

Second, there is a limit to the possible rank gap from allowing
errors. Let $S$ be the ideal sign matrix of binary rank $r$, and
$D'=S-A$. Suppose just the rows have at most $b$ errors each.
Write $k'$ for the binary rank of the error support. Select $k'$
rows of $D'/2$ independent modulo two, hence over the reals.
Their principal minor of $D'D'^\top$ has determinant positive
and at most $(4b)^{k'}$. For $2^t\mid n$ we have
$$
 D'D'^\top\equiv D'S^\top-SA^\top \pmod{2^t}.
$$
Writing $S_{ij}=\prod_{\ell=1}^r(1-2x_{i\ell}y_{j\ell})$
for binary factors, truncate at degrees below $t$.
The right side therefore has an integer representative of rank
at most $q=2\sum_{j<t}\binom rj$. If $k'>q$, expanding the minor
in columns shows divisibility by $2^{t(k'-q)}$ since every term
using more than $q$ representative columns vanishes. Thus for
$t\ge2\log_2(4b)$ we have $k'\le2q$. At dyadic order this puts
the actual binary rank at most $r+2q$ for such a $t\le\log_2 n$.
It gives polylogarithmic rank at constant $b$ and $n^{o(1)}$ at
polylogarithmic $b$ when using the least such $t$. This is the
same determinant principle as the [load test](completions.md).

## Two finite controls

Run `python3 -B artifacts/hs-cube/panel_check.py`.
The [first control](panel_check.py) uses an ordinary binary
table of order 329 with rank bound three before one error per line.
There are 32 disjoint bases after sparse positions are removed.
The first two proposed panels each give 162 failures. The row
extension uses a split vote of 16 out of 32. The column extension
uses 57 discrepancies among 61 candidate rows, with the exceptions
excluded from the count. At the last stage two row repairs suffice.
The script uses repeated elimination, explicit patterns, packed
votes and exhaustive distances to check the witnesses.

The correction control uses Walsh of order 32 and a nonlinear
half of the columns. The normalized row correlations have maximum
off-diagonal magnitude $1/4$. The marked outputs are 0 and 16.
With $\|d_F\|_1=2$, $\|x_0-s\|_\infty\le1/2$. The scaled squared
length is $21/8$ and the score quotient $5/42$ is positive but
less than $2\nu=1/8$. This check substitutes concrete constants,
including the sharper bound $(2e+e^2)n$ for the sum of the
unmarked energy increases by Cauchy–Schwarz on $z$. It tests a
specific word satisfying the comparison, without running the
asymptotic search.
