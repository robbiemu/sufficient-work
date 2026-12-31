# Learning shared biases when separating Hadamard rows

Let $B$ be a raw sign Hadamard of dyadic order $n\ge4$ and let
$L=\log_2(2n)$. The [earlier panel search](switches.md) bounds the
effect of unmeasured pairs by a subset correlation $K(B)$. It can pay
for the same pattern many times. We save failed tests and require
later samples to pass them. The number of failures depends on how many
independent patterns can produce the failures.

## What the algorithm guarantees

For each matching $M$ of disjoint row pairs put
$G_{ej}=B_{ij}B_{i'j}$ for $e=\{i,i'\}\in M$. Suppose **for each
matching separately** one can write
$$
 G=S+E,\qquad \operatorname{rank}_{\mathbb R}S\le r,\qquad
 \|E1_D\|_2^2\le \kappa n |D|\quad(D\subseteq[n]).                    \tag{1}
$$
Take $0\le r\le n$, $\kappa\ge1$. Neither the parameters nor the
decompositions are inputs. Rank zero with $\kappa=K(B)$ always works.
An operator norm bound $\|E\|_{\rm op}\le\sqrt{\kappa n}$ suffices.

There are deterministic algorithms with
$$
              \widetilde O\big(n\min\{n,\kappa(r+1)^3\}\big)         \tag{2}
$$
scalar reads **and** [charged exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement),
including setup, for either of the following tasks. They use at most
$\widetilde O((\min\{n,\kappa(r+1)^3\})^{1/3})$ adaptive batches of scalar reads.

* Find $O(L^2)$ whole columns separating all rows. They can distinguish
  rows even up to sign.
* At $n=4^a$, accept a regular table (all sums $\sqrt n$), or locate
  a single exchange and negation of two rows of an unknown regular
  table, under this promise. Recover both supports and both vectors of
  sums. The cost parameter is unchanged by signed row permutations.

In particular both costs are near-linear for polylogarithmic $r,\kappa$.
The first task has no regularity promise. The [known-center certificate
lower bound](pairs.md) still applies to the second. General
[regularity testing](verification.md), larger switches and
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
remain open. The algorithm needs neither matrix products nor a layout.

## One column for a matching

Use a matching of size $q$ a power of two. For a nonempty subset of
its edges write $x$ for the uniform probability vector on that subset,
extended by zero. Put
$$
 H_{ej}=(B_{ij}+B_{i'j})/2,\qquad
 F(x,j)=\tau (x^\top G)_j+\beta |(x^\top H)_j|.
$$
We use $(\tau,\beta)=(1,0)$ for separation and $(-1,2)$ for location.
Require $q\ge512$ for the second use. We will find a column with
$F(x_*,j)\le1/4$ for the uniform vector $x_*$ on **all** $q$ edges.
Write $F(x,D)$ for its average over the columns of $D$.
Every $G$ row is balanced, and $HH^\top=(n/2)I$ by disjointness.
Consequently $F(x,[n])\le\beta/\sqrt{2p}$ for a uniform vector on
$p$ edges.

First use upper bounds on $r,\kappa$. Put
$$
 T=128(r+1)L,\qquad \delta=1/(16L),\qquad
 \gamma=\delta/(8\sqrt T),\qquad
 p_0=\operatorname{pow2ceil}\big(32(\kappa+L)/\gamma^2\big).
$$
For $q\le p_0$ read the matching rows and minimize the score directly.
Otherwise set $m=\log_2(q/p_0)$, $p_l=2^l p_0$, $k_l=n/2^l$ for
$0\le l\le m$. Each level $l<m$ starts with an empty list of tests,
each a set of $k_{l+1}$ columns. Keep these lists across trials.

1. **Halve the rows.** Start with $x_m=x_*$. In descending order
   choose $x_l$ on half of the $2p_l$ edges supporting $x_{l+1}$.
   With $u_l=x_l-x_{l+1}$ and $v_D=1_D/|D|$, require
   $|u_l^\top G v_D|\le\gamma$ for every saved test $D$ at level $l$.
2. **Halve the columns.** Start with $D_0=[n]$. In ascending order
   keep the half $D_{l+1}$ of $D_l$ with smallest $F(x_l,j)$. If
   $|u_l^\top G v_{D_{l+1}}|>\delta$, save $D_{l+1}$ at level $l$
   and restart. Otherwise continue.
3. **Finish.** Return a minimizer of $F(x_m,j)$ on $D_m$.

Use index order to break ties. On a passing step the change in the
penalty from replacing $x_l$ by $x_{l+1}$ on $D_{l+1}$ is bounded by
$$
 \beta\|u_l^\top H\|_2/\sqrt{k_{l+1}}
     =\beta/\sqrt{2p_0}\le\delta,
$$
since $\|u_l\|_2^2=1/(2p_l)$ and $2p_l k_{l+1}=np_0$.
Thus $F(x_{l+1},D_{l+1})\le F(x_l,D_l)+2\delta$.
The starting average is at most $1/16$ and there are at most $L$
steps. This proves the score guarantee on **every** completed trial.

### Passing the saved tests

Pair off the $2p_l$ edges in their given order. For each pair $e,f$ take the
vector $d$ with coordinates $((Gv_D)_e-(Gv_D)_f)/2$ over the saved
tests. Choosing one edge contributes $d$ or $-d$ to a running sum $z$,
initially zero. Its final value divided by $p_l$ is the vector of
requested differences. Pick the sign giving the smaller
$\sum_{D,\sigma=\pm1}\exp(\sigma\gamma z_D)$.
The average over the two choices is at most the old sum times
$\exp(\gamma^2/2)$ by $\cosh t\le\exp(t^2/2)$ and $|d_D|\le1$.
With fewer than $T$ tests the final sum is at most
$2T\exp(p_l\gamma^2/2)<\exp(p_l\gamma^2)$, proving the requirement.
With no tests either choice works.

### Why the trials stop

Suppose one level accumulates $T$ failures. Write $u_i$ for the
row difference at its $i$th failure and $v_i$ for that failed test's
uniform column vector. The indices here count failures at this level.
By (1), for **every** $i,j$,
$$
      |u_i^\top E v_j|\le\sqrt{\kappa/p_0}\le\gamma.
$$
The matrix $W_{ij}=u_i^\top S v_j$ has rank at most $r$, diagonal
magnitudes above $\delta-\gamma$, magnitudes at most $2\gamma$ for
$j<i$, and all magnitudes at most $3$. The lower triangle uses the
repeated tests. No bound on the individual entries of $S$ is assumed.

Rank zero is impossible. Otherwise write $W_{ij}=a_i^\top b_j$ by
using an orthonormal basis of the column space. Thus $\|a_i\|\le1$
and $\|b_j\|\le3\sqrt T$. Start $P_0=(\delta^2/16)I$ in that space
and add $b_i b_i^\top$ at step $i$. We have
$$
 a_i^\top P_{i-1} a_i\le\delta^2/16+4T\gamma^2=\delta^2/8 .
$$
By Cauchy–Schwarz, $b_i^\top P_{i-1}^{-1}b_i>1$. Each determinant
therefore more than doubles. On the other hand
$$
       2^T<\det(P_T)/\det(P_0)\le (1+144T^2/\delta^2)^r<2^T ,
$$
Indeed $\log_2(1+144T^2/\delta^2)\le31+6L<128L$ by $r+1\le2n$
and $L\le2^L$.
This contradiction bounds the total number of trials by $1+LT$.

### Cost

One saved test uses $2p_l$ edges and $k_{l+1}$ columns, so its
rectangle costs $O(np_0)$ reads and arithmetic. Each sign choice in
the row halving costs linear work in one plus the number of tests.
The current column halving costs $O(np_0)$ plus sorting
$O(k_l L)$, and the final minimization costs $O(qk_m)=O(np_0)$.
One trial costs $O(np_0 LT)$, so the cost per matching is
$O(n(\kappa+L) L^4 T^3)$.

Try $r=0,1,2,4,\ldots,n$ and powers of two $1\le\kappa\le n$
in order of increasing $(\kappa+L)(r+1)^3$. Use direct minimization
instead when that budget reaches $n$. Abandon a guess when a list
reaches $T$ and take the first completed trial. The halving proof
uses $p_l\gamma^2/2\ge16(\kappa+L)>\ln(2T)$ even for a wrong guess.
The score proof on completion needs no decomposition. A valid rounded
guess costs at most a constant factor more in this budget, and trying
earlier guesses costs at most $O(L^2)$ overhead. It suffices that (1)
hold on the matchings actually used.

For the read batches, at one level of the descent request all saved
rectangles on the current edges at once. At one level of the ascent
read all parent edges on the current columns together. This pays
also for the comparison after halving. Allow one more batch for the
final minimization and one for the selected full column. Direct
minimization uses just one batch before reading the column. Each
guess therefore uses $O(L(1+LT))$ batches, with $T=128(r+1)L$ for
that guess. All guesses tried before termination have $r+1$ at most
the cube root of the largest budget tried. Counting the direct
fallback separately gives the stated bound up to log powers,
including the iterations and final candidate reads below.

## Separating every pair

Group rows by their current signatures on selected columns. Let $P$
count distinct unordered pairs still in a common cell. While $P>0$,
choose a dyadic size band $[s,2s)$ carrying at least $P/L$ of these
pairs. Match rows arbitrarily within each cell in the band, leaving at
most one unmatched per cell. If there are $b$ edges, the band carries
at most $2sb$ pairs since $\binom t2\le t\lfloor t/2\rfloor$.
Keep the largest power of two at most $b$ edges, using index order.

Apply the first score. At least a quarter of the retained edges split,
hence at least $b/8$ edges. In a cell of size $t$ with $h$ split edges
the smaller child has at least $h$ members. Reading the whole column
therefore removes at least $ht/2$ pairs in that cell. The decrease is
at least $sb/16\ge P/(32L)$. This gives $O(L^2)$ iterations.
The grouping work is near-linear by sorting or updating cell indices.
For separation up to sign, first read an anchor column and make it
positive by row sign changes. These multiply the product rows by
signs, preserving (1). Include the anchor in the answer.

## Locating one negated exchange

Use ordinary separating columns on the supplied table. Under the
negative alternative the two switched rows $i,i'$ now sum to
$-\sqrt n$ each, and at every column
$$
       d_j=\big(\textstyle\sum_k B_{kj}-\sqrt n\big)/2
            =B_{ij}+B_{i'j}.                                     \tag{3}
$$
This follows by undoing the exchange and negation. The regular
center has regular columns by orthogonality.

Retain candidate pairs satisfying (3) on the panel. They form a
matching since the required partner signature is determined by the
first signature, and these are distinct. Sorting finds all candidates
in near-linear work. When at least $1024$ candidates remain, use a
subset of the largest power-of-two size and apply the second score.
Read the returned column fully, then filter all candidates by (3).

* If $d_j=0$, a fraction $c$ of the chosen edges survives by having
  opposite signs. The score is at least $2c-1$, so $c\le5/8$.
* If $d_j=\pm2$, both entries on each surviving edge equal the same
  prescribed sign. The mean of $H$ in that direction is at least
  $2c-1$. The score is at least $-1+2(2c-1)$, so $c\le13/16$.

This removes at least $3/32$ of all candidates per iteration. Read
all remaining candidate rows once fewer than $1024$ pairs remain.
On the negative branch the true pair survived, so its negative sums
identify it. Otherwise accept. The flipped columns are precisely
where the two found rows agree. Equation (3) and the two negative
row sums determine both sum vectors. This proves (2).

## Gain and boundary

Take $B=R_4\otimes A$, $R_4=\mathbf1\mathbf1^\top-2I$ and $A$ any
dyadic order-$d$ sign Hadamard with $d\ge4$. The row pairs $(0,x),(1,x)$ and
$(2,x),(3,x)$ all give the same product up to sign, so the first
two column blocks attain $K(B)=n/2$ for $n=4d$. Yet (1) holds for
$r=3,\ \kappa=4K(A)$. Put in $S$ just the products of pairs with
the same second row index. They are balanced words constant on
the four blocks. For any other pair $(a,x),(b,y)$ split $D$ into
its four sections $D_c$. The square of the sum is at most
$4\sum_c|\sum_{z\in D_c} A_{xz} A_{yz}|^2$. Charge to $x$ at the
first endpoint, used at most four times in a matching. Summing
gives at most $16dK(A)|D|$. With the [partial spread centers](switches.md#what-the-parameter-measures)
this gives $\widetilde O(n^{3/2})$ work even when $K(B)$ is maximal.
Permutations and the negated exchange preserve this bound.

For a small example use $R_4\otimes R_4$ with four edges in the order
below. Their product words alternate between $(-,-,+,+)$ and its
negative, repeating each entry four times. Illustrate a single halving
with $p_0=2$ in place of the large theoretical cutoff. With no tests,
keeping edges 0 and 2 makes the first eight columns look best. Their
mean changes from $-1$ on the sample to zero on all four edges. Save
these columns. The first choice still ties, but the exponential sum
then favors edge 3 over 2 because it cancels the accumulated difference.
This time the means agree. The actual algorithm minimizes directly
at this size.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction
R = [[1-2*(i==j) for j in range(4)] for i in range(4)]
B = [[R[i//4][j//4]*R[i%4][j%4] for j in range(16)] for i in range(16)]
M = [(0,4),(8,12),(1,5),(9,13)]
G = [[B[i][j]*B[k][j] for j in range(16)] for i,k in M]
def score(X,D):
    return Fraction(sum(G[e][j] for e in X for j in D),len(X)*len(D))
for X,expected in [((0,2),-1),((0,3),0)]:
    D = sorted(range(16),key=lambda j:score(X,[j]))[:8]
    assert D == list(range(8))
    assert score(X,D)-score(range(4),D) == expected
PY
~~~

The parameter need not be small. For Walsh of order $n=d^2$, take
a binary subgroup of size $d$ and choose a different nonzero direction
in it on each of $d-1$ distinct cosets. Inside each such coset pair
rows by translation by the chosen direction. There are $d-1$ different
product characters, each repeated $d/2$ times. On the positive half
of any one character the product sums are $n/2$ on its own group of
edges and zero elsewhere. The normalized group indicators are
orthonormal. Their squared projections onto the column space of $S$
sum to at most $r$, so (1) requires
$$
             \kappa\ge (d/4)(1-r/(d-1)).
$$
Walsh itself is [easily learned](hidden.md). Can tests be reused
across many such groups without a rank charge for every direction?
