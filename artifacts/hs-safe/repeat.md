# Predicting signed sums with few active or few missing columns

Let $A$ be a labelled raw sign Hadamard of dyadic order $n$. Fix **any**
set of $s$ active columns. Choose one word $z$ of signs on that set and
zero elsewhere. At each row give a list of at most $m\ge1$ real guesses
for $(Az)_i$. A hit means at least one guess is within $E\ge0$. Require
hits on at least $\rho n$ rows for fixed $0<\rho\le1$, without having
to name them. Here $m$ counts guesses, not inputs to a shared mask.
Define
$$
 k=\min(s,n-s),\qquad g=\frac{\sqrt k}{m(E+1)},\qquad
 F(g)=\frac{\log_2^2 g}{\log_2\log_2 g}
$$
with $F$ used only at large $g$. Charge scalar reads including setup,
with unrestricted computation. Write $R(n)$ for optimal deterministic
worst-case depth at the specified parameters and $P(t)$ for that of
all exact row sums on an arbitrary order-$t$ sign Hadamard.

* For dyadic $t\ge2$ with $g^2\ge C_\rho t^2\log_2(2t)$,
  $$
         R(n)\ \ge\
           \frac{\rho n}{8t\lceil\log_2(2t+1)\rceil}\,P(t).           \tag{1}
  $$
* For $g\to\infty$, even arbitrarily slowly, the cost is
  $\Omega_\rho(nF(g))$. This holds also for worst-case expected
  probes with success probability at least $1/2$ on each table.
* For $\rho<1$ and $m(E+1)\ge C'_\rho\sqrt k$, at most one row of
  probes suffices.

In particular let the support be given at every large dyadic width,
with $k\ge n^\alpha$ for fixed $\alpha>0$. One guess per row and
tolerance $k^{1/2-\epsilon}$, $0<\epsilon\le1/2$ fixed, suffice for
**equivalence to exact row sums** in deterministic near-linear probes.
This includes $s=n-\lceil n^{1/4}\rceil$. More generally $g\ge n^\gamma$
for any fixed $\gamma>0$ suffices. Given a desired $t$, take $n$ a
large enough polynomial in $t$ to apply (1). Conversely exact sums
compute the all-positive word's product by averaging two queries,
one reversing columns outside the support. A super-near-linear
deterministic probe lower bound on these reporting tasks would thus
obstruct [HS](align.md). Neither the displayed lower bound nor the
reduction with free computation settles HS.

## Keep one parity in each packet

We combine the [scattered positions](scatter.md) with the
[packet transform](mass.md#unequal-dyadic-blocks). In the nearly full
case the words reaching different private tables can be entirely
different. They share a prescribed parity pattern, which suffices
for both conclusions.

For $0<\eta<1$ and an integer $h\ge1$ take dyadic sizes
$$
        p\ge C_\eta ht,\qquad q\ge C_\eta\log_2(2t).
$$
Use the [public layout](scatter.md#a-public-layout) with parameter
$\eta$. For each $i\in[p]$ there is a bijection
$w\mapsto(c_i(w),y_i(w))$ from the same $qt$ positions to
$[q]\times[t]$. For any $p/2$ groups $i$ and one chosen label $y_i^*$
in each, all but fewer than $\eta qt/4$ positions satisfy
$y_i(w)=y_i^*$ on at least $h$ of these groups. The layout lemma
uses just the two size bounds, independently of any meaning given to
$h$.

Take $p,q$ the least such powers and require $pqt\le k/2$, so
$L=n/(2pqt)$ is an even power of two. Use independent order-$t$
tables $A_{aib}$ for $a\in[L],i\in[p],b\in[q]$.
With $W$ denoting raw Walsh, index all axes from zero and put
$$
 T[(a,v,w),(i,b,j,r)]
       = W_p[v,i]\,W_q[c_i(w),b]\,A_{aib}[y_i(w),j]\,W_L[a,r],
 \qquad
 M=\begin{pmatrix}T&W_{n/2}\\T&-W_{n/2}\end{pmatrix}.               \tag{2}
$$
Here $v\in[p],j\in[t],r\in[L]$. Distinct $a$ in $T$ cancel on
summing over $r$. At the same $a$, distinct $w$ give zero inner
product in every group, by summing first over $j$ if the two
$y_i$ differ and over $b$ otherwise. For equal $a,w$ the sum over
$i$ gives Walsh orthogonality. This proves both matrices are sign
Hadamards of the indicated orders. Each probe to $M$ uses at most
one private entry.

Fix any $S\subseteq[t]$ and put $d_0=pq|S|\le k$. In the private half
mark the seats $r=0,\ j\in S$ in every $(i,b)$. Place the active columns
as follows, permuting back to the prescribed set.

|Case|Private active seats|Public active count|
|---|---|---|
|$s\le n/2$|Only the $d_0$ marks|$s-d_0$|
|$s>n/2$|All except the $d_0$ marks|$s-n/2+d_0$|

Both public counts are in $[0,n/2]$, the second because $d_0\le n-s$.
For any returned word, write $z_{\rm pub}$ for its public restriction.
Each private table receives the integer input
$$
            x_{aib}(j)=\sum_r W_L[a,r]z_{i,b,j,r},
       \qquad \|x_{aib}\|_\infty\le L,\quad
                 x_{aib}\equiv1_S\pmod2.                              \tag{3}
$$
Indeed the counts are one or zero in the first case and $L-1$ or
$L$ in the second. Both output halves at $(a,v,w)$ are
$$
 \sum_{i,b} W_p[v,i]W_q[c_i(w),b]\,(A_{aib}x_{aib})_{y_i(w)}
             \ \pm\ (W_{n/2}z_{\rm pub})_{a,v,w}.                     \tag{4}
$$
The final term is fixed after the transcript, even if the reporter
used private observations to choose every public sign.

## The deterministic transfer

Use $\eta=\rho/2$ and $h=\lceil64m^2(E+1)^2/\eta^2\rceil$.
Then $pqt\le k/2$ under the size condition in (1) with a sufficiently
large constant. On a fixed leaf all surviving choices factor across
private tables. In each slice $a$ take the **minimum** hit fraction in
its two output halves over its compatible tables. These minima can be
attained simultaneously by (4). Their average is at least $\rho$,
so at least $\rho L/2$ slices have minimum at least $\eta$.

In such a slice call a group variable if some block $b$ and some row
of its product in (4) vary. If $p/2$ groups are variable, choose one
such block and row per group and draw independently between two
survivors differing there. Hold all other tables fixed. On every
covered position condition on all but $h$ of the contributing coins.
By integer spacing, the remaining summands are constants plus fair
signed values of magnitude at least one. The [interval bound](scatter.md#a-single-supplied-table)
and a union bound give hit probability at most
$2m(E+1)/\sqrt h\le\eta/2$ for **each** output, with either public
offset. Adding $\eta/4$ for uncovered positions contradicts the
minimum hit fraction. Thus at least half the groups in each such
slice have every product fixed.

Let $D(t,L,S)$ be optimal depth for returning any integer $x$ meeting
(3) and its exact product on one arbitrary order-$t$ table. In each
private table answer probes to lower its remaining depth for this
task by at most one. This is possible by the decision-tree recurrence.
At least $\rho Lpq/4=\rho n/(8t)$ tables finish, each paying at least
$D(t,L,S)$. All sizes are independent of $S$.

To see why this proves (1), start with $u_0=\mathbf1$. At step $j$
request the product on any $x_j$ of the prescribed parity of $u_j$
and set $u_{j+1}=(u_j-x_j)/2$. After $\ell=\lceil\log_2(2t+1)\rceil$
steps the sum of the products weighted by $2^j$ determines the row
sums modulo $2^\ell$, uniquely in $[-t,t]$. In particular
$P(t)\le\ell\max_S D(t,L,S)$. Large even entries off the requested
support cause no problem. The calculation is a [signed-digit pass](align.md#one-pass)
using only the congruences.

## A probability bound for prescribed parities

The logarithm paid for that pass can be avoided in the unconditional
lower bound. Use $t=4^D$ and the private distribution of
[signed binary layers](../hs-transcripts/path-spread.md) at this
order. Take its specified half $S$. For $J$ independent such tables
and **any fixed** integer inputs $x_1,\ldots,x_J$ with that parity,
the probability of recovering all $J$ exact products in at most
$cJtD^2/\log_2 D$ probes is at most $2^{-bJtD}$, for absolute
positive $b,c$ and all sufficiently large $D$. There is no upper
bound on their magnitudes.

Here are the details extending the cited proof. Each of the $2^D$
input lines of length $2^D$ has constant parity. Their assignment
ensures at least one all-odd input line at every merge after the
first, since the output parity is the sum of input parities. This
does not use the particular odd or even values. For one fixed input
on a single table the [symmetric entropy calculation](../hs-transcripts/path-spread.md#entropy-in-the-moving-labels)
works modulo $2^{\lfloor c_0 D\rfloor}$ for a small absolute $c_0$.
Its type bound (2) concerns arbitrary input residues, and its
gain (3) uses just the odd line. Thus except with probability
$2^{-\Omega(tD)}$ every layer between $\lceil D/2\rceil$ and
$D-\lceil4\log_2 D\rceil$ has average empirical entropy at least
$c_0D/2$ in the unreduced integers. The union over signings there
is unnecessary here.

By independence the probability that at least half of $J$ tables
fail that bound is at most $2^J 2^{-\Omega(JtD)}$. If the event of
correct short recovery has probability $2^{-B}$ with $B$ less than
a sufficiently small multiple of $JtD$, this exceptional probability
is still $o(1)$ after conditioning on that event. Apply the
[two-draw estimate (1)](../hs-transcripts/path-spread.md#reading-the-two-draw-bound-with-empirical-entropy)
with total length $Jt$, line exponent $D$ and window length
$a_0=\lceil4\log_2 D\rceil$. The estimate applies to independent
copies together as in the [joint window proof](../hs-transcripts/spine.md#one-window-of-the-private-transform).
The query path is in one copy, tails factor by slice, and the input
to each window is fixed by the transcript and earlier layers. The
line code sends indices and signs and has no magnitude cost.
The conditional average empirical entropy over the windows gives,
for probe cap $Q$,
$$
  \Omega(D)\ \le\
  O\left(a_0\log_2(2D)+\frac{a_0(Q+B)}{Jt(D-a_0+1)}
      +\frac{(D+1)Q}{2^{a_0}Jt}+\frac B{Jt}\right).
$$
For sufficiently small choices of $b,c$ this excludes
$B<bJtD,\ Q\le cJtD^2/\log_2 D$. Random coins can be fixed first.

## Short transcripts with unmarked errors

Now choose $\eta=\rho/8$, $h=\lceil C_\rho t m^2(E+1)^2\rceil$,
$D=\lfloor(\log_2 g)/4\rfloor$ and $t=4^D$. The extra factor $t$
in $h$ allows us to locate just one uncertain row per block.
Since $t\le\sqrt g$,
$$
      pqt=O_\rho\big(m^2(E+1)^2 t^3\log_2(2t)\big)=o(k).
$$
Use (2) with all $N=Lpq=n/(2t)$ private tables drawn independently
as above. Fix a deterministic tree capped at
$Q=c'ND^2t/\log_2 D$ probes, with $c'$ sufficiently small in terms
of $\rho$. The posterior on every leaf factors across the tables.
The word chosen there specifies all $N$ inputs via (3).

Call a block concentrated if some exact product vector on its
specified input has posterior probability at least $1/2$. Except
on leaves of total probability $2^{-\Omega_\rho(NtD)}$, fewer than
$r=\lceil\rho N/128\rceil$ blocks are concentrated. Indeed fix $r$
indices and one physical sign word in advance. Simulate the tree on
these indices with the other tables drawn as auxiliary coins. Guess
the most likely products on the $r$ fixed inputs at the leaf. On
leaves where this word was returned and all these blocks concentrate,
the conditional chance of joint correctness is at least $2^{-r}$ by
factorization. But the preceding fixed-input bound gives unconditional
chance at most $2^{-brtD}$, taking $Q\le crtD^2/\log_2 D$. A union
over at most $2^{N+n}$ index sets and words proves the assertion
since $D\to\infty$. One counts the actual mask bits, avoiding a
factor of $\log L$ per private coordinate.

On any remaining leaf, slices having at least $p/2$ groups with
all $q$ blocks concentrated account for less than $\rho/64$ of
all slices. In each other slice choose $p/2$ groups with a
nonconcentrated block. Such a block has a row whose largest atom is
at most $1-1/(2t)$. Otherwise the vector of row modes would have
mass greater than $1/2$ by a union bound. Use these rows in the
layout. Except for fewer than $\eta qt/4$ positions per such slice,
each output has $h$ contributing blocks with this property.

For an individual covered output sample two independent posterior
tables per contributing block, then pick between them by independent
fair coins. This reproduces the conditional law. For each selected
row the pair differs with probability at least $1/(2t)$, by bounding
the collision probability by the maximum atom. The mean number of
differences is at least $h/(2t)$ and the variance at most the mean,
so the probability of fewer than $h/(4t)$ differences is at most
$8t/h$. Otherwise, conditioning on the pairs and on the other blocks,
apply the same interval estimate to the coins. Thus the hit
probability is at most
$$
           8t/h+4m(E+1)\sqrt{t/h}\ \le\ \rho/16
$$
for sufficiently large $C_\rho$. The conditional expected hit
fraction is at most $\rho/64+\eta/4+\rho/16<\rho/8$. By Markov,
the probability of $\rho n$ hits is below $1/8$ on these leaves.
This argument needs no independence across the hit indicators.

Including the exceptional leaves and averaging over independent
coins gives success probability at most $1/4$ for large $g$ under
the cap. Capping an algorithm of worst-case expected cost below
$Q/8$ would lose at most $1/8$ success probability under this
distribution. This proves the expected-cost lower bound since
$Q=\Theta_\rho(n F(g))$.

## A packet and the boundary scale

For $n=64,p=2,q=1,t=L=4$ and $S=\{0,1\}$, supports of sizes
$8$ and $56$ use respectively four and twenty-eight public seats.
Take all active signs positive. In the first case every private
input is $(1,1,0,0)$. In the second, it is $(3,3,4,4)$ at $a=0$
and $(-1,-1,0,0)$ on the three other slices. The parities agree.
This example checks the input mechanism alone.

For $s\le n/2$ choose all active signs positive. The product has
squared norm $nk$. For $s>n/2$ copy row zero on the support. The
product is $n e_0$ minus the product on the omitted columns with
the copied signs, and that correction has squared norm $nk$.
Thus after a known offset, at least fraction $1-C^{-2}$ have
magnitude at most $C\sqrt k$. The possible residuals on this
interval have known parity and number at most $C\sqrt k+1$.
One guess at a midpoint covers $\lfloor E\rfloor+1$ consecutive
values of that parity, at least $(E+1)/2$. Take $C$ large enough
that $1-C^{-2}\ge\rho$ to get the upper bound for $k\ge1$.
For $k=0$ the offset is exact. This last argument for $\rho<1$
does not cover a demand for every row.

## Two nonzero magnitudes

There is a related transfer when **every** column is signed. Let the
ordinary magnitude be $a_0>0$, with $k\le n/2$ prescribed exceptions
of magnitude $b_0>0$. Write
$$
 \Delta=|a_0-b_0|,\quad \theta=\Delta/(2a_0),\quad
 \lambda=2a_0\,\operatorname{dist}(\theta,\mathbb Z),\qquad
 g_*=\frac{\sqrt k}{m(1+E/\lambda)}.
$$
Assume $\lambda>0$, excluding odd integer multiples of $a_0$.
For $b_0\le2a_0$ we have $\lambda=\Delta$. Use the same guesses,
tolerance and hit fraction for the product on this signed vector.
Then
$$
 R_*(n)\ \ge\ c_\rho\frac{n P(t)}{t\log_2^2(2t)}
 \quad\text{if}\quad g_*^2\ge C_\rho t^4\log_2(2t).
$$
Thus $g_*\ge n^\gamma$ again yields deterministic near-linear
equivalence, the reverse direction using exact products on the two
indicator vectors. The expected-cost bound $\Omega_\rho(nF(g_*))$
also holds whenever $g_*\to\infty$. Copying a row gives the preceding
upper bound with residuals scaled by $\Delta$, after offset
$na_0e_0$. This matches the constant scale for $\lambda=\Delta$.

In (2) put exceptions at just the $d_0$ marks of the private half
and $k-d_0$ seats of the public half, filling every other seat with
ordinary entries. In (4) the public term now uses the actual signed
magnitudes. With $z$ denoting the unweighted signs, the private input
becomes $2a_0 v-\Delta e$, where at each coordinate
$$
 v(j)=\tfrac12\sum_r W_L[a,r]z_{i,b,j,r}\in\mathbb Z,\qquad
 e(j)=\operatorname{sgn}(a_0-b_0)z_{i,b,j,0}1_S(j).
$$
Here the Walsh row index $a$ is unrelated to $a_0$.

As in the [replacement argument](../hs-transcripts/single-defect.md#returning-only-a-mask),
choose coprime integers $P_0,Q_0$ with $2\le P_0\le2t$ so that
$$
 |2a_0 d-\Delta l|\le\lambda/(16t),\qquad |l|\le2t
       \quad\Longrightarrow\quad P_0d-Q_0l=0
$$
for integer $d,l$. Indeed any two such pairs have determinant of
absolute value at most $4t\,\operatorname{dist}(\theta,\mathbb Z)/(16t)<1$.
A nonzero pair has $l\ne0$ and $d/l$ cannot be an integer by the
definition of the distance. Take the reduced fraction $Q_0/P_0=d/l$,
or $1/2$ if no nonzero pair qualifies.

Use the replacement input $y=P_0v-Q_0e$. It is zero modulo $P_0$
off $S$ and equals $\pm Q_0$ modulo $P_0$ on $S$. If a replacement
product differs on a row, applying the implication to differences
of the products on $v,e$ gives real separation greater than
$\lambda/(16t)$ there. Indeed the second difference has magnitude
at most $2|S|$. Thus the deterministic transfer applies with
$E$ replaced by $32tE/\lambda$ in $h$, using the exact local task
of choosing any integer $y$ obeying these residues and returning its
product. The stated size condition ensures $pqt\le k/2$.

To compute the product on a desired integer vector $u$ modulo $P_0$,
expand its least nonnegative residues in binary. For each bit $j$
start with its set of ones, requesting a common residue $2^j$.
Call the local task on that set. Since $Q_0$ is invertible, multiply
the returned vector and product by a common integer to achieve the
desired residue on at least half the set, taking a majority of the
two possible orientations. The rest now require twice that residue,
and outside the set all contributions vanish modulo $P_0$. Recurse
on the remaining sites. At most $1+\lfloor\log_2 t\rfloor$ requests
per bit yield in total a vector $w\equiv u\bmod P_0$ with known
exact product. Replace $u$ by $(u-w)/P_0$, starting from $\mathbf1$.
Repeating $\lceil\log_{P_0}(2t+1)\rceil$ times costs
$O(\log_2^2(2t))$ requests in all, since each pass has
$\lceil\log_2 P_0\rceil$ bits. This proves the deterministic claim.

For example $a_0=3,b_0=5$ give $y=3v-e$ and true input $2y$.
On four positions requiring residue one, suppose the returned
residues are $(1,2,2,2)$. Doubling gives $(2,1,1,1)$ modulo three.
The next request is on the first position alone, with target two.
Either orientation there suffices after multiplying by one or two.

### A fixed-input probability bound for the replacement

Take $t=2^{8D}$ with $2^D$ lines of length $H=2^{7D}$ in the
same $D$ signed layers. We need the preceding fixed-input probability
bound on $J$ independent tables for all fixed $y$ with the given
residues, using a suitable half $S$. For even $P_0$ use the parity
proof unchanged, with the longer lines improving the type estimate
and replacing the line exponent $D$ by $7D$ in the two-draw bound.

For odd $P_0$ choose an odd prime $l\mid P_0$. Every prefix of the
signed layers is invertible modulo $l$ by invertibility of each
signed permutation and each two-point Walsh. There is a half $S$
such that with probability at least $1-2^{-\Omega(t)}$ over one
wiring, **every** input residue pattern on that half has at least
$t/64$ nonzero residues modulo $l$ at every prefix. To see this,
for each fixed wiring at most
$$
            (D+1)\binom{t}{t/64}3^{t/64}
$$
ternary patterns in $\{0,\pm Q_0\}^t$ can fail. Specify a prefix
and a set containing the output support. Its inverse subspace is
determined on $t/64$ pivot coordinates. Each such input determines
its own support since $Q_0$ is a unit. Divide by $\binom t{t/2}$
and average to get the claim. Condition the wiring of each table
independently on this good event.

Let $M_0$ be the smallest positive power of $l$ at least $2^D$.
Use symmetric line entropies modulo $M_0$. At every prefix the
alphabet size is at most $U=2^{2D+2}$. Indeed for $l\le2^D$ the
whole group fits. Otherwise $M_0=l$ and the residues are multiples
of $Q_0$ with coefficients in $[-2^D,2^D]$.

Set $\delta=1/128$. The [prime-group gain](../hs-transcripts/single-defect.md#exact-products-on-most-slices)
applies with nonzero mass replaced by **unit** mass. For a pair of
symmetric marginals with one having unit mass at least $\delta$ and
either entropy below $D/2$, the entropy of the sum exceeds the
average marginal entropy by at least $\nu-2I$, where $\nu>0$ is
absolute and $I$ is the pair mutual information. Indeed in the
[difference-set proof](../h-geometry/spread.md#an-entropy-gain-from-one-odd-input)
take the set of good translates with marginal mass at least
$1-\delta/4$ and translate errors at most $1/100$, possible if
all three mutual informations there are sufficiently small. Its
difference subgroup contains $2x$ for a unit $x$ by symmetry.
Since $M_0$ is odd this generates the entire group. Averaging
translates moves each law by at most $6/100$ in total variation,
giving entropy at least $0.94\log_2 M_0-1>D/2$, a contradiction.
The gain is always at least $-I$.

Work under the **unconditioned** joint wiring law on the $J$ tables
for the type and two-draw estimates. For fixed inputs let $H_i,Z_i$
be the average symmetric entropy and average matched pair divergence
at layer $i$, pooled across copies. The same type estimate gives
$$
 \mathbb E\,2^{(Jt/2)\sum_i Z_i}
    \le 2^{O(Jt D U^2\log_2(H+1)/H)}=2^{o(Jt)}.
$$
On good wirings at least fraction $\delta$ of pairs have one line of
unit mass at least $\delta$, since the overall unit fraction is at
least $2\delta$. When $H_i<\delta D/8$, fewer than fraction
$\delta/2$ of pairs have both entropies at least $D/2$. Hence
$H_{i+1}\ge H_i+\delta\nu/2-2Z_i$ below this threshold, and
$H_{i+1}\ge H_i-Z_i$ always. Except with probability
$2^{-\Omega(JtD)}$, $\sum_i Z_i$ is at most a sufficiently small
constant times $D$. Thus on good wirings outside this exception,
for $i\ge D/2$ either the threshold was reached with small subsequent
loss or the gains already sum to $\Omega(D)$. Empirical entropy
before reduction is at least $H_i-1$.

Apply the same two-draw estimate to the event of good wirings and
short exact recovery together. This gives probability at most
$2^{-\Omega(JtD)}$ under the original law, so also under the
conditioned law at a loss of at most $J$ bits. This proves the
required fixed-input bound.

Finally put $D=\lfloor(\log_2 g_*)/32\rfloor$ and
$h=\lceil C_\rho t m^2(1+32tE/\lambda)^2\rceil$. Then
$t\le g_*^{1/4}$ and $pqt=O_\rho(m^2(1+E/\lambda)^2 t^5\log_2(2t))=o(k)$.
Use concentration of the replacement product vectors in the
short-transcript argument. Each differing pair gives a real coin
of magnitude greater than $\lambda/(32t)$. The union is still
over just $2^n$ possible physical signings and the index sets,
independently of the size of $Q_0$. This proves the expected-cost
claim. At $b_0=3a_0$ the relation $d=l=1$ would force denominator
one, so the prescribed residue argument fails there.
