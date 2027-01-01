# Signing from individual averages of row products

For a raw sign Hadamard $A$ of order $d=2^n\ge2$, allow one exact observation
$$
          M(S)=\frac1d\sum_p\prod_{j\in S}A_{pj}
$$
per query, for any even subset of columns $S$. Repetitions cancel. This
is invariant under reordering and negating rows. Count adaptive queries
of a deterministic algorithm, with free computation between them and no
other access to $A$. Identification here means recovering the unordered
row lines, since these observations cannot distinguish their order or
signs.

* Through degree two the answers are fixed by orthogonality. Degree
  four identifies the row lines of **every** Hadamard if all entries
  are available.
* On signed, permuted Walsh, one flat input needs $\Theta(d^2)$
  queries for the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
  The lower bound allows arbitrary orders. Quartics alone attain the
  upper bound and suffice for identification. Even an unsigned column
  permutation requires quadratic cost.
* A successful flat-input transcript on signed Walsh can leave many
  completions, but their log count is at most
  $O(\sqrt d\,\log^{5/2}d)$. We give a signing algorithm leaving
  log count $\Omega(\sqrt d\,\log^{3/2}d)$.

These are bounds for **individual** averages. A labelled row product,
a contraction combining many entries in one reply, and a raw scalar
probe are different operations. In fact [raw pivots](../h-geometry/pairs.md#three-completions-of-ten-columns)
learn the hidden Walsh coordinates in $O(d\log d)$ reads. Thus the
quadratic bound does not transfer to unrestricted HS.

## The order of the observation

For $h_p=A[p,:]/\sqrt d$ and a unit vector $v$,
$$
       \sum_p\langle h_p,v\rangle^4
        \le \left(\sum_p\langle h_p,v\rangle^2\right)^2=1 .
$$
Equality holds exactly on the row lines. Expanding the left side
uses only the moments of sizes zero, two and four. This proves
identifiability without an efficient tensor reconstruction assumption.
If row labels are retained instead, the degree-two products
$A_{p0}A_{pj}$ already give a representative of each line.

At order eight use binary labels $0,\ldots,7$ on Walsh. Exchanging
columns 3 and 4 changes $M(\{0,1,2,3\})$ from one to zero, preserving
all pair averages. On the flat input the mask $(+,+,+,+,-,-,-,-)$
has raw peak eight before the exchange and four after, on opposite
sides of $\sqrt{16\ln32}$. This checks a particular mask.

## How many independent relations can a search find?

Write $G=\mathbb F_2^n$ and, up to signed row permutation,
$$
 A_{pj}=\sigma_j(-1)^{p\cdot\pi_j},\qquad
 M(S)=1_{\{\sum_{j\in S}\pi_j=0\}}\prod_{j\in S}\sigma_j ,
$$
where $\pi$ is a bijection onto $G$. Call a nonzero answer a hit.
Use binary incidence vectors for the sets. Let $R$ be the rank over
$\mathbb F_2$ of the hit vectors.

Run the search with $\sigma_j=1$ and a uniform permutation. With at
most $Q$ queries, for $1\le r\le d$,
$$
         \Pr[R\ge r]\le {Q\choose r}\frac1{r!}
                        \le \left(\frac{e^2 Q}{r^2}\right)^r .       \tag{1}
$$
Indeed the times of the first $r$ rank increases determine the run
through the last such increase. A query in the span of earlier hits
must hit. Every other query misses unless its time is specified.
For each possible schedule, the $r$ resulting independent equations
on labels have $r$ pivot columns. Assigning distinct labels to the
other $d-r$ columns in $d!/r!$ ways fixes the pivot labels uniquely.
Equivalently, conditional on those assignments there are $r!$ ways
to complete a permutation and at most one works.

## Even a single flat mask needs quadratic cost

Take one bank vector $\mathbf1$, so the permitted raw peak is
$B=\sqrt{2d\ln(4d)}=o(d)$. If $Q\le d^2/2^{14}$, (1) gives a run
with $R<d/16$ for sufficiently large $d$. In the signed family we
can change the column signs by any binary vector orthogonal to all
hits, interpreting a one as a negation. Misses remain zero. We can
therefore match the returned mask on every nonpivot coordinate and
solve for the $R$ pivots. Row zero then has response at least $d-2R$,
too large.

The same argument on a fixed indicator of a support of size $a$ gives
raw peak at least $a-2R$. In particular a fixed bank of $m$ vectors
containing one such input with $a=\Omega(d)$ has a quadratic lower
bound when $\ln(4md)=o(d)$. Use (1) with $r=\lceil a/4\rceil$ and
$Q<r^2/e^2$, since the allowed peak is $\sqrt{2a\ln(4md)}=o(a)$.
The other inputs can be arbitrary.
For $a\le 2\ln(4md)$ the indicator alone needs no observations by
the triangle inequality.

### Removing the unknown column signs

Now promise the unsigned table $A_{pj}=(-1)^{p\cdot\pi_j}$ and
allow odd sets too. Formula
(1) still holds. Fix the low-rank run and write $s$ for the returned
mask. The constant row requires $|\sum_j s_j|\le B$.

For $\Delta\in G$ nonzero, pair columns whose labels differ by
$\Delta$. Swap the two labels independently in any of these pairs.
Each queried label sum changes by $\Delta$ times a binary linear
form in the swap bits. Only sums originally zero or $\Delta$ could
change hit status. Keep each such form zero. If $q_\Delta$ queries
had sum $\Delta$, this costs at most $R+q_\Delta$ independent
equations, since passing from set vectors to forms is linear.

Let $D_\Delta$ count pairs with different mask signs. Choose a
character $p$ with $p\cdot\Delta=1$. The equal-sign pairs contribute
zero, and the others contribute $2$ or $-2$ as chosen by the swap.
Make every nonpivot contribution nonnegative, then solve the
equations on the pivots. Correctness on this new permutation requires
$$
               B\ge 2D_\Delta-4(R+q_\Delta).
$$
The inequality also holds at zero with $D_0=q_0=0$. Every unordered
pair occurs once as $\Delta$ varies, so
$\sum_\Delta D_\Delta=(d^2-(\sum_j s_j)^2)/4$.
Averaging gives
$$
             B\ge\frac{d^2-B^2}{2d}-4(R+Q/d),
$$
impossible with these bounds for large $d$.

## A matching quartic search

Give one column label zero by translating all labels. Take successive
independent labels as binary unit vectors by a change of basis. Both
choices preserve the unordered row lines. We can also set the signs
of the origin and these basis columns to $+1$ by multiplying the
column signs by an affine character, which reorders and possibly
negates the rows.

Suppose we know the columns and normalized signs of a whole subspace,
initially just the origin $o$. Pick any column $b$ outside. For every
nonzero old label at column $x$, scan outside columns $y\ne b$ for
the unique hit on $\{o,b,x,y\}$. This gives the column at the sum of
the labels of $b$ and $x$. Its normalized sign is the reply times the
sign at $x$. This doubles the subspace. At most $d$ queries per
added column suffice. The resulting representative allows
[Walsh selection](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md)
for every bank with no further queries.

## How much can a successful transcript leave unknown?

Return to the signed family and one flat input. Fix **any** successful
leaf and a compatible $(\pi,\sigma)$. Let $W$ be the binary
orthogonal complement of the hit span, of dimension $k=d-R$.
Every $w\in W$ can flip the column signs without changing a reply.
Also each bit of the label array is in $W$, so the $d$ coordinate
functionals on $W$ are distinct. Evenness of all queried sets puts
the all-ones word in $W$, so none of these functionals is zero.

Choose $k$ of them as a basis. The corresponding flip signs
$(-1)^{w_j}$ can be assigned freely. Each other flip sign is a
product of at least two different basis signs. Draw the basis signs
independently with means $t s_j\sigma_j$ for $-1\le t\le1$.
The expected signed response at row zero is a polynomial
$$
             f(t)=kt+\sum_{\ell\ge2}c_\ell t^\ell,\qquad
             \sum_\ell |c_\ell|\le d,\qquad |f(t)|\le B .
$$
The last bound holds because every outcome keeps the transcript.
Truncate at degree $n=\log_2 d$, obtaining $P$. On $[-1/2,1/2]$
the discarded tail costs at most one. Thus
$$
                k=P'(0)\le 2n(B+1).
$$
Indeed $T(\theta)=P(\sin(\theta)/2)$ has trigonometric degree at
most $n$ and $T'(0)=k/2$. If $T'(0)>n(B+1)$, take
$B+1<C<T'(0)/n$ and a sinusoid $C\sin(n\theta+\phi)$ matching
$T(0)$ and increasing there. The difference changes sign between
each consecutive pair of sinusoid extrema. In the interval containing
zero it crosses in the opposite direction at zero, forcing two
additional roots. A nonzero trigonometric polynomial of degree $n$
has at most $2n$ roots per period, by multiplying by $e^{in\theta}$
and using the polynomial root bound.

The same $W$ contains each of the $n$ label bits of **every**
compatible permutation. For each permutation the signs have at most
$2^k$ choices by the hit equations. This leaves at most $(2d)^k$
possible unordered systems, proving the log-count bound. This counts
possibilities and gives no efficient decoder for a given transcript.

### Leaving genuine ambiguity

Ignore $h=\lfloor(B-\sqrt{2d})/2\rfloor$ columns. We can recover the
remaining labelled points and signs up to the same normalizations
using $O(d^2)$ even queries of unrestricted order on those columns
alone. Starting at one visible origin, process each other visible
column in turn. Test its label against every sum of a subset of the
current basis labels, including the origin in the query if needed
for even parity. A hit supplies both the coordinates and normalized
sign. If none hits, add this column to the basis with positive sign.
There are at most $d$ tests per column.

Complete the labels and signs arbitrarily. On the resulting Walsh
representative cancel the column signs and use the mask
$(-1)^{\sum_{j=1}^{\lfloor n/2\rfloor} z_{2j-1}z_{2j}}$ on binary
labels $z$. Each paired-bit Walsh transform has magnitudes two and
an unpaired bit contributes at most two. Hence the peak is at most
$\sqrt{2d}$. Every other completion changes any response by at most
$2h$, so the same physical mask passes.

For large $d$, the visible columns number more than $d/2$. They
distinguish all rows even up to sign, since different rows agree in
exactly half their positions. Keeping those columns fixed, the $2^h h!$
ways to fill the ignored ones therefore give distinct systems of row
lines with the same replies. Their log count is
$\Omega(\sqrt d\,\log^{3/2}d)$. Signing can precede exact identification
in this model even though the worst-case query orders agree.
