# Several extra output axes at the supplied width

**Supported in the conditional ternary model.** This internal Codex check covers
[the construction and lower bound](../../axes/two-extra/README.md) at SHA-256
`34452c28c7456661c63ead9b4268b14263af1d7fdb0ab61efa49bb02d4d2bb20`
and [its manifest](../../axes/two-extra/SHA256SUMS) at
`f626d95d5cbd2cabfc48f3cfd4038df0d116e698a83043622ff0f0d795aaa94f`.
All input hashes and the three replay lines matched.

## The same gauge and draw serve both products

For integer $Z$ of mean $t$, $\mathbb E Z^2\ge\mathbb E|Z|\ge|t|$.
At $|t|\le1$ equality requires adjacent outputs, including exact zeros.
Summing and using the nuclear triangle inequality gives $D_i\ge F_i\ge N_i$.
The second floor excludes $H<N_2$. Otherwise its singular axes witness
feasibility of the compact outer optimization.

For $p=m$ set $h=a$ and take the whole oriented weight image.
For a [sufficient reduced width](../../axes/finite-width.md#why-these-widths-suffice-for-the-converse)
$r\le p\le m$ only a minimizing orientation needs to fit. Extend its
joint image inside those $p$ coordinates to $h=\min(a,p)$ directions.
The unused part of $L$ can map an orthonormal completion in the original
weight image onto the additional directions and then through dimension $a$.
At maximal determinant pivots each coefficient of $M$ is a signed minor
ratio of magnitude at most one.

For $d=p-h>0$ a column of $T$ has length at most its own task operator
norm. At $ds\le1$ this gives the [one-row lemma](../../axes/hyperplane/cuts.md)
its full squared-length test on $Y=dT_0$ and each row of $M$.
More generally, conditional on selecting $j$, (2) puts $M_jQ/p_j$
in range and tests every column $y=Q^{-1}t$ with this row.
The lemma fixes the same private means $y$ for every $j$ and gives the
selected product mean $M_jt/p_j$. Off selection the row vanishes.
All nonzero conditional signs agree with the unconditional ones.
Multiplication of a private label by its independent pivot bit gives
mean $\alpha_\ell y_\ell=t_\ell$. Thus both factors and the product
have their specified means and adjacent support. Uniform $p_j=\alpha_\ell=1/d$
recovers the norm test. In (2), $u_\ell\ge|M_{j\ell}|/p_j$ is convex
on positive probabilities, and the squared test sums weighted squares
and inverse squares. Increasing feasible $\alpha_\ell$ only helps.

The core has weight image of dimension $h$ and input row space exactly
$\operatorname{row}T$, even for $r<h$. After the two zero-paired
completions it uses $h+(a-h)+(b-r)\le k$ slots by rank-nullity on
$A|_{\operatorname{im}B}$. For $A'=LA$ and the privately turned $B'$,
the map $Yv\mapsto B'v$ is well-defined and invertible on the images.
It intertwines $X,A'$ by equality of products. Extend on their kernels
agreeing on the intersection, then match lifts of a complement of
$\operatorname{im}T$ in $\operatorname{im}A'$. This yields one invertible
$G$ with $A'G=X$ and $GY=B'$. Empty cores and the $d=0$ identity lift
use the same completions. The selection stays inside the encoder.
Only the fixed $2k(m+n)$ bits are decoded. Thus (1) is attained at
every feasible ceiling under $ds\le1$. For $p=m$ every outer orientation
attains its own entrywise bounds.

Transposition interchanges the image and row completions. Split private
columns after transposing the words back. The test uses whole rows of
$T$ when $d=n-b>0$, or $d=w-r>0$ for a rank core on $w$ active columns.
The joint operator bound $d\|C\|_{\rm op}\le1$ ensures these lengths
are at most $1/d$ in every orientation.
Two copies of a unit column give a row of length $\sqrt2$ in aligned axes.
Separate unit bounds alone therefore miss this test.

## Why copies cannot share the last coordinate

At $H=N_2$ a dual contraction must have a matching unit sign at every
nonzero entry of $T_2$. Its unit row and column bounds force a partial
matching. Distinct positive singular values pin all $10d$ top lines.
The incidence Gram $5I-\mathbf1\mathbf1^\top$ gives rank $4$ per bottom
copy and operator norm $\sqrt5$. Thus $k=14d$ suffices and is minimal,
and both task norms are at most $1/d$.

For $H_0=JD_d$, expand $H_0=(H_0R)R^\top$ by columns. Column $j$ of
$H_0R$ has absolute sum at most $5\sqrt d$. Multiplying by the excess
$\|R_{:j}\|_1-1\ge0$ and summing bounds the possible saving from mixing
by $5\sqrt d\,v(\|R\|_{1,e}-10d)$. The top cost increases at the
strictly larger coefficient $u$. Hence a signed permutation minimizes
for each $J$. The [simplex bound](../../axes/simplex-price.md) gives
at least $20$ per copy, attained by inclusion.

For a copy below $401/20$, the row lengths sum to less than $9/2$ and
their squares sum to four. For $q\ge6$ positive lengths the minimum
$l$ therefore satisfies $(q-9/2)l<1/2$ by summing
$(1-x)(x-l)\ge0$. The projected unit normal $n$ at that row has
$n_j=c=\sqrt{1-l^2}>1/2$. Reflection deletes the row and adds multiples
$-n_i/(1+c)$ of it elsewhere. Their absolute sum is at most
$\sqrt{q-1}\,l/(1+c)<1/2$ by Cauchy–Schwarz and
$$
 9(2q-9)^2-16(q-1)=1+92(q-6)+36(q-6)^2>0.
$$
The surviving vectors move by at most $l/2$ in total and edge cost
drops by at least $\sqrt{20}\,l/2$ by the row bound. Discard any new
zero rows. Four rows would contradict [the $401/20$ bound](../../axes/two-product-obstruction.md).
At five rows a length at most $4/5$ also permits deletion with coefficient
sum at most one. Thus five survivors exceed $4/5$. Total movement is
below $1/(20\sqrt{20})$ since cost stays at least $20$. Each original
survivor exceeded $1/\sqrt2$. The combined isometry has squared row
lengths at most one, so those five positions per copy are disjoint.

With fewer than $15d$ active common coordinates the first loss at
the second floor rises by at least $v/20$. Restricted rotations form a
finite union of compact sets, one per allowed support. The unrestricted
price can only fall as the ceiling increases. A sequence of ceilings
decreasing to the floor with vanishing gap would have a subsequence
of restricted rotations contradicting this bound in the limit. This
gives a positive interval without specifying its length.

## Controls and scope

The [independent checks](check.py) use no source sampler. One supplied
pair has $(m,k,n_1,n_2)=(6,4,2,3)$ and $(a,b,r)=(3,3,2)$.
Take $M$ with rows $(1,1,0),(1,-1,0),(0,0,1)$. The third column has
first two pivots $1/9,1/9$. With deterministic weight at these axes,
adjacent outputs require equal binary draws with sum at most one,
forcing both to vanish. Selecting the sum row permits disjoint draws.
Selecting the difference row permits equal draws. The probability
triples $(1,1,1)/3$ and $(2,2,1)/5$ give
30 and 36 atoms, both attaining $(65/81,76/81)$ at these axes for 88 bits.
The checks include a common shear, three outer turns, transposed words,
the four-row interpolation constants, a seven-row reflection example
and two mixed copies. At $d=2$ the 3920-bit endpoint is
$(125435/32768,553/160)$ with compressed gap at least $1/10240$.

For [revised GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
this supports the converse and attaining program for correlated rounding
and factor reuse under the stated tests. The sender sees both inputs.
Free deterministic transforms may change with the ceiling. The result
leaves the continuous optimization, general unit-scale attainment,
priced transforms, clipping, vector and nested-lattice quantizers open.

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
for d in "$x/axes/two-extra" "$x/reviews/multiple-axes"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
