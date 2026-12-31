# Where a genuine Hadamard must change

Fix a raw sign Hadamard $A$ of order $d$. Give each physical cell a
list of at most $u$ unordered pairs of **distinct** indices in $[m]$.
For $W\subseteq[m]$ let $E(W)$ be the cells with at least one listed
pair wholly in $W$. Write $D(A,B)$ for the cells where $B$ differs
from $A$. Lists may be arbitrary, including empty lists.

The [pair construction](barrier.md#what-exact-orthogonality-rules-out)
asks whether arbitrary high-degree auxiliary functions could turn
on changes inside these cells while preserving exact orthogonality.
Here is an obstruction that uses **only the locations**. It allows
the alternative table to be chosen after the entire set $W$ is known.

## The uniform injection rules out every active set

First keep the [original random placement](barrier.md#choosing-one-placement-for-all-reports)
at a fixed center $A$. It injects $\binom m2$ pairs uniformly into
$n_*=d(d-q)$ cells, with $m\le d/(16\lceil\log_2 d\rceil^2)$ and
$q\le d/16$. Let $E_*$ be the **entire image** of this injection.
With probability tending to one,
$$
 \sup_{B\ne A}\ \frac{|D(A,B)\cap E_*|}{|D(A,B)|}=o(1),             \tag{*}
$$
where the supremum is over genuine sign Hadamards. Hence even a
single productive set chosen after the transcript is impossible
on these typical placements if changes must stay at pair positions.
This holds simultaneously with the spreading and near-orthogonality
estimates there, since each holds with probability tending to one.

For $s=rd\ge d$, the [cofactor bound](../kh-sprint-2026-12-19/h1/cofactors.md#bounds)
gives at most $\exp(Cr^2\log^2(2d/r))\le\exp(C's)$ alternatives at
distance $s$. Indeed $x\log^2(2/x)$ is bounded on $(0,1]$.
Distinct tables have distance at least $d$ by the same reference.
Any specified $\ell$ cells belong to the random image with
probability at most $\theta^\ell$, $\theta=\binom m2/n_*=o(1)$,
by sampling without replacement. For
$\lambda=1/\sqrt{\log(1/\theta)}$, a union bound for at least
$\lceil\lambda s\rceil$ covered discrepancies costs at most
$$
       \sum_{s=d}^{d^2}\exp(C's)\,2^s\theta^{\lambda s}=o(1).
$$
An empty image is immediate. For the [four-copy lift](barrier.md#keep-half-the-lines-on-each-axis-exactly-orthogonal)
the same argument applies at the fixed lifted center, even if
the changes in the copies need not match. Specifying $\ell$ cells
requires at least $\ell/4$ distinct private addresses, so replace
$\theta$ by $\theta^{1/4}$. In both cases keep the check columns
fixed as on the lower-bound transcript. If whole-column signs are
also allowed in the original table, undo them first. This bijection
preserves the difference positions relative to the correspondingly
signed center.

In particular, a public template and an unknown genuine input with
at most $Kd$ changes **outside** $E_*$ allow exact deterministic
identification in $O(dK\log^2(2d))$ probes for $K\ge1$, by the ball
argument below. Even a further hidden signed permutation of the
result on both axes gives the same probe bound. In any
radius-$rd$ ball with $r\ge1$, the corresponding ordered templates
lie in a radius-$(r+2K)d$ ball by (*), for large $d$. Their log count
is $O(\log^2(2d)+(r+2K)\log(2d))$ by the
[orbit estimate](../hs-transcripts/templates.md#a-sharper-count-inside-one-orbit).
For each template the log number within $2Kd$ is
$O(K^2\log^2(2d))$ by cofactors. For $r\ge K$ this bounds the total
log count by $O(rK\log^2(2d))$. For $r<K$ apply cofactors directly
at radius $rd$ for the same estimate. The claim follows by the
[local-count tree](../kh-sprint-2026-12-19/h1/local_tree.md).
The permutation here moves the allowed positions with the template.
These are probe bounds with free computation and no need to read the
placement. They hold for every placement satisfying (*).

## Exact recovery with a designated region and further unknown changes

There is a structural upper bound allowing adversarial placements
on a large part of the support. Let $A$ be a public template and
$U$ any public set of at most $Ld$ physical cells. The input $B$
is a genuine Hadamard, obtained from a hidden independently signed
permutation of the rows and columns of $A$ by changing

* any cells in $U$,
* any cells in the random image $E_*$ above, and
* at most $Kd$ further cells anywhere, $1\le K\le d$.

The regions here are in **physical coordinates after the
permutations**. There is one deterministic tree, given $A,U,L,K$,
using
$$
                    O\big((L^2+dK)\log^4(2d)\big)                  \tag{A}
$$
scalar input probes for **exact identification**. With probability
tending to one over the placement this tree works for every such
input, even if the permutation, changed cells and exceptions depend
on the placement. The tree need not know the placement. It also
works when the random region is omitted, with no probability
qualification. In particular a public region of $d^{3/2}$ cells,
the entire image of the random injection, and $d$ further changes
at unknown positions together allow near-linear reporting of **all**
sums. Public data specify a promise. There is no charge for
enumeration between probes or claim of a fast search for the tree.

### Comparing two candidates when the placement may differ

Put $l=\ln(2d)$, $M=L+K+l$ and $\Delta=l+M^2l^2/d$. We may assume
$L\le d/4096$, using the scan otherwise. Enlarge $U$ to $V$ by
adding every row or column with at least $d/16$ cells of $U$.
Then $|V|\le33Ld$. Outside those whole lines each line has at most
$d/8$ cells of $V$, since at most $16L$ whole lines were added
on either axis. Use subscripts $V,\bar V$ on distances to restrict
the cells counted.

Write $\mathcal O$ for the signed orbit of the template and
$\mathcal P$ for the genuine tables within $2Md$ of some member
of $\mathcal O$. The log sizes are at most $O(dl)$ and
$O(dl+M^2l^2)$, respectively, by counting permutations and using
cofactors. Call a placement good if it covers at most a quarter of
each of the following sets of discrepancies.

1. Between any $T\in\mathcal O$ and any genuine table at distance
   at least $dl$.
2. Between any two members of $\mathcal O$ **outside $V$**, when
   their distance outside $V$ is at least $dl$.
3. Between any two members of $\mathcal P$ at distance at least
   $d\Delta$.

For a fixed set of size $s$ the failure probability is at most
$2^s\theta^{s/4}=\exp(-\omega(s))$. For item 1 at each $s\ge dl$
there are at most $\exp(O(dl+s))$ choices by the count in (*).
For items 2 and 3 twice the corresponding log family sizes are
$O(dl)$ and $O(d\Delta)$. Thus a union bound gives goodness with
probability tending to one.

Use the family of all candidates permitted by **any** good
placement. Fix one such presentation per candidate $B$, with
template $T_B$. Item 1 implies $B\in\mathcal P$ since
$|D(B,T_B)|\le dl$ or $3|D(B,T_B)|/4\le(L+K)d$.
For any two candidates $B,C$ we have
$$
 \begin{aligned}
  \operatorname{dist}_{\bar V}(T_B,T_C)
    &\le 2\operatorname{dist}(B,C)+O((K+l)d),\\
  \operatorname{dist}(B,C)
    &\le 2\operatorname{dist}_V(B,C)+O((K+\Delta)d)
       \quad\text{if }T_B=T_C\text{ off }V .
 \end{aligned}                                                      \tag{B}
$$
For the first bound, above the threshold in item 2 at most half
the template discrepancies off $V$ are in the union of the two
random regions. The rest cost actual discrepancies or at most
$2Kd$ exceptions. For the second, above the threshold in item 3
at most half the actual discrepancies are in those regions. The
rest cost discrepancies inside $V$ or at most $2Kd$ exceptions.
This is why simultaneous control of **pairs** is necessary.

### Counting the possible templates off the designated region

The number of distinct restrictions of $\mathcal O$ to $\bar V$
within $rd$ of any reference on those cells has logarithm
$O(l^2+rl)$. Here is the modification of the
[signature proof](../hs-transcripts/templates.md#a-sharper-count-inside-one-orbit).
Sample $t=\lceil512l\rceil$ physical rows uniformly with replacement
for a particular target template $T$. For any column not removed
whole and any two distinct signed source columns, at least $3d/8$
physical rows distinguish them on available positions in that
column. Their full distance is at least $d/2$ after applying the
row action of $T$. By the binomial tail bound and a union over
at most $4d^3$ tests, all those distances in the sample are at
least $t/4$ with probability greater than $3/4$ for large $d$.
The expected number of sampled discrepancies from the reference
on available cells is at most $tr$. Thus some sample works with
at most $4tr$ discrepancies.

Encode the sampled indices and signed source row labels. Also
encode the indices and signed source labels of the at most $32r$
remaining columns with $t/8$ or more sample errors. Each other
remaining column has a unique signed source within strict distance
$t/8$ on its available sample slots. For each row not removed
whole, the signed source rows now have distances at least $3d/8$
on its available columns. List indices and signed source labels
for the at most $8r$ rows with at least $d/8$ errors there.
The rest decode by nearest distance, proving the count. No label
for a removed line is needed except when included in the sample.

### Charging the two kinds of uncertainty

At a node with $n\ge2$ survivors let $x=\ln n$ and let $\mu$ be the
largest minority probability at any cell for a uniform survivor.
Two independent draws have expected distance at most $2\mu d^2$,
and at most $66\mu Ld$ inside $V$. Thus some survivor has at least
half of all survivors within both $8\mu d^2$ in full and
$264\mu Ld$ inside $V$, by Markov and averaging. Call this half
the group. Also $\mu d\ge1/4$ by minimum distance.

The cofactor count on the group gives $x=O((\mu d)^2 l^2)$.
By the first line of (B) and the restriction count, the log number
of distinct template restrictions represented in the group is at
most $O(l^2+(\mu d+K+l)l)$. Within each restriction the group has
diameter $O((\mu L+K+\Delta)d)$ by the second line of (B). Another
cofactor count gives
$$
      x=O\big(\mu d l+(\mu L+K+\Delta)^2l^2\big).
$$
The constant factor two to pass from the group to all survivors
is absorbed in both estimates.

Probe a maximizing cell. Either branch decreases $x$ by at least
$\mu$. For $e=K+\Delta$, above a sufficiently large constant
times $e^2l^2$ the last bound forces
$\mu\gtrsim\min\{x/(dl),\sqrt x/(Ll)\}$, omitting the second term
at $L=0$. Thus while $x\in[y/2,y]$ in this range, at most
$O(dl+Ll\sqrt y)$ probes suffice. Start with
$y=O(dl+M^2l^2)$ from $\mathcal P$ and halve the scale. The sum
is $O(dl^2+Ll(\sqrt{dl}+Ml))$. Below that threshold use
$\mu\gtrsim\sqrt x/(dl)$ from the first count. Summing over the
remaining scales to $\ln 2$ costs $O(d\,e\,l^2)$. These bounds give
(A), since $M^2=O(L^2+dK)$ for large $d$. All probes of the unknown
table count. The choices are permitted by finite enumeration.

If the random region is omitted, take $M=L+K$ and $\Delta=0$.
Neither line of (B) needs a coverage threshold, so $K+l$ in
the first line can be replaced by $K$. The same proof now gives
$O((L^2+dK)\log^2(2d))$ probes deterministically.

## For arbitrary lists, a set on which all choices fail

Suppose $m=d^{1+o(1)}$, $1\le u=d^{o(1)}$, and
$$
       pm\longrightarrow\infty,\qquad p\le d^{-1/4-\epsilon}
$$
for fixed $0<\epsilon<1/4$. Give any graph of at most $m/(64p)$
forbidden pairs on the indices. For all sufficiently large $d$ there
exists an independent $W$ of size at least $pm/4$ such that for
**every genuine order-$d$ sign Hadamard $B$**
$$
         |D(A,B)\setminus E(W)|\ \ge\ |D(A,B)|/1024 .               \tag{1}
$$
In particular, $A$ is the only completion if all changes must occur
in $E(W)$. The same conclusion holds for every subset of $W$.
There is no bound on the degrees of the functions specifying the
changes, no requirement to use the same functions on different
subsets and no assumption about parity checks.

**At the scale of the lower-bound proposal.** Take
$R=d^{2/3+o(1)}$ and $p=8kR/m$ with fixed positive integer $k$.
Forbid all pairs listed on any prescribed
$\lfloor m^2/(512kuR)\rfloor$ probes. The theorem supplies $2kR$
indices avoiding every such pair. Divide them into $k$ groups of
$2R$. In each, any given binary linear code of codimension at most
$R$ has a word supported there of weight at least $R$. Indeed
shortening to the group leaves dimension at least $R$, so set $R$
independent coordinate projections to one. **Even these words and
all their unions can only give the original table** under the
location requirement. This contradicts the product separation
demanded in [the construction](barrier.md#choosing-one-placement-for-all-reports),
including for the all-ones input. In that construction the extra
check columns stay fixed on the chosen words.

**Probe cost with exceptions.** Suppose a reference $A$ is public
and the supplied genuine $B$ can differ arbitrarily within $E(W)$,
plus at most $Kd$ arbitrary discrepancies elsewhere, $K\ge1$. For
any $W$ satisfying (1), even if its identity is hidden, all of $B$
and thus all its exact row sums can be recovered in
$O(dK\log^2(2d))$ deterministic adaptive scalar probes. Indeed
$B$ is in the ball of radius $1024Kd$ about $A$. Apply the
[cofactor tree for a ball](../kh-sprint-2026-12-19/h1/cofactors.md#bounds),
or scan if the radius exceeds $d^2$. The same tree works for the
union over all such $W$. The count allows unbounded computation.
A reference read from a separate raw table could itself cost $d^2$.

For adversarial placements the quantifiers leave room for a lower
bound using **one specially chosen productive set** per transcript.
The theorem finds an unproductive set even among those avoiding
the probes. It gives
neither a list of probes eliminating every possible set nor an
unrestricted algorithm for [99% reporting](report.md) or
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Three tests on an allowed region

Put $H=A/\sqrt d$, and $\mathcal T Z=HZ^\top H$ on the space of
real $d$ by $d$ matrices with Frobenius norm. This is an orthogonal
involution with every coefficient of magnitude $1/d$. For a region
$E$ of cells let $P_E$ zero the entries outside it. Write $N_i$
for the columns allowed in row $i$ and $M_j$ for the rows allowed
in column $j$. Use operator norms unless a Frobenius subscript is
shown.

It suffices to find row and column sets $I,J$ with the following
properties, where $\delta=o(1)$.

1. $\|P_E\mathcal T P_E\|\le\delta$.
2. $\max_i\|H_{I,N_i}\|,\ \max_j\|H_{M_j,J}\|\le\delta$.
3. Outside $I$ each row has at most $\delta\sqrt d$ allowed entries.
   Outside $J$ the same holds for columns.

To see this let $X=(A-B)/(2\sqrt d)$ for a genuine $B\ne A$,
$Y=P_E X$, $Z=X-Y$, $s=\|X\|_F$ and $\eta=\|Z\|_F/s$.
Orthogonality of $H$ and $H-2X$ gives $\|X\|\le1$ and
$$
 2XX^\top=XH^\top+HX^\top,\qquad
 2X^\top X=X^\top H+H^\top X,\qquad
 2XX^\top H=X+\mathcal T X .                                      \tag{2}
$$
The last equality and test 1 give
$$
     2\|XX^\top\|_F^2
       =s^2+\langle X,\mathcal T X\rangle
       \ge (1-\delta-2\eta-\eta^2)s^2 .                             \tag{3}
$$
Thus a change almost entirely inside $E$ needs substantial fourth
power mass in its singular values.

Let $P,Q$ be the row and column coordinate projections onto $I,J$.
Write $X=U+V+L$ with
$$
 U=PX,\qquad V=(1-P)XQ,\qquad L=(1-P)X(1-Q).
$$
By the first equality in (2), then test 2 applied to each row of $Y$,
$$
 \|UU^\top\|_F\le\|PXH^\top P\|_F\le(\delta+\eta)s.
$$
Similarly $\|VV^\top\|_F=\|V^\top V\|_F\le\|QX^\top XQ\|_F
\le(\delta+\eta)s$, using monotonicity of the Frobenius norm on
positive semidefinite matrices in the positive semidefinite order.
For $L$ the part from $Y$ has operator norm at most $\delta$ by
test 3, since the maximum absolute row and column sums are at most
$\delta$. The part from $Z$ has Frobenius norm at most $\eta s$.
Splitting the second factor in $LL^\top$ and using $\|L\|\le1$
gives $\|LL^\top\|_F\le(\delta+\eta)s$.
Now $XX^\top\preceq3(UU^\top+VV^\top+LL^\top)$ by Cauchy–Schwarz.
Consequently
$$
                  \|XX^\top\|_F\le9(\delta+\eta)s .
$$
For $\eta\le1/32$ and sufficiently small $\delta$ this contradicts
(3), proving (1). The row and column tests handle concentrated
changes even when the [degree product condition](../kh-sprint-2026-12-19/h1/spectral.md)
on the whole region fails.

## Two sampling estimates

Throughout, select vertices independently with probability $p$.
We give the estimates to specify where independence is needed.
All dimensions and numbers of lists are polynomial in $d$.

* For nonnegative weights with sum $n$ and maximum $b$, their
  selected sum is $O(pn+b\log d)$ except with probability $d^{-C}$
  for any fixed $C$, with the implicit constant chosen accordingly.
  For $b>0$ apply exponential Markov after dividing by $b$, using
  $e^x\le1+(e-1)x$ on $[0,1]$.
* For a graph with nonnegative edge weights of sum $n$, maximum
  weighted degree $a$ and maximum edge weight $b$, the sum on the
  induced graph is
  $O((p^2n+pa+b)\log^3 d)$ with the same guarantee. Group edges by
  the first differing bit of their endpoint labels. Each of the
  $O(\log d)$ groups is bipartite. Expose one side. The weights
  now incident to the other side have total $O(pn+a\log d)$ and
  maximum $O(pa+b\log d)$ by the first estimate and a union bound.
  Apply the first estimate again on the other side and sum.

We also use the following block estimate. Partition the rows of a
fixed matrix $F$ into blocks $F_v$. Keep each block independently
with probability $p$, giving $F_*$. Then
$$
   \mathbb E\|F_*\|^2
   \ \lesssim\ p\|F\|^2+\log(2d)\max_v\|F_v\|^2.                     \tag{4}
$$
It holds for columns by transposition. For polynomially many
matrices with the **same selectors**, a maximum of squared norms
can be taken inside the expectation, using maxima on the right.
Stack the matrices on a block diagonal, grouping the blocks for
each selector.

Here is a proof. For symmetric matrices $Y_v$ of size $n$ and
independent fair signs $\xi_v$,
$$
 \mathbb E\left\|\sum_v \xi_v Y_v\right\|
 \lesssim \sqrt{\log(2n)}\,\left\|\sum_v Y_v^2\right\|^{1/2}.
$$
By Jensen this follows from the corresponding estimate with
independent standard Gaussians $g_v$, up to the factor
$1/\mathbb E|g_v|$, by conditioning on their signs. For
$G=\sum g_vY_v$ Gaussian integration by parts gives
$$
 \mathbb E\operatorname{tr}G^{2q}
   =\sum_v\sum_{l=0}^{2q-2}
       \mathbb E\operatorname{tr}(Y_vG^lY_vG^{2q-2-l})
   \le(2q-1)\left\|\sum_v Y_v^2\right\|
         \mathbb E\operatorname{tr}G^{2q-2}.
$$
In an eigenbasis of $G$ use weighted arithmetic-geometric means
on the absolute eigenvalue products, then symmetry of the squared
entries of $Y_v$. At $q=1$ the trace bound is immediate.
Iterate and take the $2q$-th root at $q=\lceil\log(2n)\rceil$.

For (4) put $B_v=F_v^\top F_v$, $b=\max_v\|B_v\|$, and
$S=\sum_v x_v B_v$ with independent Bernoulli selectors $x_v$.
Subtract an independent copy inside the norm to bound the expected
centered norm by Jensen. These differences can be independently
signed by symmetry. The triangle inequality then bounds the result
by twice the expected norm of $\sum_v\xi_v x_vB_v$. Conditional on
the selectors use $\sum_v x_v B_v^2\preceq bS$ in the sign estimate.
It follows that $a=\mathbb E\|S\|$ satisfies
$a\le p\|F\|^2+O(\sqrt{b\log(2d)\,a})$, which gives (4).

## Removing high multiplicities

An occurrence is one listed pair at one cell. Omit duplicates
within a list. Remove vertices in more than
$D=8ud^2/m=d^{1+o(1)}$ occurrences, along with their incident pairs.
At least $3m/4$ vertices remain by summing degrees. Temporarily
ignore pairs in more than $\beta=d^{3/4-\epsilon/2}$ occurrences.
Sample the remaining vertices with probability $p$, calling the
sample $S$. We work with the region $E$ allowed by $S$ using the
retained occurrences.

At the end we can delete an endpoint of each ignored pair or
forbidden pair contained in $S$. The expected number of such
pairs is at most
$$
         p^2ud^2/\beta+pm/64\le o(pm)+pm/64 .
$$
With probability tending to one $|S|\ge pm/2$ by the variance
bound. Thus by Markov there is probability bounded away from
zero of retaining at least $pm/4$ vertices. The resulting $W$
has $E(W)\subseteq E$ for the original lists. It suffices to prove
the three tests with probability tending to one for $E$.

Use the following scales.
$$
 t=d^{1/2-\epsilon/8},\qquad
 a=d^{3/4-\epsilon/3},\qquad b=d^{1/4-\epsilon/4}.
$$
For each vertex, the number of its occurrences with the **other**
endpoint selected is at most $a$ with high probability, simultaneously
for all vertices. Indeed this number is $O(pD+\beta\log d)$ by
the first sampling estimate. Also each physical row or column has
at most $a$ selected occurrences by the graph estimate with total
and maximum weighted degree at most $ud$, and edge weights at most
$\beta$. These events, and the scalar estimates below, can have
failure probability smaller than any fixed inverse polynomial.
We use this also when taking expectations of polynomially bounded
norms.

## Test 1 on the cells

Make a copy of each cell index for every retained occurrence there,
on both sides of $\mathcal T$. The resulting matrix has norm at most
$u$ since each duplication map has norm at most $\sqrt u$. Keep the
occurrences with both endpoints in $S$. The norm on these copies
dominates $\|P_E\mathcal T P_E\|$ by selecting one copy per allowed
cell.

First keep only entries whose two occurrence labels intersect.
This contribution has absolute row and column sums at most $2a/d$
on the event above. For the rest, independently color all vertices
uniformly with four colors. Restrict the left pair to have colors
$(1,2)$ and the right pair $(3,4)$, using increasing endpoint order
on each side. The contribution for disjoint labels is exactly
$4^4$ times the expectation of this submatrix padded by zeros.
It suffices to bound the expected norm for each fixed coloring.

Expose selection in colors 2 and 4. This leaves a matrix $F$ of
norm at most $u$, with rows grouped by the remaining color-1 vertex
and columns by the remaining color-3 vertex. Each block of rows or
columns has size at most $a$ except with arbitrarily small polynomial
failure probability, by the other-endpoint estimate above restricted
to those colors. Each intersection of a row and a column block has
norm at most $a/d$ by Frobenius. Keep the color-3 blocks, giving
$F'$. By (4) for columns, applied simultaneously to the row blocks,
$$
          \mathbb E\max_v\|F'_v\|^2
           \lesssim pu^2+(a/d)^2\log(2d).
$$
With $F'$ fixed the color-1 blocks are still selected independently.
Use (4) for rows and $\|F'\|\le u$. The expected squared norm is
$O(pu^2\log(2d)+(a/d)^2\log^2(2d))=o(1)$ on the good initial
exposure. On bad initial exposures the squared norm is at most
$u^2$. Averaging over colors now gives test 1 with probability
tending to one.

## Which rows and columns need test 2?

Work with rows. For row $i$ let $w_i(v,z)$ count its occurrences
of the pair $\{v,z\}$. Assign two kinds of witnesses to this row.

* Assign a singleton $\{v\}$ if
  $\sum_z w_i(v,z)> t/(p d^{\epsilon/8})$.
* Among pairs meeting no assigned singleton, assign $\{v,z\}$ if
  $w_i(v,z)>t/d^{\epsilon/16}$.

Put $i$ in $I$ if some witness for it is contained in $S$. Define
$J$ by transposing this prescription. Outside $I$, every selected
occurrence comes from the residual graph after removing the
singletons and assigned pairs. The graph estimate bounds the
number of such occurrences by
$$
 O\big((p^2ud+t/d^{\epsilon/8}+t/d^{\epsilon/16})\log^3 d\big)=o(t).
$$
This proves test 3 simultaneously on both axes.

We need two counts for witnesses. They concern the public lists
before sampling.

1. A fixed singleton witnesses at most $Dp d^{\epsilon/8}/t$ rows.
   For a fixed vertex $v$ the total number of pair witnesses
   incident to $v$, counted over all rows, is at most
   $D d^{\epsilon/16}/t$. Those with any one particular partner
   occur in at most $\beta d^{\epsilon/16}/t$ rows. Thus, if the
   other endpoints are selected, the number of witness occurrences
   involving $v$ and having the other endpoint selected, plus
   all its singleton occurrences, is at most
   $$
    O\left(\frac{Dp d^{\epsilon/8}
                +\beta d^{\epsilon/16}\log d}{t}\right)\le b          \tag{5}
   $$
   simultaneously for every $v$ with high probability. The two
   terms before logs have exponents at most $1/4-3\epsilon/4+o(1)$
   and $1/4-5\epsilon/16$. In particular each particular witness,
   singleton or pair, occurs in at most $b$ rows deterministically.
2. At a fixed row $i$ the numbers of singleton and pair witnesses
   are at most $2ud p d^{\epsilon/8}/t$ and $ud d^{\epsilon/16}/t$
   respectively. Each listed occurrence contributes two endpoint
   degrees but only one edge. The unweighted degree in the pair witness graph
   is at most $1/(p d^{\epsilon/16})$, since these pairs avoid the
   singleton witnesses. Count all singletons and all pairs with
   at least one selected endpoint by summing the degrees at selected
   vertices. The first sampling estimate gives a simultaneous
   upper bound
   $$
    h=O\left(\frac{ud p d^{\epsilon/8}}t+
                     \frac{\log d}{p d^{\epsilon/16}}\right),
                   \qquad p u h=o(1).                              \tag{6}
   $$
   The two different witness cutoffs ensure the second term is
   small enough after multiplication by $p u$.

Both estimates hold when the selected vertices are restricted to
any one fixed color class.

## Test 2 on the lines

For a fixed row $i$ form a matrix from $H$ as follows.
Its rows are copies of the physical rows indexed by their selected
witness occurrences $f$. Its columns are copies of the physical
columns indexed by the selected guard occurrences $g$ in row $i$.
The labels $f,g$ here mean their endpoint sets. This matrix dominates
$\|H_{I,N_i}\|$ in norm, again by retaining one copy of each index.
We estimate the maximum over $i$.

Entries with $f\subseteq g$ have at most $3b$ copies in each
column since $g$ has only three nonempty subsets. There are at
most $a$ columns. This contribution has norm at most
$\sqrt{3ab/d}=o(1)$ with high probability.

For $f\not\subseteq g$ color all vertices red or blue independently
and fairly. Keep row copies with exactly one red endpoint and
column copies with both endpoints blue. The probability of retention
of an entry is $1/8$ whenever $f\not\subseteq g$, and zero otherwise.
Indeed for a singleton the extra vertex must be red. For a pair
meeting $g$ in one vertex its other vertex must be red. For a
disjoint pair there are two choices for the red vertex out of four
colorings. Thus the remaining matrix is eight times the average of
these padded submatrices.

Fix the colors and expose selection on blue vertices. We now have
at most $a$ column copies per matrix. Group the potential row copies
by their unique red vertex. For these copies any required blue
vertex must already be selected. By (5) every group has size at most
$b$, and by (6) the multiplicity of each physical row before red
selection is at most $h$. All these bounds hold outside an event of
arbitrarily small polynomial probability. Each physical column has
multiplicity at most $u$. Before red selection the squared norms are
therefore at most $hu$ by orthogonality of $H$. Each row block has
squared norm at most $ab/d$ by Frobenius. Applying (4) with the
common red selectors bounds the expected maximum squared norm after
red selection by
$$
             O(p h u+(ab/d)\log(2d))=o(1)
$$
on the good blue exposures. The polynomially bounded cost on bad
exposures is negligible. Take the expectation over colors, then
apply the same argument to $H^\top$. This proves test 2 with
probability tending to one. For instance $p h u\le d^{-\epsilon/16+o(1)}$
and $ab/d=d^{-7\epsilon/12}$, so by Markov the tests can use
$\delta=d^{-\epsilon/64}$. Together the three tests prove (1).

## A four-row check and the remaining question

Take binary-ordered Walsh of order four and allow the first two
rows on columns 0 and 1. Every genuine change has at least half
its cells outside that square. Moving column 1 to column 2 allows
an entire switch inside it. In the first square the two rows are
orthogonal on the allowed positions. In the second they coincide
and sum to zero there against each outside row. Flipping the square
therefore preserves all inner products. Both regions can be activated
by a single pair, illustrating why (1) cannot be asserted for each
prescribed $W$ without further assumptions.

~~~sh
python3 -B - <<'PY'
from itertools import combinations, product
from fractions import Fraction
A = [tuple((-1)**bin(i&j).count('1') for j in range(4)) for i in range(4)]
for C in [(0,1),(0,2)]:
    hits, spill = [], Fraction(1)
    for B in product(list(product([-1,1],repeat=4)),repeat=4):
        if any(sum(x*y for x,y in zip(r,s)) for r,s in combinations(B,2)):
            continue
        D = {(i,j) for i,j in product(range(4),repeat=2) if A[i][j]!=B[i][j]}
        if not D: continue
        Z = D-set(product(range(2),C))
        spill = min(spill,Fraction(len(Z),len(D)))
        if not Z: hits.append(tuple(map(sum,B)))
    print(C,spill,hits)
PY
~~~

The output is $\texttt{(0, 1) 1/2 []}$ and
$\texttt{(0, 2) 0 [(0, -4, 0, 0)]}$. The exhaustive check concerns
the small example. The asymptotic estimates are proved above.

The [alignment reduction](align.md#exact-products-at-smaller-amplification)
would turn a super-near-linear lower bound for exact sums into one
for mask selection. Can the exceptional active sets failing the
three tests support enough **actual** changes to evade every
near-linear list of probes at one center?
