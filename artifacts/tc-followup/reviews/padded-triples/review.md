# Three-wise rounding after zero padding

**Supported.** For each fixed source and choice of outer axes, a single joint encoder
achieves both entrywise integer floors to within $O(k^{-1/2})$ at sufficiently
large width $k$. Every set of up to three scalar fields has its exact product law
conditional on the fixed design. At the lowest second ceiling the first infimum
equals the deterministic orientation value, with the second loss exactly at that
ceiling throughout the approximating sequence. This internal review checked the
proof at SHA-256
`fefc39eace0dd866f04f9ba258b40a8391a659ba0904404c6fe34c379dc44717`
and reproduced the source transcript at all six widths.
[Proof](../../axes/padded-triples/README.md) · [Source manifest](../../axes/padded-triples/SHA256SUMS)

## Independence across slots and channels

Condition on the counts in every original channel. Let $H_i$ be the set of hit slots
of type $i$, $N_i=|H_i|$ and $J_{ij}=|H_i\cap H_j|$, with the same convention for
triples. Under a uniform shuffle of slots, the probability of a hit pattern at $s$
different slots is its number of injective placements divided by $(L)_s$. For
types $i,j,u$ in three different slots the numerator is
$$
N_iN_jN_u-N_iJ_{ju}-N_jJ_{iu}-N_uJ_{ij}+2J_{iju}.
$$
If $i,j$ share a slot and $u$ has another, the numerator is
$J_{ij}N_u-J_{iju}$. Identifying equal sets gives $J_{ii}=N_i$ and
$J_{iij}=J_{ij}$ for repeated types at separate slots. These counts are affine in
the random intersections once $N$ is fixed, so matching their conditional means
suffices.

Across two channels the singleton has conditional hit probability $N_u/L$ for
every filling. Independent shuffles therefore factor this probability out of the
average for the other channel. With three channels every group supplies a
singleton. The reference law is thus independent uniform subsets of the given
sizes. A type used at $d$ distinct slots contributes $(N_i)_d/(L)_d$. Independent
count laws matching the first three factorial moments turn the averaged product
into the product of the scalar hit probabilities. Inclusion and exclusion supplies
every zero-hit pattern. Fixed signs and deterministic fields preserve those laws.

At fixed counts the conditional product mean at one output is the signed sum of
$N_iN_j/L$ across its channels. Averaging over the counts gives the required
product mean $t$ for the fixed design. The count vector is private encoder
randomness.

## Error bound

For a type of fixed magnitude $c>0$, let $\mu=c\sqrt L$. The two exterior nodes
in the cubic interpolation law have offsets $\pm\mu/2+O(1)$. Their denominators
have signed leading terms $\pm\mu^3/4$ and their numerators have matching signed
terms $\pm\mu^2/2$. Thus each mass is $2/\mu+O(\mu^{-2})$. The interior offsets
$-a,b$ satisfy $1\le a,b\le2$. Normalization and the centered first moment then
give interior masses $b/(a+b)+O(1/\mu)$ and $a/(a+b)+O(1/\mu)$. This proves
eventual positivity, $\mathbb E|N_i-\mu|=O(1)$ and uniform upper and lower
multiples of $\sqrt L$ on the support.

The probability of any exceptional triple is $O(L^{-1/2})$ in total for every
supported count vector. On the ordinary event each pair mean is nonnegative,
since its numerator is $q_{ij}(1-\sum_{u\ne i,j}N_u/L)$. It differs from
$q_{ij}=N_iN_j/L$ by $O(L^{-1/2})$ uniformly. Each type has a bounded number
of pair hits to pay for and the total number of hits in a channel is $O(\sqrt L)$.
Both the pairs and the remaining singletons therefore fit. Signed prefix rounding
gives adjacent counts for each pair and an adjacent output at the final signed
mean, including when the prefix decreases through an integer.

The absolute deviation bound gives $\mathbb E|q_{ij}-c_ic_j|=O(L^{-1/2})$.
The second moment of adjacent rounding is piecewise linear on the bounded range
of the signed sums and equals $|t|$ at the true entry $|t|\le1$. Its Lipschitz
bound controls the ordinary event. Exceptional outputs have bounded second moment.
The resulting excess in each task is $O(L^{-1/2})$ and is nonnegative by the
integer bound. A group orthogonal matrix $Q$ with $Qe_1=\mathbf1/\sqrt L$ gives
the required copies by acting as $Q^\top$ on the weight and $Q$ on the private
factor. The original width $h$ is fixed, so $k=hL+O(h)$ gives the stated rate.
The constants and the threshold width can depend on the source and axes.

## Exact ceiling and closure

At the minimum second ceiling $N_2$, saturation of the nuclear dual forces at most
one nonzero per row and column of $T_2$. Each active second column spans its
coordinate axis. Their span $E$ lies in $\operatorname{im}T$ and has dimension
$d=\operatorname{rank}T_2$. Writing $P$ for its coordinate projection, the
residual $(I-P)T$ has rank $r-d$, with $r=\operatorname{rank}T$, and has zero
second block. Use the $d$ unit axes to copy the active rows of $T$, then use a
rank factorization for the residual. Together their private rows span
$\operatorname{row}T$, and their weight columns span $\operatorname{im}T$.
For source ranks $a,b$ the zero-paired completions require $a-r$ and $b-r$
further slots. They fit because $b-r=\dim(\operatorname{im}B\cap\ker A)\le h-a$.
The product, weight image and private row space identify the padded gauge orbit.
[Nuclear equality](../../../tc-overnight/shared/theory/nuclear-axes.md) · [Orbit criterion](../../axes/network-width/README.md#contract-and-orbit)

The copied rows round independently and contribute exactly their entrywise floor
in both tasks. Replication is confined to the residual and its inputs for the
second task stay zero. Drawing any completion fields independently preserves the
law through order three. This also covers $d=0$ and $d=r$. Choosing a minimizer
of $F_1$ on the compact set where $F_2=N_2$ proves the endpoint formula.
For the original five-vertex rank-14 source, zero padding preserves both exterior
ranks. The prior rank obstruction applies at every finite width. The endpoint
infimum there is $10875/4096$ at $N_2=495/256$, and every finite width has a
positive gap. [Five-vertex result](../../axes/dependence/README.md#the-980-bit-case) · [Review of that revision](../independence/review.md)

With surplus budget allowed, the closure across widths is exactly the compact
image of the orientations under $(F_1,F_2)$ plus the closed nonnegative quadrant.
The integer floors give the inclusion in that set and fixed-axis convergence
gives its reverse. For a finite-width infimum under a ceiling $B>N_2$, write
$f(B)=\min_{F_2\le B} F_1$. Any axis with strict slack can pay for its
approximation. This bounds the infimum between $f(B)$ and $f(B^-)$ and gives
equality at left-continuity points. A possible jump at an intermediate ceiling
remains open.

## Independent checks and scope

The exact replay builds physical slot sets for three groups with four uneven
counts each. A shared uniform draw couples all ordinary placements. For each of
29 filling states it directly counts individual injective placements in the realized
sets. All 700 classes of up to three physical fields agree with the independent
uniform-subset reference, including repeated types and fields spanning three
groups. A separate calculation solves the four factorial-moment equations by
elimination for 22 additional count laws, including means on either side of an
integer.

For the source example put $q_x=ab/L$, $q_y=ac/L$, $r=abc/L^2$ in one group and
use primes for the other group. After averaging, the two excesses simplify to
$$
\mathbb E\bigl[|q_x-r-q'_x+r'|+r+r'\bigr],
\qquad 2\mathbb E(q_y+q'_y-1)_+.
$$
The check verifies the adjacent intervals needed for these formulas throughout the
support and recovers every reported exact fraction. Four-wise independence forces
the product indicators in distinct channels of an output to be pairwise
independent. At these replicated centers, both variances therefore equal
$\tfrac12(1-\tfrac1{4L})$. Optimizing the gauge poses a separate four-wise question.
A second exact example starts from a sheared source with both space completions
and checks all 32 private draws. It gives $D_1=79/72$ and $D_2=N_2=1/4$.
[Independent check](check.py) · [Transcript](check.txt)

For OP4 the conclusion concerns one shared rounded weight, a joint sender,
deterministic free real axes, arbitrary real-probability sampling, adjacent ternary
letters and a charge of $2k(m+n)$ bits. The optimal finite-width rate, priced
transform descriptions, clipping and general vector or nested-lattice codebooks
remain open. [OP4 settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

Run from the repository root with Python 3.11.15 and the standard library.
[Pinned inputs](inputs.sha256)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/padded-triples" "$x/reviews/padded-triples"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
