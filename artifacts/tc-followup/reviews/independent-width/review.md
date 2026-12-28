# The one-channel saving and its limits

**Supported.** This internal Codex review checks the [width theorem](../../axes/independent-width/README.md)
at [manifest](../../axes/independent-width/SHA256SUMS) SHA-256
`b0e0411f396a6929e1e76d745a7c2b34431ce8ca1f71bbdf40a5cfe99578dd34`
and the [width-19 inference](../merged-edge/review.md#endpoint-and-width).
For $n\ge5$, $s=\binom n2$, $a=1/2$, $0<b<1/(2n)$ and distinct $0<c_j<1$,
put $c_*=a/(1-b)$. Allow source design with weight rank $s+n-1$.
At the second floor $N_2=\sum_j c_j(1-c_j)$ the first optimum
$P=sa(1-a)+2sb(1-b)$ needs $2s$ channels under three-wise or full
independence, reduced to $2s-1$ precisely when some $c_j=c_*$.

## Why each saving needs a specific diagonal

In the [conditional model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
the same weight draw serves both tasks. The second floor forces a matching
by saturation of the nuclear dual bound. Simplicity pins all top axes up to
signed permutations. For the remaining isometry $W$ and first private turn
$R$, columns of $WDR$ have absolute sum at most $n$. Expanding
$WD=(WDR)R^\top$ bounds the first entrywise sum below by
$sa+b\|WD\|_{1,e}+(a-nb)(\|R\|_{1,e}-s)$. The [simplex result](../../axes/simplex-price.md)
and $a>nb$ force signed inclusion on the centered space and a signed
permutation for $R$ at $P$. Restore the displayed coordinates.

Every zero then decodes to zero almost surely. Its covariance with one
letter is the partner mean times the letter variance. All other summands
use three distinct fields. Thus a fractional center forces a zero partner
there. The weight image equals the joint image, so bottom weights in each
channel sum to zero.

For a noninteger product, a fractional top weight confines the private row
to one label. Fractional bottom weights occur at least twice and confine
it to one edge in task one. With integral weights a fractional private
letter confines the nonzero weights to its label's top coordinate and,
in task one, possibly both endpoints. A lone bottom endpoint is impossible.
In each case the channel contributes noninteger products at just one label
and contributes zero to every other top diagonal.

Every label needs a channel. A label with just one must obtain the top
fractions $a,c_j$ and a positive bottom fraction $b$ in that channel,
modulo integers. Its bottom weight $z$ and second private center $v$ are
nonzero and meet at a zero, so both have magnitude one. For top weight
$x$ and first private center $u$, $zu\equiv b$ gives $|u|\in\{b,1-b\}$.
Since $|xu|=1/2$ and $|x|\le1$, this forces $|u|=1-b$ and $|x|=c_*$.
Hence $xv$ equals $c_*$ or $-c_*$. The negative choice requires an
unassigned channel adding an integer at the second diagonal.
Distinctness allows at most one singleton per sign. Counting one channel
per singleton and at least two per other label gives the claimed lower
bound, including when both signs occur.

For fixed width the enlarged feasible set with weight rank at most
$s+n-1$ is compact in the axes, bounded centers and finite probability
table. Rank bounds, adjacent marginals, product identities and triple
independence are closed. The target rank prevents a further rank drop.
This excludes even an infimum equal to $P$ below the threshold.
Conditional mixtures at the second floor must attain it almost surely.
For [pairwise independence](../../axes/two-wise/README.md), $p=\sqrt b<1/3$
makes both singleton choices of mass $p/(1-p)$ feasible given two inactive
gates. Conditioning on either gate leaves each private success probability
at $p$, so shared vertices preserve pair independence. The construction
therefore extends to these data at the rank minimum $s+n-1$.

## Direct and shifted examples

At width $2s$, $X=C$ and $Y=I$ copy each independently rounded weight.
For any one edge $j$, a path through a third vertex supplies $D_j$ from
two other columns with signs. Deleting edge $j$ leaves a connected graph,
so merging that edge preserves the weight rank.

Use $n=5$, $b=1/128$, $c_i=i/16$ before changes, with lexicographic edges.
For $j=8,10$ the remaining incidence columns supply
$D_8=D_3-D_2$ and $D_{10}=D_4-D_3$. Choose a sign $\sigma$ at a merged
label. Use weight $(c_*e_j,-D_j)$ and private row
$((1-b)e_j^\top,\sigma e_j^\top)$. Add the deterministic corrections
$D_j,\sigma D_j$ on the bottom via those paths. For $\sigma=-1$ add
one constant channel contributing $+1$ on the second top diagonal.
With independent indicators $U,V$ of means $c_*,1-b$, the first top and
bottom are $UV$ and $(1-V)D_j$. The second top is $U$ or $1-U$ and the
bottom vanishes. All entries attain the integer bound.

* Setting $c_8=64/127$ gives ranks $(14,19)$, width 19 and losses
  $(10875/4096,7983791/4129024)$ at 1,330 bits. The separate projected
  minor argument also works. Removing coordinate 8 leaves ratios $8/i$
  with common denominator 315. Scaling the nine witnesses by $128\cdot315$
  gives the identity modulo two, adding nine dimensions to the ten top rows.
* With $c_8=63/127$ the unassigned channel restores width 20. Using
  $c_8=64/127$ and $c_{10}=63/127$ together gives width 19 with two
  singletons and one unassigned channel.
* Setting both entries to $64/127$ reaches $P$ at width 18 with $N_2$
  recomputed for this diagonal. Ties remove the counting and orientation
  guarantees. With every
  $c_j$ equal, for example, use singular bases of $D$ on the first private
  and bottom axes. Rotate both top and second private axes to preserve
  the diagonals. The bottom absolute sum falls from $2sb$ to
  $(n-1)\sqrt n\,b$. A partial identity on the active rows attains this
  lower cost.

## The fixed-source qualification

Project private rows by $(u,v)\mapsto u-v\operatorname{diag}(d)$ with
$d_j=a/c_j$. The top target rows span the kernel inside the private row
space. A contributing fractional bottom weight supplies $be_j$ by
rescaling its isolated private row. Otherwise the signed sum over
fractional private letters at the positive endpoint has first half
$be_j$ plus integers and integral second half. Both endpoints are present
in each retained weight, forcing integrality at every other private
coordinate. Thus the projected space contains the rows of
$bI+L+M\operatorname{diag}(d)$ for integral $L,M$ bounded entrywise by
the width. For rational $b=u/v$ in lowest terms, $\det(uI+vL)\equiv u^s\bmod v$ is nonzero.
Each determinant polynomial therefore has a nonzero constant term. The
finite union of exceptional zero sets at fixed width has measure zero,
also in the $c$ coordinates. Elsewhere private rank $2s$ is necessary.
It suffices by extending the input columns to a basis using weight-kernel
vectors and copying the target with a private identity.

**A different rank exception.** Start again at $c_i=i/16$ and change only
$c_2$ to $192/1027$.
Neither singleton value occurs and $d_2-d_3=b$. Set
$\lambda=e_2-e_3+e_8$, $w=e_2+e_3$, $J=\operatorname{diag}(c)$ and take
$$
 X=\begin{pmatrix}I&0\\0&D\end{pmatrix},\qquad
 Y=\begin{pmatrix}aI&J\\ bI&\lambda w^\top\end{pmatrix}.
$$
The second bottom corrections are deterministic and vanish under $D$.
The projected bottom block $bI-\lambda w^\top\operatorname{diag}(d)$
kills $\lambda$ and has rank nine by the rank-one perturbation bound.
Thus private rank 19 suffices while the minimum width stays 20. Which
private row spaces at width 20 admit such corrections?

## Scope and replay

This settles the [width test](../../plans/width-test.md) within one
[OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
model with free real axes, real sampling, and two bits for every field.
Paid axes, clipping, vector and lattice quantization remain outside this
test. No runtime advantage or size of the strict loss gap follows.

The four upstream transcripts matched. The [independent check](check.py)
uses exact fractions. At a single entry the independent channel products
are signed Bernoulli variables, so their support extrema and variances add.
The check verifies all coordinates, ranks, assignments and charges for
seven cases. [Inputs](inputs.sha256) · [Transcript](check.txt)

Run from the checkout root with Python 3.11.15 and its standard library.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/dependence" "$x/axes/two-wise" "$x/reviews/merged-edge" "$x/axes/independent-width" "$x/reviews/independent-width"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
