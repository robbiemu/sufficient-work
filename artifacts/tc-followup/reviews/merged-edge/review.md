# A width-19 counterexample after changing one diagonal entry

**Supported.** I checked the [changed-diagonal objection](../independence/review.md#two-failure-controls)
at SHA-256 `063cd01fd57764fc4c36b0c4c7da832a8861990a3486d9b96d85713a11935e83`.
The width-20 example works. At width 19 a fully independent construction
with ranks $(14,19)$ attains the same endpoint for 1,330 scalar bits.
Width 19 is minimal for this diagonal when the weight rank is deficient.
The [original theorem](../../axes/dependence/README.md#family-and-theorem)
keeps its specified diagonal.

## The two channels

Use the [conditional model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
with identity changes of basis and the displayed factors as the source.
Let $D_j$ be the lexicographic columns $e_u-e_v$ for $1\le u<v\le5$.
Set $a=1/2$, $b=1/128$, $c_j=j/16$ except $c_8=64/127$ and
$J=\operatorname{diag}(c_j)$. The targets are $\binom{aI}{bD}$ and
$\binom{J}{0}$, with squared operator norms
$a^2+5b^2$ and $(10/16)^2$.

At width 20 put $\lambda=e_2-e_3+e_8$ and use
$$
 X=\begin{pmatrix}I&0\\0&D\end{pmatrix},\qquad
 Y=\begin{pmatrix}aI&J\\ bI-\lambda e_8^\top&-\lambda e_8^\top\end{pmatrix}.
$$
Since $-D_2+D_3=D_8$, both corrections vanish under $D$.
Among the corrected entries only $b-1$ is fractional. Its draw is
$-1+\mathrm{Bernoulli}(b)$.
Thus the bottom first output on edge 8 is either $0$ or $D_8$, and
the bottom second output always vanishes.

Write $w=((1-b)e_8^\top,e_8^\top)$. The eighth top and bottom private
rows are $c_8w$ and $-w$ because $c_8(1-b)=a$. Replace their two
channels with weight column $\binom{c_8e_8}{-D_8}$ and private row $w$.
All centers lie in $[-1,1]$. Round every scalar independently to its
adjacent ternary letters. The independent draws $U,V$ at $c_8,1-b$
give the two decoded columns
$$
 \binom{UV e_8}{(1-V)D_8},\qquad \binom{U e_8}{0}.
$$
The same $U$ serves both tasks. The other columns simply copy the top
draws and multiply each first bottom incidence column by a Bernoulli
draw of mean $b$. Thus all product means are exact and every entry
attains the integer second-moment bound.

The nine remaining incidence columns span the four-dimensional centered
space. The ten top directions give weight rank 14. In any linear relation
among the 19 private rows, the second coordinates outside edge 8 eliminate the nine
ordinary top rows. The first coordinates outside edge 8 then eliminate
the nine bottom rows. Only $w$ remains. The width-20 pair has these
same ranks. Restoring $c_8=1/2$ gives private rank 20 there, and the
proposed merged top mean would be short by $1/256$.

## Endpoint and width

At the second nuclear floor each nonzero of the oriented second target
must saturate a dual contraction. Its support is a matching and the
distinct positive singular values fix the top axes. The [simplex lower bound](../simplex-price/review.md#prices-under-conditional-product-means)
on the first target therefore applies unchanged. Thus the computed pair is
$$
 (P,N_2)=\left(10a(1-a)+20b(1-b),\sum_j c_j(1-c_j)\right)
 =\left(\frac{10875}{4096},\frac{7983791}{4129024}\right).
$$
$P$ minimizes first loss subject to $D_2\le N_2$. The merged factors
have shapes $15\times19$ and $19\times20$, so even the deterministic
letters are counted in $2\cdot19(15+20)$ bits. The model leaves
encoder randomness free.

For minimality assume weight rank below 15 and three-wise independence.
At the endpoint the [geometry and covariance argument](../../axes/dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction)
still applies. Project private rows by $(u,v)\mapsto u-v\operatorname{diag}(a/c_j)$.
The ten top rows of the target span the kernel and belong to the private
row space. For each $j\ne8$, a contributing fractional bottom weight
forces its private row to be supported only at $j$, giving $b e_j$ by
rescaling. Otherwise sum the rows with fractional private letter at $j$
using the integer weights at its positive endpoint. Every retained weight
has both endpoints, forcing the other private letters to be integral.
This gives $b e_j$ plus an integer row before subtracting an integer row
times $\operatorname{diag}(a/c_j)$.

Delete coordinate 8 from these nine projected witnesses. The remaining
ratios $8/j$ have odd denominators dividing 315. Multiplying by
$128\cdot315$ gives the identity modulo two. The private rank is at
least $10+9=19$, including in any feasible limit with the same rank
bounds. At coordinate 8 the ratio $127/128$ defeats that parity test.
Which other single-coordinate changes allow equality at width 19?
This control concerns free axes and adjacent rounding within
[OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay

I reproduced the four upstream transcripts below. The independent
[check](check.py) uses exact fractions and enumerates all active letters
for each pair of corresponding columns. Columnwise summation suffices
for expected squared Frobenius loss. [Inputs](inputs.sha256) · [Output](check.txt)

Run from the checkout root with Python 3.11.15 and its standard library.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/dependence" "$x/reviews/two-product" "$x/reviews/simplex-price" "$x/reviews/independence" "$x/reviews/merged-edge"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
