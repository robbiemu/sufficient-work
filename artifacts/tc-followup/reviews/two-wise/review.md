# How much independence preserves the simplex optimum?

**Supported for the stated family.** This internal Codex review checks the
[pairwise construction](../../axes/two-wise/README.md) and its use with the
[three-wise converse](../../axes/dependence/README.md) at the two manifest
revisions in [inputs.sha256](inputs.sha256). I checked the positive direction
and the match of hypotheses. The rank obstruction for triples is a separate
input to this comparison.

Both notes use the [same contract](../../papers/shared.md#1-what-is-shared).
Given the fixed transforms, independence concerns distinct scalar fields of
the whole transmission. A reused weight counts once. The sender sees both
inputs, adjacent ternary rounding preserves every center, and each product
mean must be correct. The internal random gates are drawn after fixing the
design. Conditioning on their outcomes would change the independence test.

## A zero entry determines the local law

For distinct pairwise independent indicators with positive means, let
$AB=CD$ almost surely. The all-one mass $v$ equals both $p_Ap_B$ and
$p_Cp_D$. Every pair has success probability at least $v$. Each of the three
ways to partition the letters into pairs gives two probabilities with product
$v^2$. Hence each equals $v$, and positivity forces equal means $p$.
Only the four-way event, singletons and the empty event remain. Their masses
are $p^2$, $p(1-p)$ per singleton and $(1-p)(1-3p)$. Thus exactly
$0<p\le1/3$ and $p=1$ work. At $1/3$ no empty event is needed. With zero
means allowed, $A=C=0$ and independent $B,D$ of different means evade the
conclusion. The test concerns a zero with precisely two opposing products.

## Gluing and a boundary on independence

Write $b=2^{-t}$ and $p=\sqrt b$. The family has $2^t>2n\ge10$, so
$p\le1/4$. For an internal edge, conditioning on one gate being active makes
either private indicator succeed with probability $p$. Conditioning on its
inactivity gives $(1-p)p/(1-p)=p$ as well. Within the edge the private pair
succeeds together with probability $p^2$. For distinct edges sharing a vertex,
condition on that vertex gate. The remaining endpoint gates and private coins
are disjoint because the graph is simple. This proves pair independence across
edges and joint independence along each private row. Each column has at most
two coupled fields and these form an independent pair. All other fields can
use independent draws. Fixed signs preserve the argument.

**A private triangle still detects dependence.** Select one private activation
on each edge of a triangle avoiding $n$. Mixed gate values kill an edge.
The all-on and all-off gates give total joint probability
$$
 p^3+(1-p)^3\left(\frac{p}{1-p}\right)^3=2p^3.
$$
At $n=6,b=1/16$ this is $1/32$ versus the independent $1/64$. A mixed triple
of two endpoint gates and one private activation has probability $1/16$.
Thus row and column independence leave room for dependence within one private
matrix as well as across factors.

## Feasibility, optimality and rate

Identity outer axes suffice. The bottom core factors are
$p\binom{I_{n-1}}{-\mathbf1^\top}$ and $p$ times the first $n-1$ incidence rows, with the latter extended
by task-two zeros. Their product recovers $bD$ since incidence columns sum to
zero. Each internal edge cancels identically in the last row. At edges meeting
$n$ the sole last-row term has the required sign. Every nonzero bottom output
has activation $p^2=b$ by pair independence. Top entries are copied. This
gives both product means and the adjacent output laws.

The core has width $r=s+n-1=\operatorname{rank} C$, hence its two spaces are
$\operatorname{im}C$ and $\operatorname{row}C$. With exterior ranks $u,v$,
append bounded bases for the missing source image and concatenated row
directions, each with an identically zero partner. The slot count is
$u+v-r\le k$ since $v-r=\dim(\operatorname{im} B\cap\ker A)$. Pad remaining
slots with zeros. Independent rounding on the additions preserves all claimed
independences and products. For the [single gauge](../../axes/network-width/README.md#contract-and-orbit),
$Yz\mapsto Bz$ is well defined and invertible on the images by equality of
row spaces. It identifies their intersections with $\ker X,\ker A$ by
$XY=AB$. Extend on the kernels and then lift a common complement of
$\operatorname{im}C$ in $\operatorname{im}A$. This gives $AG=X,\ GY=B$.

At $N_2$ the distinct second singular values pin the top axes. For the
remaining isometry $W$ and private rotation $R$, each column of $WDR$ has
absolute sum at most $n$. Expanding $WD=(WDR)R^\top$ and using the
[reviewed simplex bound](../simplex-price/review.md) gives first absolute sum
at least $sa+2sb+(a-nb)(\|R\|_{1,e}-s)$. Since $a>nb$, integer outputs
force $D_1\ge P$. The constructed law attains equality at every supplied
rank. With both ranks deficient, the companion's strict three-wise bound
therefore separates the models at and just above $N_2$. The same pair stays
feasible above the floor. The argument leaves its optimality there open.

For $n=5,k=14,b=1/128$ this gives $(10875/4096,495/256)$ at
$2k(m+2s)=980$ bits counting every field, with free real maps and no decoder
seed. Core sampling uses $O(n^2)$ random choices. At depth $d$ a binary
uniform comparison remains ambiguous on at most one interval per threshold,
of mass $2^{-d}$. The algebraic core thus has finite expected coin cost.
Arbitrary real completions rely on access to their probabilities. This result
addresses one rounding regime of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
It leaves clipped and charged-transform models open.

## Replay

Both pinned transcripts matched on Python 3.11.15. The separate
[check](check.py) inverts the moment equations on ten allowed words for
1,296 positive quadruples. For six vertices it integrates conditional edge
choices over 32 gate assignments and tests all 300 coupled pairs, 80 row
moments, all last-row cancellations on internal edges and both triple examples.
[Output](check.txt). Run from the repository root.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/two-wise" "$x/axes/dependence" "$x/reviews/two-wise"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
