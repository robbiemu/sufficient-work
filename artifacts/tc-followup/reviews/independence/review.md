# When independence raises the endpoint price

**Supported after clarification.** This internal Codex audit checks the
[revised theorem](../../axes/dependence/README.md#family-and-theorem) at SHA-256
`aa43cdcf94cfa51a475eb4e1679aa61ae2223d14fa521d505c1198dda54a31dd`.
I reproduced its examples. With three-wise independence the endpoint
$P=s(a-a^2)+2s(b-b^2)$ at $N_2=\sum_j c_j(1-c_j)$ is attainable exactly
when the source weight has full row rank or the concatenated inputs have
full column rank. Failure forces a strict gap on an interval. A change to
one diagonal entry below shows why distinct singular values alone would
be insufficient.

The [first version](../../axes/dependence/first.md) left the domain of $p$
implicit. With $n=5$ and $2^p=25/2$, the proposed 16 equiprobable draws would
need $32/25$ active outcomes to realize $b$. The proposed multiplier
$315\cdot2^p$ would also be nonintegral. The revised integer hypothesis
fixes both issues.

## The geometry fixes all relevant coordinates

The two squared operator norms are $a^2+nb^2$ and $(s/(2H))^2$, both below one.
The second product spans the top block and the incidence columns span the
centered bottom block, giving joint rank $r=m-1$. Under the
[conditional model](../../../tc-overnight/shared/theory/nuclear-axes.md#model),
an integer output of mean $t$ has second moment at least $|t|$. Equality
requires values between $\lfloor t\rfloor$ and $\lceil t\rceil$ here.
At $N_2$ each nonzero of $T_2$ must meet a nuclear dual contraction entry
of magnitude one. This forces a matching. Simplicity fixes both sets of
nonzero singular lines up to signs and permutations.

After restoring those axes, write $Z=WD$ on the bottom rows and $R$ for
the first private orthogonal turn. Each column of $ZR$ has Euclidean norm
at most $\sqrt n$ and absolute sum at most $n$. Expand $Z=(ZR)R^\top$
column by column. With entrywise norms the first absolute sum is at least
$$
 sa+b\|Z\|_1+(a-nb)(\|R\|_1-s).
$$
The [simplex inequality](../../axes/simplex-price.md) gives $\|Z\|_1\ge2s$.
I rechecked its equality step and replayed the [four-row](../two-product/review.md)
and [general](../simplex-price/review.md) controls. For five vertices,
deleting a row of length at most $4/5$ from five rows gives a cost of at
least $401/20$. Above this threshold the projector discrepancy excludes a
missing simplex line at equality, and the length shortfall is at most
$110/169$ times the turning penalty. With six or more nonzero rows,
strict deletion or the row sum bound excludes equality. At equality every
five-set must minimize its sum. In any nonconstant row all but one
coefficient then agree and the exception differs by one in absolute
distance. The edge lengths force one such row per vertex.

Since $a>nb$, equality requires a signed permutation for $R$ and signed
inclusion for $W$ on the centered space. Relabeling the factors recovers
$C_1,C_2$ together, preserving independence and ranks. Every target zero
decodes to zero almost surely.

## The rank obstruction

At such a zero, take covariance with one weight letter. Its own summand
gives the private mean times the weight variance. Each other summand
involves three distinct fields and contributes zero. Exchanging the roles
gives the second identity in [(2)](../../axes/dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction).
Hence a fractional center forces its partner to vanish at each target zero.

Suppose $\operatorname{rank}X<m$. The range of $X$ equals the joint
image, so each bottom column sums to zero. Project private rows by
$\pi(u,v)=u-v\operatorname{diag}(H/j)$. The kernel is exactly the top
row space of $C$, contained in $\operatorname{row}Y$. For each edge $j$
there are two possibilities.

* A contributing private center meets a weight column with some fractional
  bottom entry. The zero sum forces at least two fractional entries.
  Both belong to this edge by (2), so every other private coordinate of
  the row vanishes. Rescaling its projection gives $b e_j$.
* Otherwise all contributing bottom entries are integral. At the positive
  endpoint keep terms having nonzero weight and fractional private center.
  Each retained column is a signed incidence column on the bottom by (2)
  and the zero sum. Every other private coordinate of its row is integral,
  since it misses an endpoint. Summing these rows with the endpoint signs
  recovers $b$ modulo integers at $j$. All other entries are integral
  before projection.

Every $j\le s<2H$ has its full power of two dividing $H$. Thus the reduced
denominators of $H/j$ have odd least common multiple $M$. The projected
rows multiplied by $2^p M$ form an integer matrix congruent to $I_s$
modulo two. Their real rank is $s$, giving $\operatorname{rank}Y=2s$.

## Attainment and limits

The common threshold on the [rank-width construction](../frame-width/review.md#a-sharper-boundary-for-the-example)
retains both signs of each incidence edge together. It uses only dependence
within the private side. Either full exterior rank allows an identity on
that side and independent copying on the other. The
[orbit argument](../../axes/network-width/README.md#contract-and-orbit)
applies because matching private row spaces identifies the input images
via $Yv\mapsto B'v$. This map respects the weight kernels on their overlap.
Extend on the kernels, then match lifts of the remaining output directions.
Zero-paired complements fit by $\operatorname{rank}A+\operatorname{rank}B-r\le k$.
Even when both ranks fail, rotating the centered bottom space to $n-1$
coordinates makes a partial identity feasible at $N_2$.

For fixed $n,p,k$ enlarge the design set to allow all bounded centers
of ranks at most $m-1,2s-1$ subject to the oriented product identities.
Vanishing minors are closed. The orthogonal maps and finite probability
tables lie in compact sets. Adjacent masses vary continuously and triple
independence is polynomial in the probabilities. The endpoint exclusion
therefore gives some $\delta>0$ with $D_1\ge P+\delta$ for
$D_2\le N_2+\delta$, uniformly over these deficient sources. No bounded
inverse gauge is needed. In each conditional mode,
$$
D_1\ge(P+\delta)(1-(D_2-N_2)/\delta)
$$
by nonnegativity outside this interval. Averaging gives the stated
separation with $\epsilon=\delta^2/(P+2\delta)$. Mode signaling would
carry its own charge.

## Two failure controls

**Changing one diagonal.** At $n=5,p=7,k=20$ take
$\lambda=e_2-e_3+e_8$ in lexicographic edge order. Then $D\lambda=0$.
Set
$$
 X=\begin{pmatrix}I&0\\0&D\end{pmatrix},\qquad
 Y=\begin{pmatrix}aI&J\\ bI-\lambda e_8^\top&-\lambda e_8^\top\end{pmatrix}.
$$
The cycle terms cancel exactly. Under full independence the shifted
diagonal rounds as $-1+\mathrm{Bernoulli}(b)$ and every other correction
is deterministic. Hence the bottom of each decoded edge is either zero
or its full incidence column. The lower projected block is
$bI+(a/c_8-1)\lambda e_8^\top$. Originally $c_8=1/2$ and this has rank ten.
Change only $c_8$ to $64/127$, keeping strict order. Now $a/c_8=1-b$ and
the block has rank nine. At 1,400 bits the ranks are $(14,19)$ and the
attained pair is $(10875/4096,7983791/4129024)$, the two endpoint prices
for these modified data. Which other diagonals admit such a rank loss?

**Pairwise independence.** Take four pairs of fair bits. Pick a uniformly
random pair to be $11$. With probability $1/3$ all others are $00$.
Otherwise the others choose $01$ or $10$ independently and uniformly.
Every two fields are independent. The four products sum to one exactly,
so appending a deterministic pair $(-1,1)$ gives a zero target even though
the first private mean times the first weight variance is $1/8$. The
two fields of the first pair and the first field of the second pair
are all one with probability $1/12$. This checks the limit of the
covariance argument.

## Replay and scope

The [independent checks](check.py) use a different omitted vertex, sum
squared errors over every shared draw, check the five rank comparisons
and certify the shifted examples by exact coordinate extrema over the
independent support. The 980-bit case gives $(10875/4096,495/256)$.
The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
also covers paid maps, clipping, vector and lattice quantization. This
audit establishes an endpoint test with free axes. The higher independent
price and the width of the interval remain uncomputed.

Run from the checkout root with Python 3.11.15 and its standard library.
[Inputs](inputs.sha256) · [Output](check.txt)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/dependence" "$x/reviews/two-product" "$x/reviews/simplex-price" "$x/reviews/independence"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
