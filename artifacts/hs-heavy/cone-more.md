# How many other rows can help the two selected sets?

In the [two-set test](../../docs/hs-pair.md#next-investigation), take
$n=2^m=16^k$, $r=\sqrt n$, and disjoint sets $R,T$ of $r$ rows of a
supplied raw sign Hadamard $F$. The second test uses a balanced sign
diagonal $D$. We count adaptive scalar probes, with all computation
free. The addresses can depend on the sets, the diagonal and every
previous reply.

In the [single-layer construction](cones.md), one more row detects
every switch. Here we change the diagonal and the sets of rows that
can switch together. The lower bound survives **polynomially many
arbitrary extra rows**, even given in full. It applies also to
fractional directions with many live sites.

## Result

Let $\rho=0.110027\ldots$ solve
$-\rho\log_2\rho-(1-\rho)\log_2(1-\rho)=1/2$ in $(0,1/2)$.
For every fixed $0\le\alpha<1/2-\rho$, at all sufficiently large
orders there are public $R,T,D$ and a promise family containing ordinary
Walsh with the following properties.

* Give the selector any $n^\alpha$ additional rows, chosen adaptively.
  On ordinary Walsh itself a correct deterministic selector still needs
  at least $n^{3/2-\rho-\alpha-o(1)}$ probes in the selected rows to
  guarantee
  $$
       \|1_R Fz\|^2+\|1_T FDz\|^2\le 2(1+10^{-5})nr
       \qquad (z\in\{\pm1\}^n).
  $$
  Here its other access is restricted to the allowances below.
  The same exponent suffices on the promise using only selected rows.
* Extra access may include **both** $n^{1-\rho-\alpha-o(1)}$ whole
  columns and $n^{1-o(1)}$ arbitrary further cells, with precise
  allowances below. The conclusion holds even if the selector need
  only return some $z\in[-1,1]^n$ with $\|z\|^2\ge n/\operatorname{polylog} n$
  and keep every tested raw output below $n^{3/4}\operatorname{polylog} n$
  in absolute value. The logarithmic powers can be any fixed constants.
* Unrestricted scalar probes identify the **whole table** on the
  promise in $O(n\log^2 n)$ reads. One physical transpose product on
  bounded integers and one column also suffice. The argument gives
  no super-near-linear lower bound in either of those models.

For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) itself,
use just the two inputs $\mathbf1/\sqrt n,D\mathbf1/\sqrt n$. A sharp
mask keeps the raw outputs at most $\sqrt{2n\ln(8n)}$. Thus the same
restriction on the location of probes applies directly to a selector
for HS, without requiring it to solve a particular intermediate
optimization problem.

### Precise tradeoff

Put $a=2^{m^{3/4}}=n^{o(1)}$. We construct one pair of sets, one
balanced diagonal and an integer $K=\rho m+m^{3/4}+O(m^{1/4})$.
Write $L=2^K$. For **each** integer $t\ge0$ with
$$
                     b=L2^t\le \sqrt n/a^{14},                         \tag{1}
$$
there is a family at this scale. A list of probes on Walsh cannot
certify even the weaker request
$$
\begin{split}
 &z\in[-1,1]^n,\qquad \|z\|^2\ge n/a^{1/500},\\
 &\max\{\|1_R Fz\|_\infty,\|1_T FDz\|_\infty\}\le n^{3/4}a              \tag{2}
\end{split}
$$
on all agreeing tables in the family if the list can be covered by
the following four sets together.

| Part of the cover | Maximum size |
|---|---:|
| Whole rows outside $R\cup T$ | $2^t/4$ rows |
| Whole columns | $n/(b a^6)$ columns |
| Cells in $R\cup T$ | $r n/(b a^6)$ cells |
| Arbitrary cells anywhere | $n/a^8$ cells |

The cover can be chosen **after** the run. All bounds on counts can
be rounded down. Take $t=\lceil\log_2(4n^\alpha)\rceil$ for the fixed
exponent statement. In particular the exponent with only selected
rows tends to $1.389972\ldots$ by taking $t=0$.

One consequence concerns the actual probes of an unrestricted
near-linear selector. On this one Walsh input, simultaneously for all
the scales (1), more than $n/a^8$ of its distinct reads must be
**outside** the selected rows and every allowed choice of extra rows
and columns. Indeed the selected-cell allowance is at least $na^8$.
At the largest scale this still allows $n^{1/2-\rho-o(1)}$ extra rows
and at least $\sqrt n\,a^8$ columns.

## Private affine sets that cover almost every frequency

Use binary labels of length $m$ on both axes. Write
$W_{y,x}=\chi_y(x)=(-1)^{y\cdot x}$, $H=W/\sqrt n$. We need affine
sets $C_i$ of codimension $K$ for the selected indices, with
$$
                     C_i\cap(R\cup T)=\{i\}.
$$
For a uniform $i$ in **either** one of the two panels we will have
$$
 \Pr_i[y\in C_i]\le a/L\quad\text{for every }y,\qquad
 \Pr_i[y\in C_i]\ge 1/(aL)\quad\text{for }y\notin E,                 \tag{3}
$$
where $|E|\le n/a^{1/100}$. The upper bound matters for scattered
reads concentrated on particularly popular frequencies.

Divide the bits into $\ell=\lceil m^{1/4}\rceil$ blocks of even lengths
$d_j$ differing by at most two. Put
$$
        k_j=\lceil(\rho+m^{-1/4})d_j\rceil,\qquad K=\sum_j k_j .
$$
Each $d_j=(1+o(1))m^{3/4}$ and $k_j\le d_j/8$ for large $m$.
There are at least $2\cdot 2^{d_j/2}$ words of weight $k_j$.
Indeed the binary entropy at $k_j/d_j$ exceeds $1/2$ by
$\Omega(m^{-1/4})$, and the logarithm of the binomial count is at
least $d_j$ times that entropy minus $\log_2(d_j+1)$. The latter
bound follows by taking the modal term of a binomial distribution
with parameter $k_j/d_j$.

Build two trees. In the first block take disjoint lists of
$2^{d_1/2}$ such words, one for each tree. At every later node,
in block $j$, take a list of $2^{d_j/2}$ distinct weight-$k_j$ words
and translate the entire list by a common binary word chosen at that
node. Use zero translation in the first block. A path concatenates
the translated words into a label $i$. The two lists of leaf labels
give $R,T$ of size $r$ each.

For a child with original word $u$ and translation $v$, accept a
frequency $y$ if the support of $y_j+v$ contains that of $u$, where
$y_j$ is its $j$-th block. Let $C_i$ require all tests on the path to
$i$. These fix $K$ bits. At the first divergence another path fails
the test, since the two original words there are distinct and have
equal weight.

### Choosing the lists and translations

First sample the root lists without replacement, jointly disjoint.
At a frequency with at least $3d_1/8$ ones in the first block, the
probability that one word is accepted is at least $4^{-k_1}$.
Indeed at each draw of a support position the fraction of remaining
positions that are ones is at least $1/4$. The expected number of
accepted children in each list is at least $2^{d_1/4}$. The variance
is at most the mean by nonpositive pairwise covariance for sampling
without replacement. Thus either list has fewer than
$M_0=\lfloor 2^{d_1/4-1}\rfloor$ accepted children with probability at
most $8\cdot 2^{-d_1/4}$ in total. The fraction of frequencies with
fewer than $3d_1/8$ ones there is at most $\exp(-d_1/32)$ by the fair
coin tail bound. Averaging fixes disjoint root lists with at most
$n/a^{1/100}$ exceptional frequencies in all. Call this set $E$.

Use independent uniform translations at the later nodes, with any
fixed lists of the stated lengths before translation. Conditional on
the preceding blocks, suppose a frequency still has $M$ paths in
one tree. In block $j$, the fraction of accepted children at each of
these nodes lies in $[0,1]$ with mean $2^{-k_j}$, independently
between nodes. Put $c_j=2^{d_j/2-k_j}$. We may arrange that the next
count is

* at most $2\max(M,M_0)c_j$ in every case,
* at least $M c_j/2$ whenever $M\ge M_0$.

In fact, for independent variables $X$ in $[0,1]$ of total mean $\mu$,
the probability that their sum falls outside $[\mu/2,2\mu]$ is at
most $2e^{-\mu/8}$. Apply Markov's inequality to $2^{\pm\sum X}$,
using $2^X\le1+X$ and $2^{-X}\le1-X/2$. For the upper bound pad a
short list with independent copies up to $M_0$. The resulting mean is
at least $M_0 2^{-k_j}\ge 2^{d_1/8-O(1)}$. A union bound over both
trees, all frequencies and all levels gives the assertions
simultaneously. The conditional failure estimates suffice for this
union bound.

Outside $E$ the count stays at least $M_0$ throughout. In the upper
estimate the deterministic bound starting at $2^{d_1/2}$ also stays
above $M_0$. Iterating and dividing by $r$ bounds the fraction of
accepted leaves above by $2^{k_1+\ell}/L$ and, outside $E$, below by
$2^{k_1-d_1/4-\ell-1}/L$. These imply (3).

## The switch and what a probe forbids

For a scale (1) choose one selected $i$ and any binary linear map
$A:\mathbb F_2^m\to\mathbb F_2^t$ of rank $t$ on the direction of
$C_i$. Set
$$
       C=\{y\in C_i:A(y+i)=0\}=i+V,\qquad |V|=n/b .
$$
Partition the sites into the cosets $P$ of $V^\perp$, of size $b$
each. Multiply every Walsh row in $C$ by the **same** signs
$\sigma_P$ on these cosets. The family consists of these tables over
all the choices, including all signs positive.

These are genuine sign Hadamards. The span of the rows in $C$
consists of $\chi_i$ times functions constant on the cosets, by
orthogonality and the dimension $n/b$. The switch preserves that
space and all inner products within it. Among the selected rows only
$i$ changes. A single negative coset changes exactly $n$ cells.

Fix a list of probes on Walsh with the displayed cover, and write
$S$ for its extra rows, $J$ for its extra columns. Use only sets $C$
avoiding $S$. A coset $P$ is touched if the list meets $C\times P$.
All untouched signs remain free. For a candidate $z$ in (2), use
$w=z$ on the first panel, $w=Dz$ on the second. Define
$$
          u_P=b^{-1/2}\sum_{x\in P}\chi_i(x)w_x .
$$
The raw output at $i$ is $\sqrt b\sum_P \sigma_P u_P$.
Keep touched signs positive and align every untouched contribution
with the sum of the touched ones, breaking a zero tie arbitrarily.
Thus certification requires
$$
                  \sum_{P\ {\rm untouched}} |u_P|
                          \le n^{3/4}a/\sqrt b .                      \tag{4}
$$
The $u_P$ are precisely the coefficients of the projection of $w$
onto the rows of $C$ in the orthonormal basis
$\chi_i 1_P/\sqrt b$. From them one obtains $(Hw)|_C$ by an orthogonal
change of basis.

## Sampling enough affine sets after the reads

Work on either panel separately. Draw a uniform $i$ in that panel
and a uniform linear map $A$ with no prior rank condition. Discard
the sample if the rank condition fails or $C$ meets $S$.

Fix $y\notin E\cup S$. Given $i$ with $y\in C_i$, the extra equation
$A(y+i)=0$ has probability at least $2^{-t}$. Conditional on it, for
each $s\in S\cap C_i$ the probability of $A(s+i)=0$ is still $2^{-t}$.
Indeed $s+i$ is nonzero and distinct from $y+i$, which suffices
over the binary field even when $y=i$. The conditional probability
of rank failure is at most $2^t 2^{-(m-K-1)}=2b/n$ by taking a
union over the nonzero combinations of the output bits. Each
combination is uniform on the dual of a quotient of dimension at
least $m-K-1$. Hence the two discards together cost at most
$|S|2^{-t}+2b/n\le 1/2$ conditionally. By (3) a draw survives and
covers $y$ with probability at least $1/(2ab)$.

Draw $N=\lceil b a^2\rceil$ times independently. The chance of missing
even one such $y$ is at most $n e^{-a/2}$. We also control the total
number of touched cosets, counted separately in each surviving draw.
Write $Q$ for the selected cells and $Q'$ for arbitrary cells of the
cover. A selected probe can count only when its row is $i$. Each
whole column contributes at most one coset per draw. A further
arbitrary cell with row $y$ outside the panels counts with probability
at most $(a/L)2^{-t}=a/b$ by (3), since $y\ne i$. For a selected
row this probability is at most $1/r\le a/b$. Thus the expected total
is at most
$$
              N\left(Q/r+|J|+(a/b)Q'\right)\le 6n/a^4 .
$$
By Markov's inequality we can fix draws covering every frequency
outside $E\cup S$ and having at most $24n/a^4$ touched cosets.

## A short description of every certifiable direction

The draws above may depend on the probe list. We now count
descriptions over **all** lists at once. We need no description of
how a list was chosen.

For each surviving draw record $i,A$ and the coefficients $u_P$ on
the touched cosets, plus the largest
$s=\lceil\sqrt n\,a^8\rceil$ in absolute value among the untouched
ones, or all of them if fewer. Give the coset indices too. Set the
remaining coefficients to zero. By (4) their squared sum is at most
$$
                       \frac{n^{3/2}a^2}{b s}.
$$
Indeed every discarded magnitude is at most the untouched
$\ell_1$ norm divided by $s$. Round the stored coefficients to the
nearest multiple of $n^{-2}$. For each covered frequency use the
first surviving draw containing it to estimate its Walsh coefficient.
For each uncovered frequency store its index and its directly rounded
Walsh coefficient. Invert $H$ on these estimates to get $\widehat w$.
By the orthogonal change of basis, summing the errors over draws
overestimates the error on the assigned frequencies. Hence
$$
           \|\widehat w-w\|^2
               \le N\frac{n^{3/2}a^2}{bs}+(N+1)n^{-3}
               \le 3n/a^4 .                                          \tag{5}
$$
The rounding term allows up to $n$ coefficients per draw.

Each index or rounded coefficient costs $O(\log n)$ bits since all
coefficients have magnitude at most $\sqrt n$ before rounding.
Each draw uses $O(m^2)$ bits for its labels and map. By (1),
$Ns\le4n/a^4$, $N\le 2\sqrt n/a^{12}$, and there are at most
$|E|+|S|\le 2n/a^{1/100}$ uncovered frequencies. The total cost,
including counts, is
$$
 O\left(N m^2+(n/a^4+n/a^{1/100})\log n\right)=o(n/a^{1/500}).
$$
Allow all the at most $m+1$ choices of $t$ in these descriptions.
We obtain two lists of possible reconstructions, one per panel,
each of size $2^{o(n/a^{1/500})}$. They depend only on the public
trees and the order, independently of $D$. In particular the
second reconstruction describes $Dz$ in its own coordinates.

### A balanced diagonal separates the two lists

Take $\delta=a^{-1/500}$ and $h=\sqrt\delta/4$. If (5) holds for
both $w=z$ and $w=Dz$ in (2), at least $3\delta n/4$ sites of $z$
have magnitude at least $2h$, since $|z_x|\le1$. Each approximation
has error at least $h$ on at most $3n/(a^4h^2)=o(\delta n)$ sites.
For the two reconstructions $u,v$ let
$$
               M=\{x: |u_x|\ge h,\ |v_x|\ge h\}.
$$
Then $|M|\ge\delta n/2$. On at least three quarters of $M$,
$\operatorname{sign}(u_x v_x)=D_{xx}$, since each error strictly
below $h$ preserves the corresponding sign there.

For any fixed pair with such a large $M$, independent fair diagonal
signs have probability at most $e^{-|M|/8}$ of this agreement, by
the fair coin tail bound. The union probability is $e^{-\Omega(\delta n)}$
even over all pairs. Balance has probability at least $1/(n+1)$,
so some balanced diagonal excludes every pair. This fixes $D$
before the algorithm starts. The two fair coin estimates above follow
by applying Markov to the exponential of a sum of independent signs
and using $\cosh u\le e^{u^2/2}$.

Consequently no candidate at the stated probe list meets (2) on
every agreeing table. A deterministic strategy on Walsh follows the
same path and gives the same answer on each such completion, proving
the adaptive lower bound.

## What changes with unrestricted probes?

Every flipped coset is a rectangle $C\times P$ with $n$ cells.
There are at most $2^{O(m^2)}$ possible rectangles, counting the
binary maps, labels and cosets. A list of $O(nm^2)$ independent
uniform cells has positive probability of meeting all of them by a
union bound. Fix such a list by exhaustive search. A discrepancy from
Walsh gives a column on which exactly the rows in $C$ disagree.
Reading this column gives $C$, and reading any one changed row gives
the entire multiplier. With no discrepancy the table is Walsh.

For the matching bound using only selected cells, take a list of
$O((n/b)m^2)$ columns meeting all the possible cosets $P$ of size $b$,
by the same argument. Read those columns only on the $2r$ selected
rows. A discrepancy identifies the only selected row that can change.
Read it in full. This gives all the selected entries in
$O((rn/b)m^2+n)$ probes. One sign word with cost at most $2nr$ then
exists by averaging over independent signs and can be found by
enumeration. These two upper bounds concern probes with free search.

There is also a direct product escape. Let $q$ equal the distinct
integers $1,\ldots,2r$ on the selected rows and zero elsewhere.
Compute $F^\top q-W^\top q$, using ordinary Walsh butterflies for
the second term. In the switched case its entry at $x$ is
$$
                        q_i\chi_i(x)(\sigma_{P(x)}-1).
$$
Any nonzero magnitude identifies $i$. The support gives all flipped
sites. One such column gives $C$ as before. This identifies a formula
for the table in one bounded transpose product and $O(n\log n)$ other
work. For example, to sign just the two sets, try the $n$ words
$\chi_y$. Their mean cost is $2nr$ by orthogonality. With
$d=D\mathbf1$ the unswitched scores are
$$
              n^2 1_R(y)+\sum_{j\in T}(Wd)_{j+y}^2 .
$$
The sum is the binary convolution of $1_T$ and the squared transform,
computed by Walsh butterflies. Replace just the switched row's term
by the square of its Walsh coefficient at $y$, modulating its entries
by $d$ first if $i\in T$. This finds a passing word in the same
additional work.

## A small switch and a boundary

At order 16 take selected labels $1,2,4,8$ to illustrate privacy,
outside the asymptotic size regime. Use the labels with low bit one,
then require equality of the next two bits. The remaining affine set
is $\{1,7,9,15\}$. It misses auxiliary row 3. On the word $\chi_9$,
row 1 has raw output zero. Its four coset sums are $4,4,-4,-4$ up to
order. Switching by $\chi_8$ preserves all reads in the first coset
and in auxiliary row 3, yet the raw output becomes 16.

~~~sh
python3 -B - <<'PY'
def w(i,x):
    return 1-2*((i&x).bit_count()&1)
I=range(16)
C={i for i in I if i&1 and w(6,i)==1}
assert C=={1,7,9,15} and 3 not in C
P=[[x for x in I if (w(6,x),w(8,x))==(a,b)]
   for b in (1,-1) for a in (1,-1)]
assert [sum(w(1,x)*w(9,x) for x in p) for p in P]==[4,4,-4,-4]
F=[[w(i,x)*(w(8,x) if i in C else 1) for x in I] for i in I]
assert all(sum(F[i][x]*F[j][x] for x in I)==16*(i==j) for i in I for j in I)
assert all(F[i][x]==w(i,x) for i in I for x in I if x in P[0] or i==3)
q={1:1,2:2,4:3,8:4}
assert all(sum(q[i]*(F[i][x]-w(i,x)) for i in q)==w(1,x)*(w(8,x)-1) for x in I)
print(sum(w(1,x)*w(9,x) for x in I),sum(F[1][x]*w(9,x) for x in I))
PY
~~~

Expected output is `0 16`. The choice of $D$ matters even at large
orders. If it were a nonconstant Walsh character $\chi_q$, choose
$y,y+q$ both outside the selected rows, possible for $4r<n$. Reading
these two rows on Walsh certifies $z=\chi_y$ at zero cost in the
objective on **every** agreeing Hadamard, by orthogonality. This
explains the need to keep the two lists of possible directions apart.

The remaining issue for unrestricted HS is whether concentrated
weight on two row sets can always be handled by scattered observations
without knowing any family of possible changes. The rectangle list
above depends on the family and uses free computation.
