# What a square completion close to a reference would imply

In the [erased panel problem](erased.md), suppose the $h$ marked
rows $X$ come from a raw sign Hadamard of order $n$. Call its other
rows $Y$. Given $g=X^\top e$ everywhere, recover $e$. Row sums have
$e=X\mathbf1$. The following statements use deterministic scalar
probes and free computation.

* A public reference for the **complementary rows** can suffice even
  when every one of them has changed. With $h\le\sqrt n$, a budget of
  $O(n^{3/2}/h)$ changed cells and $O(n/h)$ entirely unmatched rows
  suffices for near-linear probes. The algorithm needs no locations of
  the edits, row matching or column signs. It reads only $X$.
* The adaptive lower-bound construction with $h=2m$, $n=m^{16}$
  can be made incompatible with every such completion from any
  preset catalogue of $\exp(o(nm))$ references. Even matching a fixed
  positive fraction of the reference rows requires at least order
  $\sqrt{nm/\log n}$ edits per matched row on average. This holds
  even allowing signed permutations of both axes.

Thus a completion keeping most of a public table cannot carry that
construction unchanged. Whether a different square completion exists,
and what its entries might reveal, remain open.

## Getting a spanning set from a reference

Let $B$ be a public raw sign Hadamard of order $n$. Suppose all but
$b$ rows of $Y$ match distinct rows of $B$ with at most $T$ entry
differences in total, after arbitrary row signs and a common column
signing. The physical column order of $B$ is specified. Set
$$
       L=\sqrt{h+b}+\frac{2\sqrt h\,T}{n}.
$$
One batch of $O(h\min(n,L^2\log^3(2n)))$ probes suffices. A polynomial
size public list of candidate references works at the same asymptotic
cost. The references must be available without querying the unknown
table. For instance take just the Walsh reference.

Indeed, use the unknown signing in the proof to put the columns in
reference orientation. For any unit $v\in\mathbb R^h$, write
$z=X^\top v$ in this orientation and $a=Bz/n$. Then
$$
        B^\top a=z,\qquad \|a\|_2=1,\qquad
        \|z\|_\infty\le\sqrt h,\qquad \|a\|_1\le L .
$$
There are $h+b$ unmatched reference rows, giving at most
$\sqrt{h+b}$ in the last bound. A matched row with $d$ edits contributes
at most $2d\sqrt h/n$ by orthogonality to the actual row in $Y$.
If the numbers of edits in individual columns are $t_j$, one may
replace $\sqrt h\,T$ by the smaller of itself and $\sqrt n\|t\|_2$,
by bounding $\sum_j t_j|z_j|$. Thus evenly distributed column edits
allow $T=O(n^{3/2}/\sqrt h)$ for near-linear probes.

Here is a direct support argument related to the
[observation graph](uncertainty.md). For every such $z$, some dyadic
$s$ between $1/2$ and $L$ satisfies
$$
         |\{j:|z_j|\ge s\}|\ \ge\ c n/(s^2\log(2n)).
$$
Use $\|z\|^2=n$, discard the sites below $1/2$, then group the rest
by $s\le |z_j|<2s$. There are $O(\log(2n))$ groups, using
$\|z\|_\infty\le\sqrt n$.

At this scale take $k=\lceil C L^2\log(2n)/s^2\rceil$ independent
draws, each equal to $L\operatorname{sgn}(a_i)B_{i,:}$ with probability
$|a_i|/L$, using zero for the remaining probability. Their mean has
expectation $z^\top$. The sign-sum tail bound and a union bound over
coordinates show that some mean approximates it uniformly to $s/4$.
The sites where that mean has magnitude at least $s/2$ form a subset
of the support of $z$ of at least the displayed size. There are at
most $(2n+1)^k$ possible subsets per reference at that scale.

Consequently $C' L^2\log^3(2n)$ independent uniform column indices
hit every qualifying subset simultaneously with positive probability.
The miss probability per subset is at most
$\exp(-c C' L^2\log^2(2n)/s^2)$, enough for the union over words,
scales and any fixed polynomial number of references. Search for a
hitting list by enumeration, or take all columns if cheaper. One can
round $L$ up to a power of two and use integer upper and lower bounds
in the list construction. No entries of the unknown matrix are needed
for this search.

Signs on columns preserve supports. Thus the resulting list $J$ works
in the physical orientation too. $X_{:,J}$ has full row rank since a
unit left null vector would contradict the hitting property. Read it
and solve $X_{:,J}^\top e=g_J$. Only numerical upper bounds on the
parameters are needed. Without them one can double the trial bound
on $L$, stopping at full rank, at comparable total cost in several
batches. The exhaustive search gives no near-linear arithmetic bound.

### All complementary rows may change

For dyadic $t\ge2$ take $n=t^4$, $h=t$, and public Walsh rows
$$
 B_{(a,b),(x,y)}=W_{t^3}(a,x)W_t(b,y),
$$
with indices starting at zero. Multiply each entry by $-1$ if $x=b$.
For distinct $b$ the sum over $y$ gives orthogonality. For equal $b$
the multipliers cancel. Mark $(a,0)$ for $0\le a<t$. Every other
row has $t$ edits, so $T=(n-t)t\le n^{3/2}/h$. The columns $(x,0)$
for $0\le x<t$ give the marked rows a Walsh minor with column zero
negated. At $t=2$ it is
$$
                \begin{pmatrix}-1&1\\-1&-1\end{pmatrix}.
$$
The two entries of $g$ are $-8,16$, recovering sums $12,-4$.
Reading only columns with $x$ even would leave rank one.

## How far the hard panel forces any completion to move

Fix $0<\delta<1$. For any deterministic strategy in
[the rectangular lower bound](erased.md) and any preset catalogue
of $\exp(o(nm))$ raw sign Hadamards of order $n=m^{16}$, the two
indistinguishable panels there may be chosen with this extra property.
In **each** catalogue table, fewer than $\delta n$ rows can be within
$c_\delta\sqrt{nm/\log n}$ edits of **any** sign rows orthogonal to
the panel. Even the approximating rows need not be orthogonal to one
another. Enlarge the catalogue beforehand by all signed permutations
of both axes, at a cost $\exp(O(n\log n))$ absorbed by its size bound.

Only the initial random rows $F=(f_i)_{i=1}^m$ in the construction
are needed. The panel contains these rows multiplied by the same
sign word $u$ on both transcripts. Undo $u$ on the comparison rows
and use the enlarged catalogue. We show two estimates under independent
fair signs for $F$. Conditioning the initial rows in sequence as in
[the extension proof](erased.md#existence-on-an-adaptive-transcript)
costs at most $\exp(O(m^2\log n))$ in failure probability on histories
that pass the prefix tests, by (6) there. Both estimates survive this
cost. Later choices of the mates do not affect them.

**Many large correlations.** Uniformly over the enlarged catalogue
and every subset $R$ of at least $\delta n$ rows of a reference $B$,
$$
       \sum_{r\in R}\sum_{i=1}^m |\langle f_i,B_{r,:}\rangle|
                  \ \ge\ c'_\delta\, m n^{3/2}.                    \tag{1}
$$
To check this let $N=mn$ and flatten $FB^\top/\sqrt n$ into a vector
$w$ of Euclidean norm $\sqrt N$. This is an orthogonal image of $N$
independent signs. For any fixed orthogonal projection $P$ of rank
$r$, and $0<\lambda<1/2$,
$$
       {\mathbb E}\exp(\lambda\|Pw\|^2)\le(1-2\lambda)^{-r/2}.
$$
Indeed express the exponential as the average of
$\exp(\sqrt{2\lambda}\langle G,Pw\rangle)$ for a standard Gaussian
vector $G$. Average the signs first using $\cosh x\le \exp(x^2/2)$,
then integrate the $r$ Gaussian coordinates on the range of $P$.

For the coordinates outside $R$ the rank is at most $(1-\delta)N$.
With $\lambda=\delta/16$, the chance that they carry more than
$(1-\delta/2)N$ squared norm is $\exp(-\Omega_\delta(N))$ by Markov's
inequality and $-\log(1-2\lambda)\le2\lambda+4\lambda^2$. Also, with
the same failure bound, **no** subset of $\lfloor\epsilon N\rfloor$
coordinates carries $\delta N/4$ squared norm, for sufficiently small
fixed $\epsilon=\epsilon(\delta)>0$. Use $\lambda=1/4$ and a union
bound over at most $\exp(\epsilon N\log(e/\epsilon))$ subsets.
Both estimates hold simultaneously for the catalogue and all $R$
since their number is $\exp(o(N))$. After removing the largest
$\lfloor\epsilon N\rfloor$ coordinates in magnitude, the remaining
ones have magnitude at most $1/\sqrt\epsilon$ and those in $R$
carry at least $\delta N/4$ squared norm. Their absolute sum gives
(1) on rescaling.

**How much a few edits can cancel.** Uniformly over $s\in\{\pm1\}^m$
and column sets $D$,
$$
       \sum_{j\in D}|s^\top F_{:,j}|
             \le C\sqrt{m\log n}\,(|D|+m^2).                      \tag{2}
$$
For $d=|D|\ge m^2$ and fixed signs on $D$ as well, the signed sum
has the tail of $md$ independent signs. At $C d\sqrt{m\log n}$ its
two-sided tail is at most $2\exp(-C^2d\log n/2)$. Union over
$2^{m+d}\binom nd$ choices at each $d$ and take $C$ sufficiently
large to absorb the conditioning cost above. Enlarge smaller sets
to $m^2$ sites. This estimate uses no comparison table.

If $B_{r,:}$ becomes orthogonal to all $f_i$ by changing signs on
$D_r$, then
$$
 \sum_i|\langle f_i,B_{r,:}\rangle|
       =2\max_{s\in\{\pm1\}^m}\sum_{j\in D_r} B_{rj}s^\top F_{:,j}
       \le 2C\sqrt{m\log n}\,(|D_r|+m^2).
$$
Summing over any $\delta n$ or more such rows and applying (1)
forces $\sum_r |D_r|=\Omega_\delta(n^{3/2}\sqrt{m/\log n})$,
since $m^2=o(\sqrt{nm/\log n})$. This proves the claimed individual
threshold by choosing $c_\delta$ sufficiently small.

The two results concern different ranges of edits. Neither gives a
lower bound for scalar access to a square matrix or resolves
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Can
one exploit the actual complementary entries to find a spanning
set when no useful reference is available?

## A charged version with a noisy residual at Walsh

For a public Walsh reference of order $n=2^w\ge2$ keep the same
complement assumption and a known upper bound $L$ as above. Assume
the entries of $e$ are integers in $[-M,M]$ for known $1\le M\le n^C$
with $C$ fixed. Let $r$ be a supplied upper bound on the number of
unmarked arbitrary errors in the given vector $\widetilde g$ estimating $X^\top e$, with $16hr\le n$.
Deterministic recovery uses
$$
 \widetilde O\big(n+h\min(n,L^4+h r)\big)
$$
[charged work](../kh-sprint-2026-12-19/h1/scan.md#statement)
including construction and a single batch of sign probes. In
particular the price is near-linear for
$$
 h^3\le n,\quad b=O(\sqrt{n/h}),\quad
 T=O(n^{5/4}/h^{3/4}),\quad r=O(n/h^2)
$$
subject to the displayed restriction on $hr$. In the
[two-estimate task](../hs-safe/repair.md) the forward errors must be
contained in the marked rows. Use their corrections for $e$ and
$n\mathbf1-v$ for $\widetilde g$ given the transposed estimate $v$.
Acquiring the estimates and marks is a separate question.

### Distinct sampling sites

Take the least $k\ge1$ with $2k\le w$,
$2^{2k}\ge16hr$ and $2^k\ge4(w-2k)L^2$. If none exists take every
column. Otherwise use the following variation on the
[small-bias list](../hs-pair/grid.md#a-one-sided-schedule). For all
ordered pairs $a,b'$ in a binary field of size $2^k$ take the $w$ bits
$$
      \big(a,b',(\ell(a(b')^i))_{1\le i\le w-2k}\big),
$$
using a polynomial basis and any fixed nonzero binary linear
functional $\ell$. The first $2k$ bits guarantee distinct sites.
For any nonconstant Walsh character the average has absolute value at
most $(w-2k)/2^k$. In fact every linear functional of $a$ is uniquely
$\ell(ac)$ for a field element $c$, by invertibility of multiplication
by nonzero elements. Averaging over $a$ gives zero except at roots of
a polynomial in $b'$ of degree at most $w-2k$. If it is identically
zero, only a nonzero linear functional on $b'$ remains.

The list size $q$ satisfies $16hr\le q$ and
$q=O(\min(n,w^2L^4+hr))$ by considering the first power of four at
least $\max(16hr,16w^2L^4)$. Even trying all monic binary polynomials
of degree $k$ and testing division by monic polynomials of degrees up
to $k/2$ fits $\widetilde O(q)$ work to find an irreducible polynomial.
All address computations use $O(\log n)$ bits.

Write $P=X_{:,J}$ for the sampled panel. For a unit vector $v$, use
the coefficients $a$ of $X^\top v$ in reference orientation as in the
first proof. Column signs disappear on squaring. The product of two
distinct Walsh characters is nonconstant, so
$$
 \left|q^{-1}\|P^\top v\|^2-1\right|
       \le (4L^2)^{-1}\sum_{i\ne j}|a_i a_j|\le1/4.
$$
The full list also passes this test.

### Clipped corrections

Start with $u=0$, $R=hM$ and maintain $\|e-u\|_2\le R$. Put
$H=\lceil\sqrt h\rceil$ and update
$$
 u\ \gets\ u+q^{-1}P\,\operatorname{clip}_{[-HR,HR]}
                               (\widetilde g_J-P^\top u).
$$
The true residual is unchanged by clipping. On the corrupted sites
the clipped residual differs from the true one by at most $2HR$.
Thus the new error has norm at most
$$
   \|I-PP^\top/q\|R+2HRr\sqrt h/q\le R/2.
$$
Halve $R$ and repeat until $R<1/2$, then round each entry to its
nearest integer by binary search. Each step costs $O(hq)$ and there
are $O(\log(2n))$ steps. In particular the transpose mistakes need
no known bound on their magnitudes.

### Small replay

At $n=128$ take the Walsh table with column zero negated, mark rows
0 and 64, and allow two arbitrary corruptions. Here $L^2=2$, $k=3$
and $q=64$. This checks every character bias, the exact sums
$(126,-2)$ and the contraction with both corruptions on sampled sites.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as Q
def low_product(a, b):
    z = 0
    for i in range(3):
        if (b >> i) & 1:
            z ^= a
        a <<= 1
        if a & 8:
            a ^= 11
    return z & 1
J = [a + 8*b + 64*low_product(a,b) for a in range(8) for b in range(8)]
def W(i,j):
    return (-1)**((i & j).bit_count())
assert len(set(J)) == 64
assert max(abs(sum(W(i,j) for j in J)) for i in range(1,128)) == 8
X = [[W(i,j)*(-1 if j == 0 else 1) for j in range(128)] for i in (0,64)]
e = list(map(sum,X))
assert e == [126,-2]
g = [sum(t*row[j] for t,row in zip(e,X)) for j in J]
g[0],g[1] = -10**10,10**10
u,R = [Q(0),Q(0)],Q(256)
while R >= Q(1,2):
    d = [max(-2*R,min(2*R,t-sum(x*row[j] for x,row in zip(u,X))))
         for j,t in zip(J,g)]
    u = [x+sum(row[j]*v for j,v in zip(J,d))/64 for x,row in zip(u,X)]
    R /= 2
    assert sum((x-y)**2 for x,y in zip(u,e)) <= R**2
assert list(map(round,u)) == e
print('Walsh sampling and clipped corrections passed')
PY
~~~
