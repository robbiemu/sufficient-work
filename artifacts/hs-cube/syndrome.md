# Exact images from a few rows of the supplied table

Suppose we can predict the signs in each row up to polylogarithmically
many errors. Their locations can be completely unknown and a column
can be entirely wrong. Orthogonality lets us measure the errors in
**every row** by reading a small set of actual rows. Each measured row
gives a linear equation for each error vector, called a syndrome below.
We construct the measurements deterministically, including the work
to select them.

This gives a scalar alternative to the sparse correction in the
[binary predictor](panel.md#polylogarithmic-error). There the measurements
include products by the unknown matrix on many short inputs. Here the
predictor needs a fast linear circuit. We give a family in which it is
built from scalar reads despite a hidden row permutation, hidden signs
on both axes and a change of linear rank. In particular we can get an
exact image on **any** requested support, even one confined to the
changed part of the table.

## The recovery theorem

Let $A$ be a raw order-$n$ sign Hadamard, accessed by individual signs.
Let $B\ge1$ be a known integer of polylogarithmic size in $2n$. Suppose
in $\widetilde O(n)$ charged work we can deterministically construct a linear circuit for
a sign matrix $P$ such that
$$
        |\{j:P_{ij}\ne A_{ij}\}|\le B \qquad\text{for every }i.       \tag{1}
$$
There is no orthogonality hypothesis on $P$. Include reading or
generating the entire circuit, constants and wires in the charge. Use
the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement)
including operations on large integer registers. Then deterministically,
in $\widetilde O(n)$ total work including all scalar probes, we can

* compute $Az$ exactly on any polynomially bounded integer vector $z$
  without listing the changes, or
* recover the sparse changes explicitly, giving a linear circuit of
  size $\widetilde O(n)$ for $A$ and its transpose.

For a nonempty requested set $S$ of size $k$, one direct application
returns a direction $v$ and its exact raw image with
$$
   \operatorname{supp}v\subseteq S,\qquad
   \|v\|_\infty\le1,\qquad
   \|v\|^2\ge k/\mathrm{polylog}(2n),\qquad
   \|Av\|_\infty\le\sqrt k .                                        \tag{2}
$$
In particular this pays for the images used in
[fractional rounding](../hs-structure/motion-products.md) on this
promise. The full circuit also gives the sharp shared
[HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on
$m$ arbitrary real inputs in $\widetilde O(mn)$ including setup.

### Packed calculations used in the proof

We use [one-axis Chinese remaindering](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding).
For at most $n$ indices $i$, pack the integers $v_i$ as $\sum_i E_i v_i$
where $E_i$ reduces to one at its own prime power and zero at the others.
Take each modulus greater than twice the final absolute bound for its
index. We only need bounds of polylogarithmic bit length. Thus the product
of all moduli has $\widetilde O(n)$ bits. The cited construction charges
the sieve, idempotents, one root division and a remainder tree per
decoded sum. We never reduce all $n$ intermediate registers individually.

For example, if an integer matrix $M$ with polynomially bounded entries
has a fast linear circuit, applying $M^\top$ to $E$ gives one packed
register per column, with residues $M_{ij}$. Transposition reverses the
[linear circuit](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes).
We can compute all $\sum_j M_{ij}^{2h}$ in one such calculation for
polylogarithmic $h$ by powering the column registers and summing before
decoding. Products by diagonals, restrictions to subsets and compositions
of a constant number of fast circuits are available. The circuit runs on
exact registers and only its final integer values are used for residues.

We also use polynomials on an integer interval $[-u,u]$ of polylogarithmic
radius. Interpolate any prescribed values in $\{-1,0,1\}$ on these
points, multiplying the polynomial by $(2u)!$ to clear denominators.
Indeed the denominator for a Lagrange term at $j$ divides $(2u)!$
since its magnitude is $(u+j)!(u-j)!$. The degree is at most $2u$ and
all coefficients have $O(u\log(2u))$ bits. Divide by the common factor
after decoding, allowing for it in the modulus bound. These expressions
and the products in the panel construction below multiply at most
polylogarithmically many packed inputs per term and use only polynomial
or polylogarithmic-bit scalar coefficients. Their integer registers
and the root division therefore cost at most $\widetilde O(n)$ bits
and $\widetilde O(n)$ operations respectively. This is an arithmetic
bound, with no corresponding bit-time claim. The register bound
covers the packed calculations outside the supplied circuits. It does
not restrict their internal exact-real registers.

## Choosing reliable measurements

Put $Q=16B$, $\eta=1/(8Q)$ and $t=8Q^2\lceil\ln(2n)\rceil$. Take
$n\ge16Qt$, using a scan for bounded smaller orders. First remove a
few problematic columns of $P$. Write $G=P^\top P$. Mark column $j$
when
$$
       \sum_{l\ne j} G_{jl}^{2h}\ge(\eta n)^{2h},
       \qquad h=\lceil 2\ln(2n)\rceil .                              \tag{3}
$$
This uses the packed calculation above, subtracting $n^{2h}$ for the
diagonal. Unmarked pairs have $|G_{jl}|<\eta n$. A marked column has
a partner with $|G_{jl}|>\eta n/2$ because $n\,2^{-2h}<1$.

For the proof call a column heavy if it differs from $A$ more than
$\eta n/16$ times. At most $16B/\eta$ are heavy by (1). Two light
columns have absolute inner product at most $\eta n/4$ by orthogonality
of $A$. For any heavy column $P_l$, each light partner $j$ with
$|G_{jl}|>\eta n/2$ has $|\langle A_j,P_l\rangle|>\eta n/4$, writing
subscripts for columns. The sum of the squares of the latter inner
products over all $j$ is $n^2$. This permits at most $16/\eta^2$
such partners. Thus (3) marks $O(B^4)$ columns.

### A panel with small pair correlations

On any specified set of columns with distinct-pair correlations bounded
by $\eta n$ in absolute value, choose $t$ **distinct** row indices $J$
so that
$$
       \left|\sum_{p\in J}P_{pj}P_{pl}\right|<2t/Q
                           \qquad(j\ne l).                          \tag{4}
$$
This step uses only the predictor circuit. For a partially selected
panel $I$, use the potential
$$
 \Phi_I=\sum_{j\ne l}\sum_{\sigma=\pm1}
          \prod_{p\in I}(1+\sigma P_{pj}P_{pl}/Q)
$$
on the specified columns. Over an unused uniform row the mean product
of a column pair has absolute value at most
$(\eta n+t)/(n-t)\le1/(2Q)$. Choose a row for which the next potential
is at most the average. The final potential is at most
$2n^2\exp(t/(2Q^2))$. Violating (4) would give one term at least
$\exp(t/Q^2)$ by choosing the appropriate $\sigma$ and using
$\ln(1+x)\ge x-x^2$ for $|x|\le1/2$. This exceeds the bound.

To make this choice cheaply, bisect the unused rows, keeping the part
of lower average, down to one row. For a part $L$ we need the varying
term of the sum of next potentials, up to a common positive factor.
This is
$$
   \sum_{j\ne l} (P^\top 1_L P)_{jl}
       \sum_{\sigma=\pm1} \sigma
       \prod_{p\in I}(Q+\sigma P_{pj}P_{pl}),                        \tag{5}
$$
where $1_L$ is the diagonal selector. Pack $j$ on the specified
columns, putting zeros elsewhere in the input to $P^\top 1_L P$.
Obtain each selected row of $P$ by applying $P^\top$ to a unit vector.
For each $p\in I$ pack $P_{pj}$ once. For each specified $l$ form
the two products with these packed values and the ordinary $P_{pl}$,
multiply the signed difference by the packed Gram column, then sum
on $l$ and decode. Subtract the known diagonal terms and sum on $j$.
Before diagonal subtraction each unpacked sum has magnitude at most
$2n^2(Q+1)^t$. Each bisection costs $\widetilde O(n)$, and there
are only $O(t\log(2n))$ bisections. For a Hadamard predictor we can
also apply this construction to its transpose on all columns.

### Actual rows measure every error vector

Use (4) on the columns surviving (3). Read $A$ on the resulting
$t$ rows, and mark every further column with more than $t/(32B)$
errors on the panel. There are at most $32B^2$ by (1). Read all
marked columns in full. Let $R$ be the remaining column set and
$F=A[J,R]$. On $R$ the absolute inner products between distinct
columns of $F$ are at most
$$
                      2t/Q+4t/(32B)=t/(4B).
$$
Define $D=(P-A)/2$. For each $p\in J$ compute all the integers
$$
 \begin{aligned}
 y_{ip}&=\sum_{l\in R}D_{il}A_{pl}\\
       &=\tfrac12\left(\sum_{l\in R}P_{il}A_{pl}
             -n\,1_{i=p}+\sum_{l\notin R}A_{il}A_{pl}\right).        \tag{6}
 \end{aligned}
$$
The second line follows from **actual** orthogonality. Its first sum
uses one predictor circuit evaluation with the measured row masked
to $R$. The last uses only fully read columns. This costs
$\widetilde O(n)$ for all $t$ rows, and $|y_{ip}|\le B$.

For $j\in R$ put $c_{ij}=\sum_{p\in J} y_{ip} F_{pj}$, using the
physical indices of $F$. The contribution of $D_{ij}$ is $tD_{ij}$.
The at most $B$ other terms contribute together at most $t/4$ in
magnitude. Consequently
$$
            |c_{ij}/t-D_{ij}|\le 1/4 .                              \tag{7}
$$
In particular $D_{ij}$ is given by the values $-1,0,1$ separated by
thresholds $-t/2,t/2$ on $[-tB,tB]$. Ties may return zero.

## Computing one image or all the corrections

Pack $i$ in each of the $t$ vectors $y_{:p}$. For each $j\in R$
form the packed linear combination defining $c_{:j}$ and evaluate
the cleared threshold polynomial from (7). Multiply by $z_j$ and
sum over $R$ **before** decoding. The unscaled answers are bounded by
$B\|z\|_\infty$. This computes $(D_{:,R}z_R)_i$ simultaneously, using
$\widetilde O(n)$ operations. On the marked columns use the actual
entries directly. Subtract twice the correction from the predicted
product on $R$ to obtain the exact $Az$.

For (2) use the [linear circuit selector](../kh-sprint-2026-12-19/h1/circuit.md)
on $P$ with the single indicator of $S$. For its signed indicator $z$,
$$
       \|Az\|_\infty\le\sqrt{2k\ln(4n)}+2B .
$$
Compute the exact product just described and divide both $z$ and $Az$
by $\sqrt{2\ln(4n)}+2B$. This supplies (2), including for singleton
requests. No other image is requested from the supplied table.

For full recovery use the same calculation on indicators. For each of
the first $1+\lceil B^2\log_2(2n)\rceil$ primes take every residue class
of the column indices, also intersecting each class with each index
bit equal to one. There are polylogarithmically many such inputs by
the sieve bound in the CRT construction. As in the
[action learner](actions.md#estimating-an-action-and-learning-from-a-wrong-row),
some prime separates the at most $B$ nonzeros on any given row since
a difference of indices has at most $\log_2 n$ distinct prime factors.
Maximizing the number of nonzero plain bucket sums on that row therefore
selects a separating prime. In each occupied bucket the bit sums divided
by the plain sum recover the index. Store the plain sum as the signed
correction. This gives $A=P-2D$ by a circuit of the claimed size.
The same selector now gives the sharp HS guarantee on $A$.

## Obtaining the predictor from scalar signs

Here is a raw promise where the orientation, row labels and errors
are all unknown. Let $T$ be a public sign Hadamard with a linear
circuit constructible in $\widetilde O(n)$ time. Suppose the input $A$
differs in at most $b$ places per row from
$$
               \alpha_i\beta_j T_{\pi(i),j},                       \tag{8}
$$
where $\pi$ is any permutation, $\alpha,\beta$ arbitrary signs and
$1\le b=\mathrm{polylog}(2n)$ a given bound. The column order is
public. One true template label $\pi(i_0)$ is sufficient to construct
(1) with $B=2b$. We next give two ways to obtain it from entries.

Read actual row $i_0$. Set $\widehat\beta_j=A_{i_0j}T_{\pi(i_0),j}$.
This differs from $\alpha_{i_0}\beta$ in at most $b$ positions.
Choose $t$ **columns** of $T$ by (4) applied to $T^\top$, and read
these columns of $A$. On the panel the row $A_i\odot\widehat\beta$
is within $2b$ entries of $\alpha_i\alpha_{i_0}T_{\pi(i)}$.
The correct signed correlation is at least $t-4b$, and every other
base label has absolute correlation below $2t/Q+4b<t/2$. Thus
thresholds $\pm t/2$ recover both the label and relative sign.

Pack the physical rows on the measured columns. For each template
label generate the corresponding packed correlations by linear
combination, with coefficients from the $t$ full template columns
obtained by unit circuit applications. Interpolate the signed threshold
and its absolute value on $[-t,t]$. Sum the former over labels and
the latter weighted by label index. Two decodings give all signs and
labels, in $\widetilde O(n)$ work. The resulting table with column
signs $\widehat\beta$ meets (1). A different template labelling related
to the true one by a fixed permutation of rows realized by column signs
works equally well, by absorbing those signs in (8).

### Finding an anchor from separated row products

For a sign Hadamard $U$ of order $N$ suppose every four distinct
rows have absolute sum of their entrywise product at most $N/2$.
Suppose a measured sign word $z$ agrees, up to one sign and at most $2b$
errors, with a product of two distinct rows of $U$, where $N\ge32b$.
We recover the unordered pair by forming the packed row power sums
of
$$
             M=U\operatorname{diag}(z) U^\top ,
             \qquad h=\lceil8\ln(2N)\rceil .
$$
The two correct ordered entries have magnitude at least $7N/8$.
All others have magnitude at most $5N/8$, by the four-row condition
or by orthogonality when an index repeats. Exactly two row sums
$\sum_j M_{ij}^{2h}$ reach $(7N/8)^{2h}$ since
$N(5/7)^{2h}<1$. This costs $\widetilde O(N)$ using a fast circuit
for $U$.

If $T$ itself has the four-row property, take three physical rows.
In each pair their product cancels the column signs and has at most
$2b$ errors. Intersect the two recovered label pairs sharing the first
row to get its label. The next example uses the property on only
one block.

### A hidden high-rank change

Let $n=2N$, and use public order-$N$ sign Hadamards $C,U$ with fast
circuits, $U$ satisfying the four-row condition. Take
$$
                  T=\begin{pmatrix} C&U\\ C&-U\end{pmatrix}.        \tag{9}
$$
Rows have labels $(r,e)$ with $e\in\{0,1\}$. Products of the two
rows at the same $r$ are identical across $r$, so the preceding
test on the full template would fail. Instead read five arbitrary
distinct physical rows. The absolute sum of each pair product on
the first half is at least $N-4b$ for equal $r$ and at most $4b$
otherwise. Select three with distinct $r$. Apply the pair recovery
to the second half to learn the base label of the first of these.
Its bit $e$ may be set to zero since flipping all the bits just
negates the second half of the columns. This pays for the anchor
and hence for the entire recovery, with no supplied product by $A$.

In particular take the [skew construction](../hs-structure/masks.md#rectangles-and-an-exact-boundary)
$C_1=[1]$,
$$
 C_{2s}=\begin{pmatrix}C_s&C_s\\-C_s^\top&C_s^\top\end{pmatrix}.
$$
The recursion gives $C+C^\top=2I$ and orthogonal rows, and applies
the two child circuits to the sum and difference of the input halves.
Replacing $C$ by $-C^\top=C-2I$ in (9) gives a Hadamard with exactly
one change per row, on $N$ different columns. Relative to that hidden
signed template, the half-difference has real rank $N$ and the change
indicator has binary rank $N$. The inferred predictor can differ from
the template.
For the bits $K$ of either $C$ or $-C^\top$ we have
$K+K^\top=\mathbf1\mathbf1^\top+I$ over the binary field, of rank
$N$ for even $N$. Thus $K$ has rank at least $N/2$. Axis signs or
dephasing add a matrix of binary rank at most two. This is an
example inside the promise of **arbitrary** legal $b$ changes per
row, with any hidden row order and both sign vectors.

The second half in (9) is exposed in the sense that its coordinates
and template are public. On the displayed skew replacement one could
seek a single full-width move using that half alone. Such a move
need not serve supports inside the first half. Equations (6)–(7)
pay for the product on those supports as well, for all the admitted
errors in either half.

### Explicit choices for the separated block

One can use the [typical partial spreads](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums)
with their direction signs public. Here is also a uniform choice
requiring no list of signs. Take $q=2^a$ with odd $a$, $N=q^2$ and
$\chi(z)=(-1)^{\operatorname{Tr}(z)}$ for the absolute field trace.
On the additive group of $\mathbb F_q^2$ use
$$
       U_{u,v}=f(u+v),\qquad
       f(x,y)=
       \begin{cases}\chi((x/y)^3),&y\ne0,\\1,&y=0.\end{cases}
$$
Cubing permutes the field since $3$ is coprime to $q-1$. Thus the
direction signs sum to one. As in the partial spread construction,
$f$ is the sum of the signed direction indicators. Its unnormalized
Walsh coefficients have magnitude $q$ since every nonconstant
character is trivial on exactly one direction, while the constant
uses the sign sum. This proves orthogonality and gives the circuit
by Walsh convolution. Generating the field by trying monic binary
polynomials of degree $a$ and testing divisors up to degree $a/2$
costs $\widetilde O(q^{3/2})$, within budget.

For four distinct translates $(u_i,v_i)$ fix $y$ away from the at
most four poles $v_i$. The phase of their product is
$Lx^3+Mx^2+Rx+S$, with
$$
      (L,M,R,S)=\sum_{i=1}^4
           \frac{(1,u_i,u_i^2,u_i^3)}{(y+v_i)^3}.
$$
If a pole occurs an odd number of times then $L$ is a nonzero
rational function and vanishes at only $O(1)$ values by bounded
degree. For $L\ne0$ square the character sum in $x$, writing the
other variable as $x+h$. The terms involving $x$ in the resulting
phase are $Lh x^2+Lh^2 x$. By trace invariance under squaring the
inner sum vanishes unless $Lh=(Lh^2)^2$. Only $h=0$ and $h^3=1/L$
qualify, giving an absolute bound $\sqrt{2q}$ on the original sum.

If all pole multiplicities are even, $L=0$ and the sum in $x$
vanishes unless $M=R^2$. If any group of equal $v_i$ has nonzero
sum of $u_i$, the sixth-order pole in $R^2$ there proves this is a
nonidentity, with only $O(1)$ solutions. Otherwise all four $v_i$
must be equal, since a two-element group would have distinct $u_i$.
Now $\sum_i u_i=0$ and
$$
     S=\frac{(u_1+u_2)(u_1+u_3)(u_2+u_3)}{(y+v_1)^3}.
$$
The numerator is nonzero. Summing $\chi(S)$ over nonpoles gives
$-1$ by the cube permutation, cancelling the contribution of the
pole after summing over $x$. These cases give absolute four-row
sums $O(q^{3/2})$, below $N/2$ at all sufficiently large orders in
this sequence.

## Finite replay and a boundary

At order 16 take $A=-C^\top$ and replace column zero of $C$ by its
column one for the predictor. Then $B=2$ works. Test (3) marks the
duplicate columns. Use the first fifteen actual rows on the others.
Any pair of actual columns has absolute inner product one on that
panel by deleting the last term of their zero inner product, enough
for (7). In particular the last row's diagonal error can be decoded
without reading that entry. With just row zero, its single syndrome
is a sign. Every candidate position then has correlation of magnitude
one, so thresholding falsely reports all fourteen as changed.

Run this block with Python 3.11 or newer. The first part checks the
packed polynomial and recovered product against direct arithmetic.
It uses the stated finite panel in place of the large-order selection
schedule. The second checks two anchor pairs of the cubic spread on
$\mathbb F_{32}$ with field polynomial $x^5+x^2+1$, comparing each
pair with every other unordered pair. The expected output is
~~~
2 14 1 14
224 224
~~~

~~~python
from itertools import combinations
from math import factorial, prod

def skew(n):
    if n == 1:
        return [[1]]
    c = skew(n // 2)
    return [r + r for r in c] + [[-v for v in r] + list(r) for r in zip(*c)]

n = 16
I = range(n)
C = skew(n)
A = [[-C[j][i] for j in I] for i in I]
P = [[r[1]] + r[1:] for r in C]
assert all(sum(A[i][j]*A[p][j] for j in I) == n*(i == p)
           for i in I for p in I)
assert max(sum(x != y for x, y in zip(r, s)) for r, s in zip(A, P)) == 2
G = [[sum(r[j]*r[l] for r in P) for l in I] for j in I]
E = [j for j in I if sum(G[j][l]**14 for l in I if j != l) >= (n/256)**14]
assert E == [0, 1]
R = [j for j in I if j not in E]
t = 15
J = range(t)
y = [[(sum(P[i][j]*A[p][j] for j in R) - n*(i == p)
       + sum(A[i][j]*A[p][j] for j in E)) // 2 for p in J] for i in I]
err = max(abs(2*sum(y[i][p]*A[p][j] for p in J) - t*(P[i][j]-A[i][j]))
          for i in I for j in R)
assert 2*err <= t

u = 2*t
scale = factorial(2*u)
values = [int(2*x > t) - int(2*x < -t) for x in range(-u, u+1)]
coefs = []
while values:
    coefs.append(values[0]*(scale // factorial(len(coefs))))
    values = [b-a for a, b in zip(values, values[1:])]

def polynomial(x):
    a = 0
    for k in reversed(range(len(coefs))):
        a = coefs[k] + (x+u-k)*a
    return a

z = [(7*j % 13)-6 for j in I]
moduli = []
for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53]:
    m = p
    while m <= 4*scale*max(map(abs, z)):
        m *= p
    moduli.append(m)
M = prod(moduli)
codes = [(M//m)*pow(M//m, -1, m) for m in moduli]
packed = [sum(codes[i]*y[i][p] for i in I) for p in J]
root = sum(z[j]*polynomial(sum(packed[p]*A[p][j] for p in J))
           for j in R) % M
for i, m in enumerate(moduli):
    residue = (root + m//2) % m - m//2
    assert residue % scale == 0
    out = (sum(A[i][j]*z[j] for j in E) + sum(P[i][j]*z[j] for j in R)
           - 2*(residue//scale))
    assert out == sum(A[i][j]*z[j] for j in I)
print(len(E), len(R), err//2, sum(abs(y[-1][0]*A[0][j]) for j in R))

def mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a = (2*a) ^ (37 if a & 16 else 0)
        b //= 2
    return r

def trace(x):
    y = x
    for _ in range(4):
        x = mul(x, x)
        y ^= x
    return y

V = range(1024)
f = []
for v in V:
    a, b = divmod(v, 32)
    h = next((s for s in range(32) if mul(s, b) == a), 0)
    f.append(trace(mul(mul(h, h), h)) if b else 0)
rows = [sum(f[x ^ y] << y for y in V) for x in V]
assert all((rows[0] ^ r).bit_count() == 512 for r in rows[1:])
print(*(max(abs(1024-2*(rows[0]^rows[j]^rows[r]^rows[s]).bit_count())
            for r, s in combinations(V, 2) if (r,s) != (0,j)) for j in (1,2)))
~~~

Condition (1) is substantive. Recovering a predictor with this accuracy
and a cheap circuit from an arbitrary sign Hadamard remains open. The
example gives no procedure for an arbitrary hidden column permutation.
