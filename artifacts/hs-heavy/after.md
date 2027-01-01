# Exact prefix energies in fewer than one product per heavy row

In the [two-set test](../../docs/hs-pair.md#next-investigation), write
$r=\sqrt n$, $h=2r$, $n=16^d$, and $A=[F_R;(FD)_T]$ in raw units.
Give each displayed row a nonnegative integer weight $w_i\le n^C$ for
fixed $C$. Write $a_j$ for column $j$ of $A$ and use the weighted
inner product and squared seminorm on these columns.

**Unconditional upper bound.** In any prescribed order, choose signs
such that for **every** prefix
$$
      \left\|\sum_{j\le l} z_j a_j\right\|_w^2\le l\sum_i w_i.       \tag{1}
$$
Thus with unit weights the final raw energy is at most $2n\sqrt n$.
The algorithm can stop after any prescribed support. It needs no
[decoder assumption](universal.md), no signing primitive and no
scalar probes of the table. Two extra forward products through $F$,
with signs on the chosen support and zeros elsewhere, return the
two full reports, if wanted.

| Inputs to $F^\top$ | Products | Other charged operations |
| --- | ---: | ---: |
| Polynomially bounded integers | $O(h/\log n)$ | $O(nh/\log n)$ |
| Ternary | $O(h/\log n)$ | $O(nh\log n)$ |
| Ternary, smaller groups | $O(h/\log\log n)$ | $O(nh/\log\log n)$ |

These are asymptotic bounds in the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
All product inputs for selection are fixed in advance. No orthogonality
is used for the upper bounds. Only the *logarithm* is saved in the
first row, even if one counts a product as just $n$ operations.
These procedures still acquire enough information to reconstruct
the entire panel. There is a matching limitation on using only the
product entries in the current prefix, given below.

## Computing the greedy comparison without unpacking every sign

Form groups of $t$ rows separately in each panel, padding the last
group with known positive signs of weight zero. Use $t=\lfloor
(\log_2 n)/16\rfloor$ at sufficiently large orders. Let $N=2^t$ and
$m=2\lceil r/t\rceil$. In group $b$ record the column's signs by
a label $u_{bj}\in[0,N)$ whose bit $i$ is one at a positive sign,
starting at bit zero. A transpose product with coefficients $2^i$
on the physical rows supplies all the signed sums for one group,
after multiplying by the known $D_{jj}$ in the second panel and
adding any padded terms. Add $N-1$ and divide by two to get each
label. This alone would save no work if we then read every bit.

Here is one way to do all the signed comparisons at a cost linear
in the number of labels. It even works for a general label alphabet
$[0,N)$ with a public map from labels to the $t$ signs in the group.
Use $N^2\le n^{1/8}$ and $t=O(\log n)$. For each group let
$H_b(u,v)$ be the weighted inner product of the two sign patterns.
Choose the radix $L=8nh(1+\max_i w_i)$, $s=N^2-1$, and form the
integer
$$
       W_b = \sum_{u,v=0}^{N-1} H_b(u,v)L^{s-u-Nv}.
$$
Initialize $P_b=0$ for every group. At site $j$ compute
$$
        X_j=\sum_b P_b W_b L^{N u_{bj}},\qquad
        P_b=\sum_{k<j}z_k L^{u_{bk}} .
$$
The signed coefficient at power $s$ is exactly
$$
                   g_j=\sum_{k<j}z_k\langle a_k,a_j\rangle_w .       \tag{2}
$$
Indeed $u+Nv=u_{bk}+N u_{bj}$ forces both label matches.
Choose $z_j$ with $z_j g_j\le0$ and add $z_j L^{u_{bj}}$ to each $P_b$.
The increase of the left hand side of (1) is $\sum_i w_i+2z_j g_j$,
proving the invariant.

All powers in $X_j$ lie in $[0,2s]$. For fixed $b,k$ a given power
receives at most one contribution, so every coefficient has absolute
value below $L/8$. Recover the coefficients from $2s$ down to $s$
by binary search against half-integer multiples of the corresponding
radix power, subtracting the recovered term. All lower terms together
have magnitude below half a unit at that power. This costs
$O(N^2\log n)$ per site. For the two powers depending on an observed
integer label $u$, one may use $\exp(u\ln L)$ and $\exp(Nu\ln L)$
exactly. No comparison tree for an index conversion is required.
The integers have $O(N^2\log n)$ bits. This is an arithmetic saving,
with no claim of comparable bit complexity.

Setting up the pattern tables and weights costs
$O(mN^2\operatorname{polylog}n)$, including ordinary bit expansion
by comparisons. Reading, combining and updating the labels costs
$O(mn)$, and $N^2\log n=o(m)$. This proves the first row of the table.
For nonnegative real weights with a nonzero maximum, scale that
maximum to one and round each weight up to a multiple of
$1/\lceil h/\eta\rceil$, then clear the denominator. This inflates the
right side in original units by at most $1+\eta$ and dominates the
original score. It retains the bounds for $1/\eta$ polynomial in $n$.

## Keeping the inputs ternary

For $q$ a power of two, use a ternary array with $q$ rows
and $b(q)=q(1+\tfrac12\log_2 q)$ columns. Set
$$
 C_1=[1],\qquad
 C_{2q}=\begin{bmatrix} C_q&C_q&I_q\\ C_q&-C_q&0\end{bmatrix}.
$$
In fact if the top and bottom answers are $u,v$, then
$u+v=2C_q x+z$, $u-v=2C_q y+z$ on inputs $(x,y,z)$.
Parity recovers $z$ and subtraction and halving supply the two
smaller products. This is a recursive detecting matrix construction.
Each ternary row is used as input to $F^\top$ on its own group.
Change the output signs by $D$ when needed. Add the known row sums
of the array and halve to pass from the physical signs to their
positive bits, with any missing positions padded explicitly.

For the second row of the table take the largest dyadic $q\le
r/\log_2 r$. Since $b(q)=\Theta(r)$, constantly many groups suffice.
Decode each site separately. At all the levels together there are
$O(q\log q)$ entries to process per group and site, each of polynomial
size. Parity by binary search takes $O(\log n)$ operations per entry.
This gives the claimed charges even with explicit greedy comparisons
on all recovered signs.

For the third row take the largest dyadic $q\le
(\log_2 n)/(128\log_2\log_2 n)$ and let $t=b(q)=\Theta(\log n)$.
Each group of $t$ bits has an answer of $q$ integers between $-t$
and $t$. Add $t$ to each digit and use radix $2t+1$ to form one
label per site for the group. Now $N=(2t+1)^q\le n^{1/16}$ at large
orders. Tabulate its sign pattern by enumerating all $2^t\le N$
binary inputs to $C_q$. All labels produced are distinct by the
decoding argument, so unused labels may be assigned any pattern.
The table is constructed just once in $N\operatorname{polylog}n$
work. Equation (2) applies unchanged. The $qm$ products and the
$O(qmn)$ work assembling their labels dominate the charges.

## A boundary for decisions confined to the first two columns

Prescribe a first pair of columns with $D$ signs $+,-$. Ask only
for their two signs satisfying (1) for $l=2$ and unit weights,
even allowing a factor $1+10^{-5}$. Permit **adaptive** polynomially
bounded integer inputs to $F^\top$, but observe only the entries of each
answer at these two columns. One can also read individual signs
in those columns. If the worst path uses $p$ products and $b$ scalar
reads, then
$$
                        p\log n+b=\Omega(r).                          \tag{3}
$$
This concerns local decisions from the two columns. A forward product
on a coordinate vector would already give a whole column. The
restriction on what the selector can see is essential.

For arbitrary $x,y\in\{\pm1\}^r$ give the first physical column
restrictions $x,x$ on $R,T$ and the second restrictions $y,-y$.
Give them fixed orthogonal signs on the remaining $n-2r$ positions.
The full columns are orthogonal, so these are legal instances. Start
from the constant and a nonconstant Walsh column, permute rows so
their products agree with the prescribed column products, then
sign rows to match the first column. Neither this completion nor
any other column is revealed.

In measured coordinates the two columns are $(x,x),(y,y)$.
If $\sigma$ is the product of the two chosen signs, the energy
divided by its mean is $1+\sigma\langle x,y\rangle/r$.
At each fixed transcript the next response consists of a function
of $x$ and one of $y$, or one bit depending on one of them. Thus
each leaf is a rectangle $X\times Y$ in the two input sets, and
there are at most $2^{O(p\log n+b)}$ leaves.

No leaf can have both sides of uniform measure at least $e^{-r/64}$.
To see this, let $f(y)$ be the minimum Hamming distance to $X$.
Its two one-sided tails at distance $a$ from its mean on a uniform
word are bounded by $\exp(-2a^2/r)$. Indeed revealing one bit
changes the conditional mean by two equally likely opposite increments
of absolute value at most $1/2$. Their exponential moment at $v$
is at most $\exp(v^2/8)$ by the power series for cosh. Multiply
the conditional bounds and optimize the exponential Markov bound.
Since $f$ vanishes on $X$, the supposed measure of $X$ would imply
$\mathbb E f\le r/\sqrt{128}$. The upper tail at $r/4$ then has
measure below $e^{-r/64}$. Thus each of $Y,-Y$ contains a word
at distance less than $r/4$ from $X$. The same leaf would have
inner products above $r/2$ and below $-r/2$, requiring opposite
orientations. Consequently each leaf has measure at most $e^{-r/64}$,
which proves (3).

This rules out a power saving by a prefix procedure that reads
only those two entries before fixing the first two signs with that
guarantee. It leaves use of all the other answer entries, changes
to earlier signs, and the original final-only test open.

## Two small checks

For three-bit patterns, earlier labels $0,3$ with signs $+,-$
and current label $5$ have combined weighted
inner product $-1-(-3)=2$ for weights $(1,2,2)$, so the greedy
rule takes the negative sign. The replay uses all eight patterns,
both panels and padded groups. It compares every decoded comparison
with the explicit gradient and checks (1) at every prefix. It also
exhausts the binary inputs of the three smallest detecting matrices.
The code uses integer powers and division to check the identities,
without timing the arithmetic algorithm.

~~~sh
python3 -B - <<'PY'
from itertools import product
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def pattern(u):
    return [2*((u>>i)&1)-1 for i in range(3)]
def H(w,u,v):
    return dot([a*b for a,b in zip(w,pattern(u))],pattern(v))
assert H([1,2,2],0,5)-H([1,2,2],3,5)==2
def code(q):
    if q==1:
        return [[1]]
    q//=2
    T=code(q)
    return ([v+v+[int(i==j) for j in range(q)] for i,v in enumerate(T)]
            +[v+[-a for a in v]+[0]*q for v in T])
def decode(y):
    if len(y)==1:
        return y
    k=len(y)//2
    u,v=y[:k],y[k:]
    p=[a+b for a,b in zip(u,v)]
    z=[a%2 for a in p]
    return (decode([a//2 for a in p])
           +decode([(a-b)//2 for a,b in zip(u,v)])+z)
for q in (1,2,4):
    C=code(q)
    for x in product((0,1),repeat=len(C[0])):
        assert decode([dot(v,x) for v in C])==list(x)
def sign(x):
    return 1-2*(x.bit_count()%2)
n,r=256,16
D=[sign((37*j+1)%n) for j in range(n)]
assert sum(D)==0
F=[[sign(((13*i+11)%n)&((31*j+3)%n))*sign(i)*sign(j*j)
    for j in range(n)] for i in range(n)]
A=F[:r]+[[a*b for a,b in zip(v,D)] for v in F[r:2*r]]
h=2*r
groups=[list(range(i,min(i+3,k+r))) for k in (0,r) for i in range(k,k+r,3)]
labels=[]
for g in groups:
    y=[sum((1<<l)*F[i][j] for l,i in enumerate(g)) for j in range(n)]
    labels.append([((v if g[0]<r else v*D[j])+(8-2**len(g))+7)//2
                   for j,v in enumerate(y)])
for w in ([1]*h,[(11*i+1)%13 for i in range(h)]):
    L=8*n*h*(1+max(w))
    B=[L**i for i in range(127)]
    W=[]
    for g in groups:
        b=[w[i] for i in g]+[0]*(3-len(g))
        W.append(sum(H(b,u,v)*B[63-u-8*v] for u in range(8) for v in range(8)))
    P=[0]*len(W)
    totals=[0]*h
    for j in range(n):
        y=[v[j] for v in labels]
        X=sum(a*b*B[8*c] for a,b,c in zip(P,W,y))
        for p in range(126,62,-1):
            g=(2*X+B[p])//(2*B[p])
            X-=g*B[p]
        assert g==sum(w[i]*totals[i]*A[i][j] for i in range(h))
        z=1 if g<=0 else -1
        P=[a+z*B[c] for a,c in zip(P,y)]
        totals=[totals[i]+z*A[i][j] for i in range(h)]
        energy=dot(w,[a*a for a in totals])
        assert energy<=(j+1)*sum(w)
    print(len(groups),energy,n*sum(w))
PY
~~~

The expected outputs are `12 352 8192` and `12 2420 50432` for
the number of transpose products, the final weighted energy and its
uniform-sign mean. Can the extra output sites of a physical product
replace the separate descriptions of the two columns needed in (3)?
