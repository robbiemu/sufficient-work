# Hiding a smaller Hadamard from one batch, and repeating

Let $n=16^d$, $r=\sqrt n$, and give the selector the balanced sign
diagonal $D$. Use **any** disjoint sets $R,T$ of $r$ rows each.
The [local two-set test](../../docs/hs-pair.md#next-investigation)
asks the selector for a single final sign $z$ satisfying
$$
        \|1_R Fz\|^2+\|1_T FDz\|^2\le 2(1+10^{-5})nr                 \tag{1}
$$
on every supplied raw sign Hadamard $F$. We also treat
[HS itself](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
with either two flat inputs $\mathbf1/\sqrt n,D\mathbf1/\sqrt n$,
or one normalized indicator of the positive half of $D$.

A deterministic procedure has $s\ge1$ batches. In **each** it can
specify up to $b$ arbitrary entries of $F$ and up to $q$ integer
vectors bounded in magnitude by $n^c$ for any fixed $c\ge0$. It sees
**all** the entries of each product by $F^\top$ on those vectors.
All requests in a batch are fixed before any replies in that batch.
The next batch can use the entire history. Other computation is free.
We do not require reports, prefix guarantees or the use of any
particular kind of mask.

## Consequences

* **One batch, all transpose outputs.** Even with $n$ scattered
  reads, (1) needs $\Omega_c(\sqrt n/\log n)$ products. This matches
  the [upper bound](after.md), which can use ternary inputs. Even
  allowing a sufficiently small constant times $n^{1/6}/\log n$
  products, (1) needs $\Omega_c(n^{4/3})$ scattered reads.
* **One batch for HS.** Either bank above requires
  $\Omega_c(n^{3/2}/\sqrt{\log n})$ scalar reads even allowing a
  sufficiently small constant times $\sqrt n/(\log n)^{3/2}$
  transpose products.
* **Fixed $s$, scalar reads alone.** The respective necessary
  probe counts are
  $$
      \Omega_s\left(n^{1+1/[3(2^s-1)]}\right)
       \quad\text{and}\quad
      \Omega_s\left(n(n/\log n)^{1/[2(2^s-1)]}\right).
  $$
  With transpose products alone, (1) requires
  $\Omega_{s,c}(n^{1/(2s)}/\log n)$ products.
* **Growing $s$.** Even with $b=n\,\operatorname{polylog}n$ and
  $q=\operatorname{polylog}n$ per batch, both tasks require
  $s\ge\log_2\log n-\log_2\log\log n-O(1)$. With only transpose
  products and $q=\operatorname{polylog}n$, both require
  $\Omega(\log n/\log\log n)$ batches.

These restrictions leave unrestricted adaptive HS open. In particular
they impose no lower bound of this order when forward products by $F$
on arbitrary bounded inputs are also available. The proof combines
[hidden children](../hs-flags/rounds.md),
[odd counts](../h-geometry/lines.md) and
[signed relations](../hs-pair/action.md#a-signed-relation-on-any-sufficiently-large-set).
The hidden table will have to retain two particular sets of rows for
(1), while the selector can scatter reads throughout the whole table.

## Quantitative bounds

Put
$$
 L=(c+4)\log_2 n,\qquad Q=\max(1,qL),\quad
 H=\max(Q,b/n),\quad U=\max(Q,\sqrt H),\quad \lambda=\sqrt{2\ln(8n)} .
$$
With $a=2^{s-1}-1$, every successful procedure necessarily satisfies
the corresponding strict inequality
$$
\begin{aligned}
 r&<(2^{20}H)^{3a+1}U &&\text{for (1)},\\
 r&<4\lambda (2^{10}H)^{2^s-1} &&\text{for HS}.                      \tag{2}
\end{aligned}
$$
For $b=0$, or for $s=1$ with $b\le n$, the respective right sides
can instead be taken to be $(2^{16}Q)^s$ and
$4\lambda (2^{16}Q)^s$. All constants here are deliberately loose.
For instance, with $q=0$ the exponent of $H$ in the first bound of
(2) is $3a+3/2=3(2^s-1)/2$. At $s=1$ the factor $HU$ can remain a
small multiple of $r$ with $b$ a small multiple of $n^{4/3}$ and
$Q$ a small multiple of $n^{1/6}$. These substitutions give the
listed consequences, using $U\le H$ for the growing-batch statement.

## What survives one batch

Initially $F$ is a completely free raw sign Hadamard of order $n$.
At the start of a later batch the adversary retains a free raw sign
Hadamard $G$ of order $N$. Its physical row groups $I_g$ are disjoint
of size $P$, and its physical column groups $J_j$ are disjoint of
size $B$. On their Cartesian product
$$
              F_{u,v}=\alpha_u\beta_v G_{g,j}
               \qquad (u\in I_g,\ v\in J_j),                         \tag{3}
$$
with fixed signs. All other entries are fixed. Every $G$ in this
family gives a genuine sign Hadamard with exactly the earlier replies.
We have $PBN=n$. Half of the $N$ column groups contain an odd number
of sites with positive $D$ sign. Initially the groups are singletons,
$P=B=1$, and all signs in (3) are positive.

For (1) also keep at least $m_0$ groups entirely inside $R$ and
$m_0$ entirely inside $T$, with $m_0$ the current reserve. Initially
we have $r$ of each. No reserve is needed for HS.

Once the batch is known, it induces at most $b$ probed cells in
the free table. It also assigns to each row $g$ the integer label
$$
           \ell_g=\left(\sum_{u\in I_g}\alpha_u x_u\right)_x
$$
over the requested transpose inputs $x$. The labels have absolute
entries at most $n^{c+1}$.

### Cancel the transpose inputs

Take a power of two $M\ge 4Q$, and assume $K=N/(2M)$ is an integer
at least four. Among any $3M$ rows, one can select $M$ rows with
signs $\epsilon_g$ so that $\sum_g\epsilon_g\ell_g=0$.

Indeed put $p=M/2$. Color the $(2p-1)$-subsets of $6p$ rows by
their label totals. There are at most $(4pn^{c+1}+1)^q<2^p$ colors.
Within any color containing no two distinct sets intersecting in
$p-1$ places, the matrix $\binom{|X\cap Y|}{p-1}$ over the binary
field is the identity. The expansion of $(1+t)^j$ as a product
of $1+t^{2^i}$ over its set bits shows that in $[0,2p-1]$ precisely
$p-1$ and $2p-1$ have odd binomial coefficient at $p-1$.
Factoring through the inclusion matrix of $(p-1)$-subsets bounds
the size of such a color by $\binom{6p}{p-1}$. But the ratio
$\binom{6p}{2p-1}/\binom{6p}{p-1}$ is at least $2^p$ by the
product formula. Subtracting the two equal totals of a pair with
intersection $p-1$ gives the claimed signed relation.

### Keep the probed cells out

For a full step choose $k=K$. In the last batch we can instead
choose $1\le k\le K$ and vary only $k$ columns of the new table.
Assume
$$
               M\ge 8,\qquad 32 k b/N\le N/8 .                       \tag{4}
$$
For (1) request $m_1\ge1$ reserved groups of each kind at the next
step, with the current reserve satisfying
$$
        m_0\ \ge\ A\,m_1,\qquad A=\lceil128M(1+b/N)\rceil .          \tag{5}
$$
For HS skip this reservation entirely.

First take $m_1$ disjoint signed relations among the $m_0$ rows
available in $R$, then the same in $T$. In either case at least half
the rows have at most $2b/m_0$ probed cells. These suffice for the
successive choices, since $m_0/2\ge(m_1+2)M$. Together the protected
relations touch at most $4m_1 M b/m_0\le N/32$ columns with probes.

Avoid these columns and all those with more than $16b/N$ probes,
the latter at most $N/16$ columns. At least $N/4$ columns of each
parity remain. Choose $k$ disjoint pairs among them. In a full step
choose $K/2$ pairs of unlike parities and $K/2$ pairs of two even
parities. There are enough since $K\le N/16$. This keeps exactly
half odd after taking unions. In the last batch we may take all
$k$ pairs of unlike parities.

The chosen columns together see probes on at most $32kb/N\le N/8$
rows. All protected rows avoid them. Fill out the protected relations
to $K$ disjoint signed relations of $M$ rows apiece, all avoiding
these probes. Fewer than $N/2$ rows have been used before any choice,
leaving at least $3N/8\ge 3M$ available. The number protected fits,
since (5) and $m_0\le N$ give $2m_1 M\le N/64$. The union of the
relations has size exactly $N/2$.

### Realize the freedom in a sign Hadamard

Write old row labels as $(i,l,y)$, with $i$ a bit, $0\le l<M$ and
$0\le y<K$. Assign the rows of relation $y$ to $(1,l,y)$ over all $l$.
Use all other rows in the half $i=0$. Write old column labels as
$(e,f,j)$ with the same dimensions. Assign the $k$ chosen pairs
to $(0,0,j),(1,0,j)$ for $0\le j<k$. Complete both bijections
arbitrarily. Take
$$
 G[(i,l,y),(e,f,j)]
     =\epsilon_{i,l,y}(-1)^{ie}W_M[l,f]\,G_{i,f}[y,j],              \tag{6}
$$
where $W_M$ is raw Walsh with constant first column. The signs in
the first bit's value one are the relation signs. Elsewhere set
them to one. Each $G_{i,f}$ is a raw sign Hadamard of order $K$.
To check orthogonality, sum first over $e$ between distinct $i$,
then over $j$ between distinct $y$ at fixed $i$, then over $f$
between distinct $l$.

Use fixed Walsh children except for $G_{1,0}$. In a full step leave
this entire child free. In the last step take Walsh there with
arbitrary sign changes of its first $k$ columns. No probed cell
depends on the free entries. The varying part of every transpose
answer is zero at **every** output site, since $W_M[l,0]=1$ and
the signed label total in each relation vanishes. This fixes the
whole reply to the batch, even if the layout is disclosed afterwards.

In a full step new physical row groups are unions over the $M$ old
rows of each relation, and new column groups are unions of the
two members of each chosen pair. Multiply $\alpha$ by the relation
signs and $\beta$ by $(-1)^e$. This gives (3) again with
$$
                     (P,B,N)\longmapsto(PM,2B,K).                    \tag{7}
$$
Thus future requests can depend arbitrarily on the answers already
given. In the last step the same formula describes the changing
columns only.

## Forcing a failure after the sign word is fixed

Use all unlike-parity pairs in the last step. Write $P_*$ for the
final row group size. Each of the $k$ final changing column groups
has odd positive count and even total size, so its negative count
is odd too. For any output word $z$, let $f_j,g_j$ be its signed
totals with the final $\beta$ on the positive and negative sites of
such a group. Both are odd. Consequently
$$
                  |f_j+g_j|+|f_j-g_j|\ge 2 .
$$
One of the two sums of absolute values over $j$ is at least $k$.
For the first choose a final row group inside $R$ and for the second
one inside $T$, or choose any row group for HS. By the arbitrary
column signs of the last child, align all changing terms on that
row group, taking account of its Walsh signs. The changing parts
of **all** $P_*$ row responses then have absolute value at least $k$.
There may be additional fixed terms. Also try reversing all $k$
column signs. Averaging the two squared norms cancels the cross
term with the fixed parts, so one completion has raw energy in
(1) at least $P_* k^2$. For HS some row has raw absolute response
at least $k$. For the indicator alone use $|f_j|\ge1$ directly.
A raw peak above $\lambda\sqrt n$ suffices to violate the sharp
bound on either bank, including the indicator before normalization.

The same parity test works for one strictly positive input with
amplitudes $1+1/d_0$ and $1$ on the two halves, for an integer
$d_0\ge1$. Before dividing the amplitudes by $d_0$, the corresponding
subtotal at level pair $(d_0+1,d_0)$ is $d_0(f_j+g_j)+f_j$, an odd
integer. Its raw threshold is at most $(d_0+1)\lambda\sqrt n$ before
normalization. Thus the HS assertions in (2) and for transpose
products alone hold for this bank with $\lambda$ replaced by
$(d_0+1)\lambda$.

## Parameters and accounting

Use (5) backwards from final reserve one. It suffices that the
product of the $A$ factors be at most $r$. Every construction below
uses powers of two for $M$. Whenever the final size computed by
(7) is at least four, all intermediate quotients are integers and
at least four, since the original order is dyadic.

**Only transpose inputs, or one batch with $b\le n$.** In the former
case set $b=0$. Use the least dyadic $M\ge128 Q$ throughout. Then (4)
holds for full steps and $A\le256M\le 2^{16}Q$. If
$r\ge(2^{16}Q)^s$, all reserves fit. With $P_*=M^s$ and
$k=n/(2^s P_*)$, we have
$$
                   P_* k^2=\frac{n^2}{4^s P_*}\ge64^s nr .
$$
The size condition on $k$ follows from the same bound on $P_*$.
For HS the alternative $r\ge4\lambda(2^{16}Q)^s$ gives
$k>\lambda\sqrt n$.

**Full steps with arbitrary mixtures.** Before step $i$ write
$P=P_{i-1}$ for the row group size, $P_0=1$, and $B=2^{i-1}$.
Use the least dyadic $M_i\ge128 HBP$. Then $M_i\ge128b/N$, so (4)
holds for $k=K$. Also $A_i\le2M_i^2$, since $1+b/N\le M_i/64$.
Thus
$$
 P_i\le256H\,2^{i-1}P_{i-1}^2,\qquad
 P_i\le(512H)^{2^i-1}.
$$
For the second bound unroll the logarithms, using
$\sum_{j=1}^i(j-1)2^{i-j}=2^i-1-i$. For HS take all $s$ steps this
way, using unlike pairs at the last step. Then
$2^sP_s\le(2^{10}H)^{2^s-1}$. A violation of the second strict
inequality in (2) would give $k\ge4\lambda\sqrt n$.

**Use fewer column pairs in the last batch for (1).** Use the full
steps through $s-1$. Write $P=P_{s-1}$, $B=2^{s-1}$,
$N=n/(BP)$. For the last step take the least dyadic $M\ge128 U$
and
$$
                    k=\left\lfloor\frac{n}{512 H B^2 P^2}\right\rfloor.
$$
As $M<256 U\le256H$ this is at most $K$, and
$32kb/N\le N/16$. The product of the previous reserve factors is
at most $BP^2$. The last factor is at most $2^{17} U H BP$ by (5).
Assume the first strict inequality of (2) fails. Then
$$
            r\ge (2^{20}H)^{3a+1}U\ \ge\ 2^{18}H U B^4 P^3,
$$
using $P\le(512H)^a$ and $B\le2^a$. This gives enough initial
reserve and makes the expression inside the floor larger than eight.
In particular $k\ge n/(1024 H B^2 P^2)$. The forced energy is at least
$$
 PM k^2 \ \ge\ \frac{n^2 U}{8192 H^2 B^4 P^3}
             \ \ge\ 32nr\,\frac{U^2}{H}\ \ge\ 32nr .
$$
This contradicts (1) and proves the remaining assertion.

## Why the parities and the last batch matter

For example let one changing column group have the four addresses
$(e_1,e_2)$ and signs $\beta=(-1)^{e_1+e_2}$ as in two iterations of
(6). If only $(0,0)$ has positive $D$ sign, then the two signed
subtotals on the constant word are $1,-1$. The contribution for
$z$ can vanish but the one for $Dz$ is two. With $D=(-1)^{e_1}$
both totals vanish instead. Pairing groups of the same parity at
every step could lose the conclusion.

The restriction to $s$ batches is substantive on this construction.
With the layout and all fixed entries disclosed, one further batch
of $k$ scalar probes, one in each changing column group on any one
final row, reads every remaining sign. A forward product on a unit
vector in each such group would do so as well. The question is
whether the algorithm can exploit other physical products or more
adaptive rounds to find a low-energy word without learning this
layout on a general table.

### Exact check of the nested construction

Here $n=256$, both grouping factors are two, and the last step
keeps half the column groups odd. This tests the identities with
explicit null relations outside the asymptotic parameter bounds.
The second product can detect a change hidden from the first.
Both products miss every final change. We check orthogonality and
the simultaneous energy on the four copies of the chosen row.
The bound in the check uses only the eight odd groups.

~~~sh
python3 -B - <<'PY'
from random import Random
rng=Random(7301)
n=256
S=range(n)
def sign(x):
    return 1-2*(x.bit_count()%2)
def bit(x,i):
    return (x>>i)&1
def pos(v):
    p=bit(v,0)^(bit(v,5)&bit(v,1))
    return int(not bit(v,7) and p)^bit(v,6)
D=[2*pos(v)-1 for v in S]
assert sum(D)==0
first=[[j,j+128] for j in range(64)]
last=[[j+e for e in (0,32,128,160)] for j in range(16)]
def odd(groups):
    return sum(sum(pos(v) for v in g)%2 for g in groups)
assert (odd(first),odd(last))==(32,8)
F=[[sign((u&v)^(u&80)) for v in S] for u in S]
def change(i,m):
    return [[a*m[v%len(m)] if u&i==i and not v&(i>>1) else a
             for v,a in enumerate(row)] for u,row in enumerate(F)]
F1=change(128,[1-2*(j==16) for j in range(64)])
F2=change(160,[rng.choice((-1,1)) for j in range(16)])
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def tr(A,x):
    return [dot(col,x) for col in zip(*A)]
x=[(u&191)%7-3 for u in S]
y=[sign(u&64)*int(u&175==160) for u in S]
assert tr(F,x)==tr(F1,x)==tr(F2,x)
assert tr(F1,y)!=tr(F,y)==tr(F2,y)
assert F[128][64]==F1[128][64] and F1[128][16]!=F[128][16]==F2[128][16]
for A in (F1,F2):
    assert all(dot(A[u],A[v])==0 for u in S for v in range(u))
def check(z):
    words=[z,[a*b for a,b in zip(z,D)]]
    c=[[sum(sign(v&160)*w[v] for v in g) for g in last] for w in words]
    mass=[sum(map(abs,t)) for t in c]
    l=int(mass[1]>mass[0])
    assert mass[l]>=8
    signs=[sign(l&j)*(1 if a>=0 else -1) for j,a in enumerate(c[l])]
    def energy(b):
        rows=[160+l+e for e in (0,16,64,80)]
        return sum(sum(F[u][v]*words[l][v]*(1 if v&80 else b*signs[v%16])
                       for v in S)**2 for u in rows)
    assert max(energy(1),energy(-1))>=4*mass[l]**2
    return mass[l]
m=[check([sign(a&v) for v in S]) for a in S]
m.extend(check([rng.choice((-1,1)) for v in S]) for _ in range(64))
print(odd(first),odd(last),len(m),min(m))
PY
~~~

The expected output is `32 8 320 16` for the two odd counts,
the number of words tried and the smallest winning absolute sum.
