# A batch of products in both directions can still miss the sign

Take any $n=16^d$, $r=\sqrt n$, disjoint $r$-sets $R,T$ of rows,
and balanced sign diagonal $D$. A deterministic selector can
specify arbitrary cells of the unknown raw sign Hadamard $F$
and arbitrary integer inputs of magnitude at most $n^c$ to either
$F$ or $F^\top$, for fixed $c\ge0$. It gets **all** the answers,
including every product coordinate. There is one simultaneous batch
and other work is free. The only required output is one sign mask.

For sufficiently large orders the following two budgets are each
insufficient on the indicated task. Use sufficiently small fixed
multipliers in both columns, depending only on $c$.

| Task | Scalar reads | Products in each orientation |
| --- | ---: | ---: |
| [Two-set test](../../docs/hs-pair.md#next-investigation) | $n^{7/6}/(\log n)^{4/3}$ | $n^{1/6}/(\log n)^{7/3}$ |
| [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), two flat inputs $\mathbf1/\sqrt n,D\mathbf1/\sqrt n$, or one normalized indicator of the positive half | $n^{5/4}/(\log n)^{5/4}$ | $n^{1/4}/(\log n)^{9/4}$ |

The [transpose bound](nonadaptive.md) is stronger when there are
no forward products. Its invisible column signs could be read by
applying $F$ to a vector with a single nonzero site per changing
group. Here the forward answers can expose a whole constant row of
a smaller table. The adversary makes **every** forward input have
the same signed total across all column groups of that table.
A returned sign must handle both the known row and an unknown
balanced row. The averaging across the other axis below matters,
since fixed entries of the physical table outside the smaller
table might otherwise cancel the known row's contribution.

## How large a rectangle can be hidden?

Let $q$ bound the number of products **in each direction** and $b$
the number of scattered observations. Choose a power of two $M$
satisfying
$$
        M\ge \max(64,4q(c+4)\log_2 n,256b/n).
$$
Write $u=\log_2 M$, $P=2M$, and take $B$ the least power of two at
least $8192 M u^2$. Suppose
$$
               M^2\le r,\qquad K=n/(BP)\ge4.                         \tag{1}
$$
Then $K$ is a power of two. We will force
$$
         \|1_R Fz\|^2+\|1_T FDz\|^2\ge PK^2/2
$$
for any returned $z$ on some completion. Also a raw peak of at
least $K/2$ is possible on $z$ or $Dz$, and on the indicator
word $1_{D=+}z$ before normalization.

In particular $PB^2\le r/8$ gives at least $4nr$ energy, violating
the local target $2(1+10^{-5})nr$. For HS put
$\lambda=\sqrt{2\ln(8n)}$. Taking $PB\le r/(4\lambda)$ forces a
peak above $\lambda\sqrt n$, enough for either bank. Since
$B<16384 M u^2$, these inequalities hold with (1) by taking $M$
of order $n^{1/6}/(\log n)^{4/3}$ or $n^{1/4}/(\log n)^{5/4}$
respectively, with a sufficiently small leading constant. This
proves the table of budgets once the construction is established.

## Equal signed totals with an odd number of positive sites

Give each physical column the list of its coefficients across
the requested forward inputs. Call this its label. From any two
pools of at least $n/4$ sites apiece, one of each $D$ sign, we
will obtain $K$ disjoint groups of $B$ signed sites. Each group
uses an odd number from the positive pool and has **the same**
signed label sum. Even labels including both the all-ones vector
and the two half indicators as queried inputs are allowed.

### Relations and one common anchor

For $p$ a prime power with $p>q(c+4)\log_2 n$ and $6p\le n$, any
$6p$ sites contain a signed relation of length $2p$ with $p$ sites
of each sign and label sum zero. The same holds with labels from
the transpose inputs on rows. Here is the
[subset argument](../hs-pair/action.md#a-signed-relation-on-any-sufficiently-large-set)
over the characteristic of $p$. Color all $(2p-1)$-subsets by label
totals. There are at most $(4pn^c+1)^q<2^p$ colors. If a color has
no two members meeting in $p-1$ positions, the matrix with entries
$\binom{|X\cap Y|}{p-1}$ within this color is the identity in that
characteristic. In fact $(1+t)^p=1+t^p$ there, so for exponents
below $2p$ the coefficient of $t^{p-1}$ is one just at $p-1,2p-1$
and zero elsewhere. Factoring through containment of $(p-1)$-subsets
bounds the class by $\binom{6p}{p-1}$, while the product formula
gives $\binom{6p}{2p-1}/\binom{6p}{p-1}\ge2^p$. Subtract the totals
of the resulting pair.

In each pool find one site $a$ and $K$ relations of size $M$ each
containing $a$ and otherwise disjoint, as follows. Use the
[availability argument](../hs-pair/free.md) with independent sampling
of the pool at rate $\rho=1/(4MK)$. Fewer than $3M$ sampled sites
can lie on no relation within the sample by the preceding lemma at
$p=M/2$. By expectation fewer than $6M/\rho=24 M^2K$ sites have
conditional probability below $1/2$ of lying on a relation given
their inclusion. This exceptional count is below $n/4$ by (1)
and the choice of $B$. Choose any nonexceptional $a$. Even after
fewer than $K$ relations through it have been chosen, the sampled
set conditioned to contain $a$ meets another used site with probability
at most $\rho MK=1/4$. So a fresh relation through $a$ exists.

Orient each relation with a minus at the anchor and delete the
anchor. The remaining $M-1$ signed sites sum to the anchor label.
For each $j$ join one such list from the positive pool and one
from the negative pool, reversing all signs of the second list.
The common sum is the difference of the two anchor labels. We
need to fill each list of $2M-2$ sites to a power of two while
preserving this sum.

### Filling the last two positions modulo $M$

The allowed extra lengths include $M$ and also $2p$ for primes
$p$ in $[M,128 M u]$. We use just the negative pool for these
additions, keeping the positive count $M-1$ odd.

There are at least $16M$ primes at most $128 M u$. Indeed for
$m=64Mu$, $\binom{2m}{m}\ge 4^m/(2m+1)\ge 2^m$.
For a prime $p$ the exponent of $p$ in this coefficient is the
sum over $a\ge1$ of
$\lfloor 2m/p^a\rfloor-2\lfloor m/p^a\rfloor$, each term at most
one and zero above $2m$. Thus each prime supplies a factor at most
$2m$. Now $\log_2(2m)\le4u$ for $u\ge6$. After discarding primes
below $M$, there are at least $15M$ remaining. They represent at
least $M/(18u)$ distinct residues modulo $M/2$ since each residue
occurs at most $256u+1$ times. These residues are units.

Let $A$ be the set of those residues together with zero, in the
cyclic group of order $M/2$. For any nonempty $X$ we have
$$
             |X+A|\ge \min(M/2,|X|+|A|-1).
$$
Here is a proof by induction on $|A|$, valid for any set consisting
of zero and some units. For $A=\{0\}$ or $X$ full this is immediate.
Otherwise some $x\in X$ has $x+A$ not contained in $X$, since a unit
generates the group. Put $A'=A\cap(X-x)$ and $X'=X\cup(x+A)$.
Then $A'$ is strictly smaller and contains zero,
$X'+A'\subseteq X+A$, and $|X'|+|A'|=|X|+|A|$. Apply induction.

Starting at zero, at most $16u$ additions of $A$ therefore suffice
to reach residue one. Use the corresponding primes with repetition,
omitting zero summands. The resulting lengths $2p$ sum to two
modulo $M$, and their sum is at most $4096 M u^2$. After adding
them to $2M-2$ we can reach $B$ exactly by adding lengths $M$.
At every addition take a fresh signed relation. There are enough
unused negative sites even avoiding both anchors, since the total
number used is $BK=n/P$, and $6p\le 768Mu\le n/8$ by (1).
This completes the construction of the groups.

## Building the sign table around the probes

Write row coordinates as $(i,l,y)$ of respective sizes $B,P,K$
and columns as $(e,f,j)$ with those same sizes. All have binary
coordinates. Let $f_*$ be the frequency of the low bit in $l$.
The hidden rows have $i=0$. For $y=0,1$ give the $P$ hidden rows
at this $y$ their physical indices as follows.

* Use $M$ rows from $R$ where $W_P[l,f_*]=1$ and $M$ from $T$
  where it is $-1$. In each half take one signed relation on the
  transpose labels, and use its signs as row signs $\alpha_{i,l,y}$.
* These four relations may be disjoint and each selected row may
  have at most $2b/r$ scalar observations. At least half the rows
  of each set meet the latter bound, leaving enough for two
  successive choices since $K\ge4$ implies $r\ge8M$.

Avoid all columns probed on these rows and all columns with more
than $16b/n$ probes. This excludes at most $8Mb/r+n/16\le3n/32$
columns. Each sign of $D$ has at least $n/4$ available sites. Use
the equal-total construction on these pools. Put group $j$ at
$f=0$ over the $B$ values of $e$, with its chosen signs
$\beta_{e,0,j}$. Put only positive $D$ sites at $f=f_*$, possible
since each of the two bands uses $n/P$ columns. Complete the
column labels arbitrarily, taking all unused signs positive.

The $BK$ hidden columns at $f=0$ see probes on at most
$16b/P\le n/32$ rows. Keep the protected rows and fill out all
remaining groups at $i=0$ by disjoint signed relations of length
$P$ on the transpose labels, with no probes on the hidden columns.
This uses the relation argument with $p=M$. There is room since
only $n/B$ rows in total are needed and $r\ge8M$. Use their
relation signs as $\alpha$. Complete the row labels arbitrarily,
again taking unused signs positive.

With $W$ denoting raw Walsh tables set
$$
 F[(i,l,y),(e,f,j)]
   =\alpha_{i,l,y}\beta_{e,f,j}
           W_B[i,e] W_P[l,f] G_{i,f}[y,j].                           \tag{2}
$$
All $G_{i,f}$ are sign Hadamards of order $K$. Sum over $e$ to
separate distinct $i$, then over $j$ to separate distinct $y$,
then over $f$ to separate distinct $l$. Thus (2) is a sign Hadamard.
Fix all children except $G_{0,0}=G$ to be Walsh. In $G$ use Walsh
with an arbitrary column permutation.

All observations are independent of the permutation.

* The changing rectangle contains no observed entry.
* At a hidden column, a transpose input sees only signed label
  totals over $l$ multiplying the entries of $G$. These totals
  vanish by the relations.
* At a hidden row, a forward input sees the product of $G$ on
  the same scalar in every coordinate by the equal-total property.
  The first row of $G$ is constant and all other row sums vanish.

In particular the strategy can be given all this structure after
its batch. Only the permutation has to remain private.

## The constant row and the balanced row

Fix the returned $z$. Let
$$
 t_j=\sum_{e:\ D_{(e,0,j)}=+1} \beta_{e,0,j} z_{(e,0,j)} ,
$$
where the single subscript on $D$ denotes a diagonal entry.
Each $t_j$ is odd. In the second row of $G$ place the plus signs
on the $K/2$ largest $t_j$ by the column permutation. Put
$S=(Gt)_0$ and $C=(Gt)_1$. If at least half the $t_j$ are positive,
$S+C\ge K$. Otherwise $C-S\ge K$ using the lower half. Thus
$S^2+C^2\ge K^2/2$ and $\max(|S|,|C|)\ge K/2$.

For each $y=0,1$ take the $P$ physical responses on $(0,l,y)$,
using $Fz$ on the rows in $R$ and $FDz$ on those in $T$.
Multiply by their row signs and sum over $l$. This gives exactly
$$
                            P(Gt)_y .                                 \tag{3}
$$
Indeed on the positive sites the $l$ sum of $W_P[l,f]$ leaves only
$f=0$. On the negative sites there is one more factor $W_P[l,f_*]$,
so only $f=f_*$ can survive, and that band contains no negative sites.
Thus even the contribution of the known row cannot be canceled by
the rest of the table. By Cauchy–Schwarz the raw energy on these
two disjoint groups of rows is at least $P(S^2+C^2)$, as claimed.
A raw response has magnitude at least $\max(|S|,|C|)$. For the
single half indicator, just sum the demodulated indicator responses
over all $l$ for each $y$. The same (3) follows directly.

The unknown orientation of the second row is essential. Once the
layout and the fixed entries are disclosed a fresh forward input
with $c=1$ can distinguish all the columns by sending the number
$j$ with the appropriate sign at one site of each hidden group.
The raw outputs on $i=0$ reveal $G$ on this vector. Inverting the
public Walsh transform retrieves the permutation. For any $c\ge0$
one may instead send its $\log_2 K$ bits separately with ternary
inputs and combine the replies. This boundary
concerns one batch. It does not settle adaptive HS.

## A finite check

For four columns forming one group, suppose only its first site
is positive and the four signs are $(+,-,+,-)$. Forward labels
$(x,y,z,x-y+z-w)$ on the four sites give common total $w$ for
any $x,y,z$. Every sign mask has positive subtotal $\pm1$ there.
If these subtotals are all $+1$, every balanced row misses them,
but the first row in (3) scores exactly $PK$.

The following uses this pattern at order 256 with $B=P=4$,
$K=16$. The low bit picks the two halves of the protected rows.
It checks orthogonality, both product orientations, all fixed
entries and the final inequalities on two masks and 32 more from
a fixed seed. The small layout supplies the relations directly,
outside the asymptotic budgets.

~~~sh
python3 -B - <<'PY'
from itertools import product
from random import Random
rng=Random(4191)
def w(a,b):
    return 1-2*((a&b).bit_count()&1)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
I=range(4)
J=range(16)
cols=list(product(I,I,J))
rows=list(cols)
a=[w(i+l,y+5) for i,l,y in rows]
b=[w(e,1) if f==0 else w(e,j) for e,f,j in cols]
D=[1 if f==1 or (f==0 and e==0) or (f==2 and e<3) else -1
   for e,f,j in cols]
assert sum(D)==0
def table(p):
    return [[s*t*w(i,e)*w(l,f)*w(y,p[j] if i==f==0 else j)
             for (e,f,j),t in zip(cols,b)] for (i,l,y),s in zip(rows,a)]
def forward(seed):
    x={}
    for j in J:
        u,v,z=[rng.randrange(-9,10) for _ in range(3)]
        x[j]=[u,v,z,u-v+z-seed]
    return [x[j][e] if f==0 else rng.randrange(-9,10) for e,f,j in cols]
def transpose():
    c=[[rng.randrange(-9,10) for y in J] for _ in range(2)]
    return [s*c[l%2][y]*w(l,2) if i==0 else rng.randrange(-9,10)
            for (i,l,y),s in zip(rows,a)]
def mv(A,x):
    return [dot(row,x) for row in A]
F=table(J)
p=list(J)
rng.shuffle(p)
E=table(p)
for A in (F,E):
    assert all(dot(A[i],A[j])==0 for i in range(256) for j in range(i))
for i,j in product(range(256),repeat=2):
    if rows[i][0] or cols[j][1]:
        assert F[i][j]==E[i][j]
for seed in (0,1,-5):
    x=forward(seed)
    y=transpose()
    assert mv(F,x)==mv(E,x) and mv(zip(*F),y)==mv(zip(*E),y)
R=[t for t,(i,l,y) in enumerate(rows) if i==0 and l%2==0]
T=[t for t,(i,l,y) in enumerate(rows) if i==0 and l%2==1]
# Use just half of each list, retaining y=0,1 in each.
R=[t for t in R if rows[t][2]<8]
T=[t for t in T if rows[t][2]<8]
assert len(R)==len(T)==16 and not set(R)&set(T)
def test(z):
    t=z[:16]
    order=sorted(J,key=lambda j:-t[j])
    p=[0]*16
    for h,j in enumerate(order):
        p[j]=2*(h%8)+(h//8)
    A=table(p)
    u=mv(A,z)
    v=mv(A,[x*y for x,y in zip(z,D)])
    h=mv(A,[x*int(y>0) for x,y in zip(z,D)])
    S,C=[dot(t,[w(y,j) for j in p]) for y in (0,1)]
    assert S*S+C*C>=128
    for y,total in enumerate((S,C)):
        L=[j for j,(i,l,k) in enumerate(rows) if i==0 and k==y]
        assert sum(a[j]*(u[j] if j in R else v[j]) for j in L)==4*total
        assert sum(a[j]*h[j] for j in L)==4*total
    assert sum(u[j]**2 for j in R)+sum(v[j]**2 for j in T)>=512
    return S,C
print(test([1]*256),test([w(j,1) for j in range(256)]))
for _ in range(32):
    test([rng.choice((-1,1)) for j in range(256)])
PY
~~~

The two displayed pairs should be $(16,0)$ and $(0,16)$.
