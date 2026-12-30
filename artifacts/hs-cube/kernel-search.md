# Recovering a Boolean assignment from a long kernel vector

The [promised search](raw.md#one-sufficient-search-problem) can force
a combinatorial choice through its **length** requirement. This happens
even when the two halves are subsets of an ordinary Sylvester Walsh
transform. Both the access issue and the cost of a full product are
easy on these instances.

## Statement

Take a monotone not-all-equal formula on $C$ triples, allowing repeated
variables, with at most four occurrences per variable. The goal is to
give the variables signs so that every triple sees both signs. Assume
$C$ is a power of two. There is a deterministic $\widetilde O(C)$
construction of a row and column permutation of a normalized Walsh
table $\mathcal H$ of order $2n=\widetilde O(C)$, with
$$
 l=n,\qquad b=1,\qquad h=n^{-10},\qquad
 1/\alpha=\mathrm{polylog}(2n).
$$
Write $+$ and $-$ for the first and last output halves. All vectors
below use only the first input half.

* If the formula is satisfiable, a point in the unit input box has
  squared length $\alpha n$, wide peak $\|(\mathcal Hx)_+\|_\infty\le1$
  and $(\mathcal Hx)_-=0$. The witness comes from a rank-$C$ linear
  map of independent signs with squared Frobenius norm $\alpha n$.
* Given **any** point in the unit input box with
  $\|(\mathcal Hx)_-\|_\infty\le2h$ and
  $\|x\|^2\ge(1-\eta)\alpha n$, one can recover in
  $\widetilde O(C)$ work a signing violating at most
  $400 C(\eta+3n^{-2})$ triples, for $0\le\eta\le1$ and sufficiently
  large $C$. The recovery ignores the wide peak. At $\eta=0$ we recover
  a satisfying assignment.
* For **every** formula these instances have an explicit point meeting
  the original output bounds with squared length at least
  $7\alpha n/16$. A whole subspace of dimension $4C$ in the exact
  kernel supplies this easier solution.

Thus a deterministic $\widetilde O(n)$ solver for the general promise with the length in
[raw.md](raw.md) would solve 3-SAT in near-linear
[exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
even if the solver had polylogarithmically many free bounded products.
Indeed each such product here costs $O(n\log(2n))$ including the
permutations. Both permutations can be supplied explicitly. One raw
entry costs $O(\log(2n))$ work. On a formula outside the promise, cap
the run at its stated bound and accept only a verified assignment.
This is a reduction in the stated arithmetic model. It gives no
running time lower bound in that model. A polynomial bit-time
implementation returning the needed signs would imply $\mathrm P=\mathrm{NP}$.

For the reduction from 3-SAT, replace $a\vee b\vee c$ by triples
$(a,b,z),(\neg z,c,F)$, using fresh $z$ and one shared $F$. Complement
all values if needed to make $F$ false. When $c$ is false the second
triple forces $z$ false, and otherwise $z$ can be chosen to satisfy
the first. Replace a negation of a variable $y$ by a new variable $y'$
with the extra triple $(y,y,y')$. Split the occurrences of each
variable into copies around a cycle. For consecutive copies $s,t$
require $(s,w,w)$ and $(t,w,w)$ with fresh $w$, forcing $s=t$.
Copies have at most three occurrences and the new $w$ have four.
Pad with independent satisfiable triples. This costs linear size and
preserves satisfiability. The quantitative violation bound above
applies to the resulting triples.

## Signs with a free choice on each clause

Put $M=4C$ and give each triple four consecutive positions, its
three variables and a spare. Let $\pi$ cycle the occurrences of
each variable and fix every spare. Use four sign vectors $t,g,a,b_0$
of length $M$. At each position $i$ impose
$$
\begin{aligned}
 &\sum_{j=0}^3 t_{i\oplus j}=0,\qquad
 g_i=g_{i\oplus1},\qquad g_i=g_{i\oplus2},\\
 &t_i+t_{\pi i}+g_i+g_{\pi i}=2a_i+2b_{0,i}.
\end{aligned}                                                     \tag{1}
$$
Here $\oplus$ is binary XOR. The last sum on the left lies in
$\{-4,0,4\}$ exactly when the product of its four signs is one.
This forces $t_i g_i=t_{\pi i}g_{\pi i}$. The first three equations
make $g$ constant on each clause and leave two of each sign in $t$.
Hence $t_i g_i$ gives a consistent satisfying assignment.

Conversely, let $s_i$ give the assigned signs and use the spare to
balance each group of four. Give $g$ one independent fair sign per
clause and set $t_i=g_i s_i$. If $s_i=1$ set $(a_i,b_{0,i})=(g_i,g_{\pi i})$.
Otherwise set $(a_i,b_{0,i})=(g_i,-g_i)$. These solve (1).
Each entry is a signed copy of a single clause sign. Each clause
sign occurs at most eight times in any one vector, since $\pi$ is
a permutation. This freedom will control the wide peak.

## Wiring the equations

We use tests on vectors of length $M$ in which each term is one
vector entry at $i\oplus d$ with coefficient $\pm1$. Each vector
has a specified set of allowed positions. A permutation can be
routed through $L=2\log_2 M-1$ stages, each keeping or interchanging
pairs differing in one bit. To see this, pair the input and output
positions on the same bit. The connections between pairs form a
bipartite degree-two multigraph. Alternately color each cycle. The
first and last stages direct the two colors to separate bit slices,
where the problem recurses. A single bit needs one stage. This also
constructs the routing in $O(M\log M)$ work.

Route $t,g$ to their entries at $\pi i$, and route $a,b_0$ through
the same number of identity stages. Each stage from $v$ to $v'$ uses
two vectors $u_0,u_1$ supported on the kept and interchanged
positions respectively, with tests
$$
        v=u_0+u_1,\qquad v'_i=u_{0,i}+u_{1,i\oplus d}.
$$
The two supports partition the positions and are invariant under
the bit flip. Every stage thus copies the values exactly. Use the
initial and final vectors in (1), expanding a coefficient two as
two identical terms. There are $8L+4$ tests of arity at most eight.

Duplicate every test. Give each term its own vector, called a wire,
with the support of its source. For each source tie its wires by
pairwise equality tests around a cycle. There are at least two
wires for each source. For two, use both directed equalities. Each
wire occurs in precisely three distinct tests, one original copy
and two ties. No two wires have the same three tests. Indeed in a
longer cycle their two tie indices differ as a set, and in a cycle
of length two the original copies differ. The number of wires and
the number of tests are both $O(\log M)$.

The length accounting will use
$$
      D_t=D_g=4L+6,\qquad D_a=D_{b_0}=4L+2,\qquad
      D_*=\sum_v D_v=16L+16 .                                   \tag{2}
$$
Before duplication each entry of a starting vector $v$ occurs
$D_v$ times in the active terms of this computation. In a routing
stage it occurs in the incoming and outgoing vectors and twice
in just one of the two split vectors. The remaining counts come
from (1). These counts ignore the ties, which require no new wires.

## Enforcing the tests by Walsh supports

The following construction uses only input and output subsets.
It replaces the separately chosen inner blocks in the
[linear equations construction](equations.md#one-raw-sign-hadamard-with-selected-equations).
Write $\chi_c(z)=(-1)^{c\cdot z}$ on binary labels, and use raw
Walsh matrices $W$. Give each test $e$ a label $c_e$ in a group of
size $R$ such that no nonempty sum of at most six distinct labels vanishes.
For a wire $j$ with tests $e_1,e_2,e_3$ define
$$
  c_j^*=c_{e_1}+c_{e_2}+c_{e_3},\qquad
  A_j=\{c_{e_1},c_{e_2},c_{e_3},c_j^*\},\qquad
  V_j=\{z:\chi_c(z)\text{ is constant over }c\in A_j\}.
$$
The extra labels $c_j^*$ are all distinct and avoid the test labels.
Each $A_j$ is an affine plane and $|V_j|=R/4$.

Use two copies $\tau=0,1$ of each wire. Give the $q$ resulting
copies labels $b_{j\tau}$ in a group of size $S$ with no nonempty
sum of at most 18 distinct labels zero. Choose also
$$
                       S\ge256R\ln(4qM).
$$
Both group sizes can be powers of two polynomial in $\log(2M)$.
Greedily avoid all sums of up to five previous labels on the first
axis and up to 17 on the second, including the empty sums. Taking
each group larger than the number of forbidden sums suffices.
Enumeration costs polylogarithmic work.

Put $K=W_R\otimes W_S\otimes W_M$, of order $N=RSM$. For a wire
with prescribed support $E_j$ allow the inputs
$$
    X=\{(z,b_{j\tau},i):z\in V_j,\ i\in E_j\}.
$$
By (2), $|X|=(R/4)\,2\cdot2 M D_*=RM D_*$. To encode wire values
$v_{j\tau}$ in an input $u$, put
$u(z,b_{j\tau},i)=\chi_{c_{e_1}}(z)v_{j\tau}(i)$ on $X$ and zero
elsewhere. Use equal copies and all the ties. For initial vectors
$v=t,g,a,b_0$ routed as above, the resulting squared length is
$$
                   \|u\|^2=R\sum_v D_v\|v\|^2 .                    \tag{3}
$$

Select a subset $Y$ of outputs $(c,f,p)$ as follows.

* At $c=c_e$, write the test as
  $\sum_{j\in I_e}\sigma_j v_j(i\oplus d_j)=0$.
  For every $p$ include all $f$ with
  $\chi_f(b_{j\tau})=\theta_\tau\sigma_j\chi_p(d_j)$
  for $j\in I_e$ and both copies, allowing every pair of signs
  $\theta_0,\theta_1$.
* At $c=c_j^*$ and every $p$ include all $f$ with
  $\chi_f(b_{j0})=-\chi_f(b_{j1})$.
* At any other $c$ include all $f,p$.

For a direct verification, take **arbitrary** $u$ supported on $X$ in
the unit box. Put
$$
 r_{j\tau,c}(i)=R^{-1}\sum_z\chi_c(z)u(z,b_{j\tau},i),\qquad
 (Ku)_{c,f,p}=R\sum_{j,\tau}\chi_f(b_{j\tau})(W_M r_{j\tau,c})_p .
$$
For $c\in A_j$ the four $r_{j\tau,c}$ are equal by the input support.
Define $v_{j\tau}=4r_{j\tau,c}$ from this common value. Its entries
are in the unit box on $E_j$. For a correctly encoded $u$, the other
$r_{j\tau,c}$ vanish by character orthogonality on $V_j$. Exact
tests and equal copies therefore give $P_Y Ku=0$.

Suppose conversely that $\|P_Y Ku\|_\infty\le\epsilon$. At any
fixed $c,p$, prescribe the signs on the at most 16 active labels
in one of the patterns above. This is possible by independence.
On this affine set of $f$, all inactive characters have mean zero
and are pairwise orthogonal. Indeed an inactive label or a difference
of two would otherwise be in the span of the active labels, contrary
to the 18-label condition. Average the displayed output against an
inactive character. Inverting $W_M$ by signed averages gives
$\|r_{j\tau,c}\|_\infty\le\epsilon/R$ for every $c\notin A_j$.
Thus inversion on the $R$ axis recovers $u$ to entry error $\epsilon$
from the encoded $v_{j\tau}$.

Taking plain averages instead gives the active sum. Varying the
two signs $\theta_\tau$ isolates each copy. Multiplication by
$\chi_p(d_j)$ in frequency shifts by $d_j$ in the input. Inverting
$W_M$ shows that **every test** in either copy has entry error at
most $4\epsilon/R$. At $c_j^*$ the same argument bounds
$\|v_{j0}-v_{j1}\|_\infty$ by $4\epsilon/R$. This is why the
second copy is present.

## The two halves and the wide peak

Take $n=2N$, $\alpha=|X|/N=D_*/S$ and
$$
 U=K/\sqrt N,\qquad
 F=2^{-1/2}\begin{pmatrix}U&U\\U&-U\end{pmatrix},\qquad
 D=\operatorname{diag}(I,2P_Y-I).
$$
In the outer normalized Walsh doubling of $F$, order each pair
of outputs so that the narrow one is
$(Fx_0-D Fw)/\sqrt2$ and the wide one is $(Fx_0+D Fw)/\sqrt2$.
Allow $x_0=(u,0)$ on $I_0=\{0\}\times X$ and $w$ on $I_0^c$.
These are exactly half the input positions. The permutations and
all subsets take $\widetilde O(C)$ work to construct by enumeration.

As in the [half-support calculation](equations.md#imposing-the-half-supports),
put $B=F^\top D F$. Then
$$
 Bx_0=(U^\top P_Y Uu,\ u-U^\top P_Y Uu),\qquad
 x_0^\top Bx_0=\|P_Y Uu\|^2 .                                     \tag{4}
$$
For exact tests take $w=(0,u)$. The narrow output vanishes and the
wide peak is $\|Ku\|_\infty/\sqrt N$. For sign witnesses (3) gives
$\|x\|^2=2|X|=\alpha n$.

On a satisfiable formula, use the random clause signs from (1).
In each wire, including the split vectors, a clause sign occurs
at most eight times. Each raw Walsh row on that wire is therefore
a linear form in the signs with squared coefficient norm at most
$8M$. With positive probability all $qM$ such values have magnitude
at most $\sqrt{16M\ln(4qM)}$, by the sign tail bound and a union
bound. At most 16 wires contribute to any $Ku$ entry, each with
factor $R/4$. The wide peak is at most one by the choice of $S$.
The map from the $C$ signs to $x$ has rank $C$ since it retains $g$.
Its squared Frobenius norm is $\mathbb E\|x\|^2=\alpha n$.
Its input coordinate rows have norm at most one and the wide rows
after transformation have norm at most
$4R\sqrt{8M/N}\le1/\sqrt{2\ln(4qM)}$.

## Recovering the assignment

For the relaxed reply, $\|Bx_0-w\|\le2\sqrt{2n}\,h$. The input
supports are disjoint, so (4) gives
$$
  \|P_Y Ku\|_\infty\le \|P_Y Ku\|
    \le2 n\sqrt h=2n^{-4},\qquad
  \|u\|^2\ge(1-\eta)|X|-3 n h .
$$
For the second bound use
$|\|w\|^2-\|x_0\|^2|\le 2\sqrt n\|w-Bx_0\|$.

Take one recovered wire from the first copy of each starting
vector in (1). Route these four real vectors exactly. The resulting
encoding differs from $u$ on $X$ by at most $n^{-2}$ per entry,
and (1) holds on the four starting vectors within $n^{-2}$.
Indeed each tie or test has error at most $4\epsilon/R$ with
$\epsilon=2n^{-4}$. Comparing occurrences along a tie cycle costs
at most $4q\epsilon/R$. At a stage each position belongs to only one
split support. Thus after replacing tied occurrences by a common
representative, each output differs from a **single** input by
$O(q\epsilon/R)$. Propagation through $L$ stages costs only
$O(Lq\epsilon/R)$. Include the copy comparison and the $\epsilon$
encoding error. The stated bounds follow for sufficiently large $n$.

Both encodings have entries of magnitude at most one. By (3) and
$D_*/\min_v D_v\le5$,
$$
       \sum_{v=t,g,a,b_0}\sum_i (1-v_i^2)
                  \le5M(\eta+3 n^{-2}).
$$
Mark the entries with magnitude below $7/8$. Each costs more than
$1/5$ in the sum. Round all entries to signs, breaking ties arbitrarily.
Every equation in (1) avoiding marked entries holds exactly after
rounding. Its residual is an even integer of magnitude at most
$8/8+n^{-2}<2$.

Assign each variable the rounded $t_i g_i$ from its first occurrence.
A marked entry at $i$ affects at most four clauses, those of the
variable at $i$ or just its own clause for a spare. Outside the
affected clauses, the rounded consistency equations hold throughout
the cycles of the three variables, and the clause itself passes the
first three tests. The violation count is at most
$4\cdot25M(\eta+3n^{-2})$ as claimed. Recovery uses only the returned
inputs and the known labels.

## A control and the limit of the obstruction

At one clause with assigned signs $(1,1,-1)$ use spare $-1$ and
$g=1$. The common sign makes $t=(1,1,-1,-1)$. If a second occurrence
of the first variable has $g=-1$, its $t$ must be $-1$. These two
positions then have sum zero in the last equation of (1) and
$(a,b_0)=(1,-1)$ works. Replacing that second $t$ by $1$ gives
sum two, impossible for the right side on signs.

Now set $t=g=0$ and $a=-b_0=y$ for **any** real vector $y$ of
length $M$. This gives an $M$-dimensional subspace of the kernel for all
formulas. Use signs $y_i=(-1)^{\sum_j i_{2j}i_{2j+1}}$ on the bits
of $i$, ignoring a final unpaired bit. Each bit pair contributes
raw Walsh peak two, and the leftover bit costs at most two, giving
$\|W_M y\|_\infty\le\sqrt{2M}$. The only nonzero routes are identities.
Every nonzero wire is $y$ or $-y$, hence the same wide bound holds.
By (2) and (3) the fraction of the target squared length is
$$
                   \frac{8L+4}{16L+16}\ge\frac7{16}.
$$
The construction takes $\widetilde O(C)$ work and does not consult
the truth assignment.

The hard request saturates the active inputs even though $\alpha$
is small. A solver allowed a polylogarithmic length loss avoids this
particular obstruction. Neither the product instances nor the walk
instances of [raw.md](raw.md) were shown to require such saturation.
In particular this gives no hardness implication for
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Exact replay of the Walsh supports

Run the following block with Python 3.10 or later. It prints
<code>32768 256 29440 254</code>. Four wires of length two have one
test for each pair. These require the four signed and shifted wires
to coincide. Their six test labels and eight copy labels are standard
basis vectors. This small example checks the subset construction in
isolation, using direct peak checks in place of the padding bound.

For the selected rows and columns, the entry $i,j$ of the Gram matrix
is $(K1_Y)_{i\oplus j}$. Its rank modulo 1009 lower bounds its real
rank. Two independent exact kernel points give the matching upper
bound. The other two test inputs are sign witnesses.

```python
from itertools import combinations, product

def char(x, y):
    return (-1)**((x & y).bit_count() % 2)

def W(v):
    v = v.copy()
    j = 1
    while j < len(v):
        for i in range(len(v)):
            if not i & j:
                x, y = v[i], v[i+j]
                v[i], v[i+j] = x+y, x-y
        j *= 2
    return v

E = list(combinations(range(4), 2))
A = [[1 << k for k, e in enumerate(E) if i in e] for i in range(4)]
D = [sum(a) for a in A]
offset, sign = (0,1,1,0), (1,1,-1,-1)
N = 64*256*2
def addr(c, f, p):
    return (c*256+f)*2+p

Y = [1]*N
for c, f, p in product(range(64), range(256), range(2)):
    def h(i, t):
        return char(f, 1 << (2*i+t))
    if c.bit_count() == 1:
        i, j = E[c.bit_length()-1]
        Y[addr(c,f,p)] = int(all(h(i,t)*sign[i]*char(p,offset[i])
            == -h(j,t)*sign[j]*char(p,offset[j]) for t in (0,1)))
    if c in D:
        i = D.index(c)
        Y[addr(c,f,p)] = int(h(i,0) != h(i,1))

X = {}
for i, t, z, k in product(range(4), range(2), range(64), range(2)):
    if len({char(z,c) for c in A[i]}) == 1:
        X[addr(z,1 << (2*i+t),k)] = k ^ offset[i], sign[i]*char(z,A[i][0])
for y in ((1,0), (0,1), (1,1), (1,-1)):
    u = [0]*N
    for i, (j, s) in X.items():
        u[i] = s*y[j]
    v = W(u)
    assert all(not a*b for a, b in zip(Y,v))
    assert max(map(abs,v))**2 <= N

g, pivots = W(Y), {}
for i in X:
    row = [g[i^j] % 1009 for j in X]
    for k, v in pivots.items():
        if row[k]:
            row = [(a-row[k]*b) % 1009 for a, b in zip(row,v)]
    if any(row):
        k = next(j for j, a in enumerate(row) if a)
        pivots[k] = [(a*pow(row[k],-1,1009)) % 1009 for a in row]
print(N,len(X),sum(Y),len(pivots))
assert len(pivots) == len(X)-2
```
