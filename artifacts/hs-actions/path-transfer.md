# Why the hidden path does not simulate raw products

The [path construction](path.md) hides signed ternary words from
integer queries to one kernel projector. A raw sign Hadamard containing
that kernel gives a different oracle. **Even one arbitrary forward
product** by such a table requires $\Omega(\sqrt Q)$ projector calls
in the worst case on the full path family of budget $Q$. This holds
for every encoding satisfying the conditions below, even when the
other parts of the table vary freely with the words. In the specific
displayed layout, two rows of the raw table already give a long vector.

The distinction matters for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
A lower bound proved by hiding this suffix from the projector does not
thereby give a lower bound with raw forward and transpose products.

## What has to stay invisible

Let $d\ge2$ be the raw order, $m\ge4$ a power of two with $m\le d^{O(1)}$,
and $b\ge1$. Use $2b$ independent words $z_1,\ldots,z_{2b}$, each
uniform on
$$
       \mathcal Z_m=\{z\in\{-1,0,1\}^m:|\operatorname{supp}z|=m/2\}.
$$
For every list $z$ choose a labelled order-$d$ sign Hadamard $A_z$.
Assume that given the first $b$ words and the table, each remaining word
is determined up to sign. The choice of the entire table may depend on
the entire list.

Suppose the following holds for **every** $x\in\{0,\ldots,d-1\}^d$.
For each $i$ there are at most $p$ homogeneous linear tests on $z_i$
with integer coefficients of magnitude at most $d^{O(1)}$. These
lists of tests may depend on $x$ and $z_1,\ldots,z_{i-1}$. Whenever all
tests give zero, $A_z x$ is determined by $x$ and the first $b$ words.
In particular this asks for the same response on **all** qualifying
continuations of a fixed prefix. The constants in polynomial bounds are
uniform.

**Necessary condition.** Such invisibility implies
$$
                 m=O\big(b(p+1)^2\ln^2(2d)\big).                 \tag{1}
$$
The same test works for transpose products. To rule out a simulation
of both orientations it suffices to use the forward one.

## A fixed support size with many zero replies

For any one list of $p$ tests and a uniform $z\in\mathcal Z_m$,
$$
    \Pr[\text{all tests vanish on } z]\ \ge\ d^{-O(p+1)}
                  \quad\text{if } m\ge C(p+1)\ln(2d).             \tag{2}
$$
Here $C$ can depend on the polynomial bounds. Merely subtracting two
binary words with equal replies leaves their distance unspecified. We
need the exact distance $m/2$ and a lower bound on its probability.

Write $B$ for an upper bound on the number of joint replies on binary
words of length $m$. We can take $B=d^{O(p+1)}$ by the integer bounds.
Choose a power of two $\ell=4a$ of order $\ln(2B)$ with a sufficiently
large constant. By the hypothesis we can take $\ell\le m$, so $\ell$
divides $m$.

Consider the $2a$-subsets of $[4a]$ containing $1$. Join two at Hamming
distance $2a$, that is, with intersection size $a$. Every coloring by $B$
colors has a monochromatic edge. Indeed, on an independent set the matrix
$$
       \left[\sum_{j=0}^{a-1}\binom{|S\cap T|}{j}\right]_{S,T}
                 \pmod 2
$$
is the identity. For $v=|S\cap T|\ge1$ the sum has parity
$\binom{v-1}{a-1}$ by Pascal's identity. This is odd exactly when
$a\mid v$, by extracting the coefficient of $X^{a-1}$ and using
$(1+X)^a=1+X^a$ over the binary field. Off the diagonal we have
$0<v<2a$ and $v\ne a$. The rank is at most
$\sum_{j<a}\binom{4a}{j}\le 3^a(4/3)^{4a}=(256/27)^a$, using
incidence columns for the $j$-subsets and bounding the sum with the
binomial expansion at $1/3$. There are at least $16^a/(2(4a+1))$
vertices, more than $B$ times this rank bound for our choice of $a$.

Embed these vertices in the binary $m$-cube by repeating each bit
$m/\ell$ times, applying one uniform coordinate permutation, then
adding a uniform binary word modulo two. Use the same random choices
for all vertices. Color by the joint test replies. For every fixed
ordered edge the ordinary difference after embedding is uniform on
$\mathcal Z_m$. There is always a monochromatic edge. A union bound
over at most $4^\ell$ ordered edges gives probability at least
$4^{-\ell}$ for the event in (2).

## The probability of identical products

Draw two lists $z,z'$ sharing their first $b$ words and with independent
remaining words. For any fixed $x$, sample the shared prefix in order
and then the two suffixes in order. At each word the tests have already
been specified by previous words. By (2) and the chain rule, the chance
that all tests on all $3b$ draws vanish is at least
$$
                         d^{-O(b(p+1))}.                          \tag{3}
$$
If $m$ is too small for (2), (1) already holds. The event in (3)
forces identical raw products. This bound holds also after averaging
over independent uniform $x$ on the integer grid.

For the reverse bound, condition on any prefix. Suppose each individual
table has conditional probability at most $e^{-H}$. Here we can use
$H=b\ln(|\mathcal Z_m|/2)\ge b(m/2-1)\ln 2$. For a fixed pair of raw
tables $A,A'$ put $r=\operatorname{rank}_{\mathbb R}(A-A')$. Then
$$
 \Pr_x[Ax=A'x]\le d^{-r},\qquad
 \operatorname{Ham}(A,A')=\|(A-A')/2\|_F^2\le dr .
$$
The first inequality follows by fixing all but $r$ independent
column coordinates. The second uses the operator norm bound $\sqrt d$
on the half-difference. For any integer $R\ge1$, the
[cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md#bounds)
puts at most $\exp(O(R^2\ln^2(2d)))$ tables within $dR$ sign changes of
any one table, using $\min(R,d)$ for its radius parameter. Thus
$$
 \Pr_{z,z',x}[A_z x=A_{z'} x]\le
             \exp\big(O(R^2\ln^2(2d))-H\big)+d^{-R}.              \tag{4}
$$
For this step first fix the prefix and $A_z$, then use conditional
independence for $A_{z'}$. The bound is uniform in the prefix.

Choose $R=O(b(p+1))$ large enough that $d^{-R}$ is at most half of
(3). Comparing gives $H=O(b^2(p+1)^2\ln^2(2d))$, proving (1).
This argument covers even a lift in which each changed word can change
the whole table. The high ranks make equal products rare, and the low
ranks leave too few different tables for the required probability.

## Applying the test to the projector path

In the [path construction](path.md#the-path) let $M=2^u$, with $Q+1$ edges and
$m=\operatorname{pow2ceil}(Q u^2)$. Consider raw sign Hadamards of
order $d$ polynomially related to $M$ whose **fixed** half-by-half
submatrix has the prescribed kernel in the public coordinates.
The choice of a raw lift is arbitrary. For each instance one lift is
fixed before a product is requested. A simulator knows the construction
and can only query the exact projector onto this kernel on integer vectors
of peak $d^{O(1)}$. It may use unrestricted computation. Write $q$ for the worst
case number of calls of a deterministic simulator for arbitrary exact
$A_z x$ on the above grid.

### Two free groups force many calls

Fix the entire path and all but two free groups of the register $V$.
There are $M/(2m)$ groups, tending to infinity under the path parameters.
For each of the two remaining groups use an arbitrary word from
$\mathcal Z_m$ on the first $m$ positions and zeros on the rest. The
kernel restricted to the group is precisely the line through that
word, so the table determines it up to sign.

Run the simulator on the responses from the fixed summands of the
[projector formula](path.md#the-path), omitting the two free groups.
Each query gives one test per group. Sum over the eight public copies
of the query there and take the inner product with the unknown word.
When all tests vanish the omitted summands are zero at every step.
By induction these are the actual replies, and the simulator returns
the same product on all such pairs of words. In this and the next simulation, extend the decision tree by halting at
infeasible histories, retaining all test lists generated up to that point
and using empty lists thereafter. A continuation passing the tests gives
an actual history at every step by induction.

Thus (1) applies with $b=1$ and $p=q$. Since $\ln(2d)=O(u)$ and
$m\ge Qu^2$, it gives
$$
                              q=\Omega(\sqrt Q)                   \tag{5}
$$
as $Q$ grows. The proof used a fixed choice of all path edges.

### Varying only the path edges

Even with **all** free groups fixed, simulating the product requires
$$
                              q=\Omega(Q^{1/3}) .                 \tag{6}
$$

Suppose $1\le q\le (Q+1)/2$, since the larger case is immediate and
a zero-call simulator can be padded. Freeze all the free filler masks
and all edges before the final $2q$. Give these fixed choices to the
simulator. On each remaining edge take any word from $\mathcal Z_m$
in the first $m$ positions, padded by zeros. The edge's repeated
packet in $B$ has the form
$$
          (t_i+t_{i+1})(\mathbf1_r\otimes z_i)/g
$$
and the packet in $S$ is
$$
          h(t_i-t_{i+1})(e_1\otimes z_i).
$$
Here indices may be shifted to the original edge numbers. Restriction
of the kernel to the $B$ packet gives the line through the repeated
word. Thus the table determines each word up to sign, even though
the lift need not expose the words in any specified raw cells.

For a projector call, sum its input over the duplicate copies in the
public embedding. On an edge require that the sum over the $r$ copies
of the $B$ packet and the first copy of the $S$ packet both have zero
inner product with its word. These are two homogeneous tests with
polynomially bounded integer coefficients. The scale factors $1/g,h$
do not enter the zero tests.

Number the variable edges from $1$ through $2q$. On call $j$ impose
these tests on all variable edges $i\ge j$. Their contributions to
every path column inner product vanish. The column belonging to a
vertex touches only its incident edges and possibly the initial public
block. Therefore the columns with possibly nonzero coefficients touch
no variable edge beyond $j$. The columns are orthogonal with public
squared norms, and the filler is fixed. Thus the projected answer can
be computed with the words through $j$ alone. By induction the input
to call $j$ is determined by $x$ and the words through $j-1$ on this
branch. To define the tests even on inconsistent prefixes one may run
the same truncated response rule and use empty lists if the simulator
leaves its bounds.

Edge $i$ has at most $2\min(i,q)$ tests, each specified before its own
word is needed. After all calls the answer depends only on $x$ and the
first $q$ variable words. An exact simulator therefore meets the
criterion with $b=q$, $p=2q$. Formula (1) gives
$Q u^2\le m=O(q^3\ln^2(2d))=O(q^3u^2)$, proving (6).

Freezing the filler makes a long boxed vector easy on this subfamily.
One can simply add its known disjoint words. The simulation still has
to work on every member. The argument leaves open a direct adversary
imposing additional restrictions on the suffixes and the cost of
finding just one useful direction from raw products.

## Two raw rows suffice in the displayed layout

On the full family, suppose the [slot layout](path.md#slots-doubling-and-the-gap)
of the specific raw construction is public. In the two equations
[enforcing signed constants](path.md#enforcing-signed-constants)
on $V$, take the blocks with $W D_H$ and $W D_\sigma$, undoing their
known overall signs. The first Walsh row is constant, so their first
rows reveal the support signs and the group signs of all free words.
This takes just two raw rows. Indeed in the outer Walsh formula choose
$\ell=j=0$ and the first inner row. On the first $d/4$ rows and first
$d/4$ columns the doubled table in raw signs is exactly the raw outer
table, since the first half of [the doubling matrix $D_0$](dense.md#compiling-linear-constraints) is the identity.

Set $A,B,S$ to zero and set $V$ to the recovered signs on the recovered
support, zero elsewhere. Apply the public placement $J$. This is the
sum of the free columns, has peak one and squared length
$8(M/(2m))(m/2)=2M$, and lies in the exact kernel. Reading just the two
length-$M$ strips and writing the output takes $O(d)$ work, or one can
obtain the rows by two transpose products on unit vectors. This uses
the actual layout. The simulation bounds (5) and (6) need no such
access to the mask blocks.

## A small check

At $m=\ell=8$, the test $z_1+z_2=0$ has three possible replies on
binary words before taking differences. There are 35 vertices and an
independent set has size at most 9. Exactly 360 of the 1,120 signed
words pass this test. In a two-edge toy path use one initial coordinate
and $r=g=h=1$. A query with this test on both repeated packets gives
the same answer for two disjoint choices of the second word, but can
expose the first. The check multiplies the orthogonal projection by
144 to keep the arithmetic integral.

For the raw collision bound, swapping the first two columns of order-four
Walsh changes four cells with rank one. Exactly 64 of 256 grid queries
collide, attaining $d^{-1}$. The checks illustrate the two estimates
separately. They do not build a raw lift of the toy path.

~~~sh
python3 -B - <<'PY'
from itertools import combinations, product
from math import comb

V = [frozenset((0, *s)) for s in combinations(range(1, 8), 3)]
E = [(x,y) for x in V for y in V if len(x & y) == 2]
assert len(V) > 3 * sum(comb(8, j) for j in range(2))
for x in V:
    for y in V:
        assert (1 + len(x & y)) % 2 == (x == y or len(x & y) == 2)

U = [z for z in product((-1, 0, 1), repeat=8) if z.count(0) == 4]
Z = [z for z in U if z[0] + z[1] == 0]
assert len(E) * len(Z) >= len(U)

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def project(z, w, y):
    O = (0,)*8
    u = [(1,) + z + z + O + O,
         (0,) + z + tuple(-a for a in z) + w + w,
         (0,) + O + O + w + tuple(-a for a in w)]
    assert all(dot(v,t) == 0 for v,t in combinations(u,2))
    return tuple(sum((144 // dot(v,v))*dot(v,y)*v[i] for v in u)
                 for i in range(len(y)))

z = (1,-1,1,-1,0,0,0,0)
w = z[4:] + z[:4]
assert z in Z and w in Z
p = (1,1,0,0,0,0,0,0)
y = (1,) + p + (0,)*8 + p + (0,)*8
assert project(z,z,y) == project(z,w,y)
assert project(z,z,y) != project(w,z,y)

A = [[(-1)**((i & j).bit_count()) for j in range(4)] for i in range(4)]
B = [[r[1],r[0],r[2],r[3]] for r in A]
assert sum(a != b for r,s in zip(A,B) for a,b in zip(r,s)) == 4
hits = sum(all(dot(r,x) == dot(s,x) for r,s in zip(A,B))
           for x in product(range(4), repeat=4))
print(len(V), len(E), len(U), len(Z), hits)
PY
~~~

The expected output is <code>35 630 1120 360 64</code>.
