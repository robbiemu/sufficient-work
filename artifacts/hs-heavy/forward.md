# Learning the hidden factors with forward products alone

The [two-set obstruction](../hs-pair/reached.md) separates relative
actions from products through the physical table. The [earlier escape](../hs-pair/escape.md)
uses both product orientations and the identity or reflection of the
relative action at each position. The [scattered reconstruction](../hs-pair/slots.md)
uses individual cells, a bounded codimension for common switches and
the relation between the two factors at a position.

Here a **forward** product means the exact output of the physical raw
table $A$ on a bounded integer input. We allow **independent switches of
arbitrary codimension** on the private factors. The first task is to
learn enough to invert each factor, using the same inputs at all hidden
positions. The last product then identifies all the positions.

## Claim and charges

Use the public layout of [the scattered reconstruction](../hs-pair/slots.md#precise-family),
including physical $(b,x)$, the two public maps $O_i$ and field data.
Write $n=2^L$, $t=2mn$, with $m$ latent positions. In brief, the hidden
slot $j$ is separately permuted among the $m$ slots at each $(b,x)$,
where $b$ is a bit and $x\in\mathbb F_2^L$. For physical row $r$ of
type $i$,
$$
          A[r,(j,b,x)]=\chi(a,j)(-1)^{ib}P_{j,i}[L_j(r),x] .       \tag{1}
$$
Here $a$ is the public row component in the field of order $m$.
The normalized matrices $O_i[r,(j,w)]=m^{-1/2}\chi(a,j)1_{w=L_j(r)}$
are orthogonal. As in the cited construction their forward and inverse
maps cost $\widetilde O(t)$, using Walsh transforms on the offset
coordinate and then on the field, with the known phase and address
permutation at each frequency.

For **each** factor $P=P_{j,i}$, independently, take an arbitrary signed
row permutation of raw Walsh. Multiply all rows with frequencies in one
unknown affine flat $F=w_0+V$ by the same unknown function $g(x)\in
\{\pm1\}$ invariant under translations in $U=V^\perp$. A trivial switch
is allowed. In particular the two types may have different bases, flats
and functions. This preserves orthogonality since multiplication by $g$
preserves that frequency span. No bound on $\dim U$ is assumed.

Deterministically recover all slots and a linear circuit for $A$ of size
$\widetilde O(t)$ using
$$
     O(1+\log^3 n+\log(2m))\ \text{forward products}
     \quad\text{and}\quad\widetilde O(t)\ \text{other work}.
$$
All discovery inputs are binary except the last, of height at most $m$.
No transpose product or additional cell read is needed. The other work
uses only polynomial-size integers and binary operations on short words.
Product costs must be added. The conclusion is conditional on this
layout. The proof does not test the promise.

For $D(j,b,x)=(-1)^b$ and arbitrary sets $R,T$ of $\sqrt t$ rows,
when $m\le\sqrt t$, the local sign satisfying
$$
             \|1_R A z\|^2+\|1_T AD z\|^2\le 2t\sqrt t              \tag{2}
$$
also takes $\widetilde O(t)$ additional **short** arithmetic. This
includes the disjoint sets at the original obstruction widths. A
known physical permutation can be used to prescribe the disagreement
classes. Any final reports can be obtained with the circuit or checked
by two extra signed forward products.

More generally, after discovery the [circuit selector](../kh-sprint-2026-12-19/h1/circuit.md)
applies to any real bank in the project's exact-real arithmetic with
large registers, also after a public outer Walsh mix of independently
learned blocks. That selection theorem uses the actual circuit.

## Parallel observations of one private factor

Put the same vector $f(x)$ on every physical slot at $(0,x)$, zero on
the other half. Applying $O_i^\top/\sqrt m$ to the type-$i$ portion
of the answer gives $P_{j,i}f$ for **every** $j,i$. This operation can
use integer sums and a division by $m$. We describe what to do for
one factor with common queries of this form.

Query the coordinate vectors at $0$ and the $L$ binary unit addresses.
As in [the interpolation step](../hs-pair/slots.md#learn-an-envelope-for-each-label),
these columns determine the unique signed character in each row
matching all observed entries. Let $E$ be this interpolated array.
Its frequencies may repeat, but $E^\top$ is still easy to apply by
signed accumulation into frequencies and Walsh. Let $J$ be the
switched rows, and let $(-1)^{\beta+\alpha\cdot x}$ interpolate $g$.
Then the interpolated frequencies shift by $\alpha$ precisely on $J$
(the shift may be zero). On $J$ the interpolated rows equal the true
ones times
$$
                      s(x)=(-1)^{\beta+\alpha\cdot x} g(x) .
$$
Off $J$ they agree. The observable operator
$$
             Y=E^\top P/n-I=\operatorname{diag}(s-1)\Pi_F, \qquad
             \Pi_F[x,z]=
                  \frac{(-1)^{w_0\cdot(x+z)}}{|U|}1_{x+z\in U}       \tag{3}
$$
follows by subtracting $P^\top P/n$. In fact $P_J^\top P_J/n=\Pi_F$
by summing the characters of $F$. Where the sum survives, $g(x)g(z)=1$.
Equation (3) is also a direct proof that the switched rows have the
same span as before.

At a defective $x$ with $s(x)=-1$, a row of $Y$ is a signed sum over
$x+U$ times $-2/|U|$. The signs could make a dense query vanish.
The following binary tests find an odd subtotal regardless of them,
while learning the unknown subspace.

## An odd subtotal on every affine coset

Identify the address space linearly with the field $\mathbb F_{2^L}$
using a polynomial basis. The case $n=1$ is immediate. Write
$h=2^k$ for the size of a binary affine coset $C=x+U$. Its monic root
polynomial has the form
$$
          G_C(X)=\prod_{z\in C}(X-z)
                 =\sum_{i=0}^k c_i X^{2^i}+c_*,\quad
                   c_k=1,\quad c_0\ne0 .
$$
The nonconstant coefficients depend only on $U$. Start with $G_{\{0\}}=X$.
In extending a subspace $W$ by a vector $v$ outside it, the new
polynomial is $G_W(X)^2+G_W(v)G_W(X)$ by additivity. This proves
the form and nonzero linear coefficient by induction. Translation
changes only the constant.

Put $S_a=\sum_{z\in C}z^a$ in the field, with $z^0=1$ even at zero.
Then
$$
               S_{h-1}=c_0,\qquad
               S_{2h-1-2^i}=c_0c_i\quad(0\le i<k).                \tag{4}
$$
Indeed the logarithmic derivative $G_C'/G_C=\sum_{a\ge0}S_a X^{-a-1}$
is $c_0/G_C$. Inverting $G_C/X^h$ at infinity, all products of two
nonconstant terms in the inverse series have degree at most $-h$,
since $h-2^{k-1}=h/2$ for $k\ge1$. Only the individual terms
$c_i X^{2^i-h}$ matter through degree $-(h-1)$. This gives (4),
including the first identity for $k=0$.

For every $0\le k\le L$ and every exponent in (4), query all $L$
binary coordinates of $z^a$ separately. These are $O(1+L^3)$ common
binary vectors. Compute $Yf$ for each. For every defective $x$, some
component of the $h-1$ test has odd signed subtotal on $x+U$, because
reducing modulo two removes all signs and $c_0\ne0$. Thus all defective
addresses are detected. If none occur, $P=E$.

The scale need not be guessed. At a defective address choose the least
$k'\in\{0,\ldots,L\}$ for which $2^{k'-1}(Yf)(x)$ is an integer on
every queried bit vector. This is $k$ by the odd subtotal, with
$k'=0$ testing divisibility by two. Clear this scale and reduce each
bit answer modulo two. By (3) they now give the field sums in (4).
From just one defective address recover the $c_i$ by division by $c_0$.
The zeros of $\sum c_i X^{2^i}$ are exactly $U$. Evaluate on all $n$
points and retain a binary basis by elimination.

Field setup fits the budget. For example, try the at most $n$ monic
binary polynomials of degree $L$ for irreducibility. Reject one having
a nonconstant gcd with $X^{2^a}-X$ for $1\le a\le\lfloor L/2\rfloor$.
Every reducible candidate has a factor caught this way, and a degree
$L$ irreducible passes. Repeated squaring modulo the candidate and
polynomial gcds use polynomial work in $L$ per candidate. A degree
$L$ element exists in the field of $2^L$ elements since the proper
subfields together have at most $\sum_{a\le L/2}2^a<2^L$ elements.
Generating each test uses repeated squaring in the chosen field.
For the integer work all denominators can be cleared by $n$, and the
scaled sums and their bit expansions have $O(\log(2t))$ bits.

## Completing the circuit

If $E$ has distinct frequencies, $\alpha\in V$. Otherwise all
frequencies of $F$ would have shifted into a disjoint translate already
occupied by unchanged rows. Thus $s$ is constant on each $U$ coset.
Choose a defective $x$ and a bit query giving $(Yf)(x)\ne0$. For
each basis vector $v$ of $U$ the whole coset is defective, and
$$
                  (Yf)(x+v)/(Yf)(x)=(-1)^{w_0\cdot v}.
$$
These bits specify exactly the frequency flat $F$. Indeed $V=U^\perp$.
The switched rows are exactly those with interpolated frequencies in
$F$, since the translation preserves this flat.

If $E$ has repeated frequencies, $\alpha\notin V$. For some $v\in U$
we have $\alpha\cdot v=1$, whence $s(x+v)=-s(x)$. The detected
defective set therefore has density one half. Across all factors of
this kind, choose one address hitting at least half the remaining
sets, by counting memberships. Query its column simultaneously and
repeat on the unhit sets. This costs $O(1+\log(2m))$ common products.
For each hit factor the rows differing from its interpolation on that
column are exactly $J$. This step needs no inversion of $E$.

Now $P$ is explicit as a circuit. On unswitched rows use $E$ on the
input, and on switched rows use $E$ on the input multiplied by $s$.
Both are Walsh transforms with recorded signs and indices. Reverse the
circuit and divide by $n$ for $P^{-1}$. To identify hidden slots apply
$A$ once to the physical slot numbers $1,\ldots,m$ at each $(b,x)$.
After the public inverse mixes and these factor inverses, one obtains
the sum and difference of the two slot numbers at each latent $(j,x)$.
Halving recovers the entire wiring. This proves the discovery bound.

## Short arithmetic for the two-set test

Choose a Walsh character of frequency $q$ on the $x$ axis independently
for each latent $(j,b)$. Leave one free sign for that piece. In a test
$(l,r)$, where $l=0,1$ and $r\in R,T$ respectively, the coefficient
of this sign is
$$
       \chi(a,j)(-1)^{(i+l)b}
                 (P_{j,i}W_n[q,:]^\top)_{L_j(r)} .
$$
For each piece minimize the sum of these squared coefficients over all
$q$. For an interpolated frequency $e$ the squared contribution is
$n^2 1_{q=e}$ on an unswitched row and
$((W_n s)_{q+e})^2$ on a switched row. Sum the test counts by type,
frequency and switch membership. Each switched sum over all $q$ is
one binary XOR convolution, computable by Walsh transform, multiplication
and inverse Walsh. This follows by expanding the product and using
character orthogonality. Retain both transformed sign spectra for
evaluating the actual coefficients with their signs. Thus the
minimization costs $O(n\log(2n)+|R|+|T|)$ arithmetic per piece up to
the public index operations.

For any test, averaging the squared coefficient over $q$ gives $n$ by
Parseval. Hence the sum of the selected piece costs is at most
$2mn(|R|+|T|)$. Orient the pieces successively, choosing the sign
giving the smaller current squared norm over the tests. The average
of the two choices adds just the new piece cost. This proves (2).
The work of orientation is $O(m(|R|+|T|))$ up to index operations.
All counts, coefficients and comparisons use integers of
$O(\log(2t))$ bits. The two-set proof only needs $m\le\sqrt t$
for charging the tests, and does not require disjointness.

## Small example and replay

For a one-dimensional coset $C=\{a,a+v\}$, $S_1=v$ even if both
signs in the physical sum are opposite. A coordinate of $v$ equal to
one gives an odd subtotal. On the other hand the all-ones input can
cancel exactly against the character on this pair. At order eight the
[even-parity switch](../hs-pair/slots.md#small-example-and-boundary)
has four doubled interpolated frequencies. Treating $E$ itself as an
orthogonal basis can therefore lose information.

This exact replay uses $m=2$, offset space of size one, $L_j(r)=w$,
$\chi(a,j)=(-1)^{aj}$ and $n=16$. The two sets of eight rows are
chosen disjointly. It checks the decoder on independent switches of
all five codimensions, the slot reconstruction, the character average,
orientation and final energy. For brevity it queries a defect column
separately for each colliding factor and evaluates the character costs
by enumeration. The shared greedy hitting step, fast convolution and
asymptotic charges are arguments above.

~~~sh
python3 -B - <<'PY'
from random import Random
from itertools import product
rng=Random(17111)
n,m,L=16,2,4
X=range(n)
K=range(m)
I=range(2)
J=list(product(K,I))
def W(x,y):
    return 1-2*((x&y).bit_count()&1)
def mv(A,v):
    return [sum(a*b for a,b in zip(r,v)) for r in A]
def tr(A):
    return list(zip(*A))
def exact(a,b):
    assert a%b==0
    return a//b
def mul(x,y):
    w=0
    while y:
        if y&1: w^=x
        x<<=1
        if x&16: x^=19
        y>>=1
    return w
def power(x,k):
    a=1
    for _ in range(k): a=mul(a,x)
    return a
def switch(k):
    U={0}
    while len(U)<1<<k:
        v=rng.choice(sorted(set(X)-U))
        U|={u^v for u in U}
    w0=rng.randrange(n)
    g=[rng.choice([-1,1]) for _ in X]
    e=rng.sample(list(X),n)
    c=[rng.choice([-1,1]) for _ in X]
    return [[c[w]*W(e[w],x)*(g[min(x^u for u in U)]
             if all(W(e[w]^w0,u)==1 for u in U) else 1)
             for x in X] for w in X]
def learn(probe):
    zero=probe(0)
    freq=[sum((probe(1<<b)[r]!=zero[r])<<b for b in range(L))
          for r in X]
    E=[[zero[r]*W(freq[r],x) for x in X] for r in X]
    Y={a:[b-n*f[x] for x,b in enumerate(mv(tr(E),probe(v)))]
       for a,(v,f) in tests.items()}
    # Y stores n times the operator (3) on each bit test.
    defect=[any(y[x] for y in Y.values()) for x in X]
    if not any(defect): return E,0
    x=defect.index(True)
    k=next(k for k in range(L+1)
           if all(y[x]*(1<<k)%(2*n)==0 for y in Y.values()))
    d=1<<k
    def moment(a):
        return sum((exact(Y[a,b][x]*d,2*n)&1)<<b for b in range(L))
    c=moment(d-1)
    assert c
    pol=[mul(moment(2*d-1-(1<<i)),power(c,n-2)) for i in range(k)]+[1]
    def value(z):
        v=0
        for i,h in enumerate(pol): v^=mul(h,power(z,1<<i))
        return v
    U=[z for z in X if not value(z)]
    assert len(U)==d
    if len(set(freq))==n:
        y=next(y for y in Y.values() if y[x])
        active=[all(y[x^u]==W(e,u)*y[x] for u in U) for e in freq]
        mode=1
    else:
        assert sum(defect)==n//2
        active=[a!=r[x] for a,r in zip(probe(x),E)]
        mode=2
    return [[E[w][z]*(-1 if defect[z] and active[w] else 1)
             for z in X] for w in X],mode
exps={2**k-1 for k in range(L+1)}
exps.update(2**(k+1)-1-2**i for k in range(L+1) for i in range(k))
tests={(a,b):((a,b),[(power(x,a)>>b)&1 for x in X])
       for a in exps for b in range(L)}
rows=list(product(K,I,X))
cols=list(product(K,I,X))
t=len(cols)
counts=[0,0,0]
for seed in range(20):
    P={q:switch((2*q[0]+q[1]+seed)%(L+1)) for q in J}
    slot={(b,x):rng.sample(list(K),m) for b in I for x in X}
    hidden=[(slot[b,x][c],b,x) for c,b,x in cols]
    A=[[W(a,j)*W(i,b)*P[j,i][w][x] for j,b,x in hidden] for a,i,w in rows]
    def apply(u):
        out=mv(A,u)
        return {(j,i):[exact(sum(W(a,j)*out[(2*a+i)*n+w] for a in K),m)
                        for w in X] for j,i in J}
    cache={}
    def probe(q,v):
        if v not in cache:
            f=tests[v][1] if isinstance(v,tuple) else [int(x==v) for x in X]
            cache[v]=apply([f[x] if b==0 else 0 for c,b,x in cols])
        return cache[v][q]
    learned={}
    for q in J:
        learned[q],mode=learn(lambda v:probe(q,v))
        counts[mode]+=1
    assert learned==P
    y=apply([c+1 for c,b,x in cols])
    decoded={q:[exact(z,n) for z in mv(tr(learned[q]),y[q])] for q in J}
    for (c,b,x),(j,_,_) in zip(cols,hidden):
        assert decoded[j,0][x]+W(b,1)*decoded[j,1][x]==2*(c+1)
    sample=rng.sample(range(t),16)
    labels=[(int(h>=8),r) for h,r in enumerate(sample)]
    word={}
    acc=[0]*len(labels)
    for j,b in J:
        def coeff(f):
            return [sum(A[r][c]*W(b,l)*W(f,x) for c,(k,h,x) in enumerate(hidden)
                        if (k,h)==(j,b)) for l,r in labels]
        choices=[coeff(f) for f in X]
        assert sum(v*v for u in choices for v in u)==n*n*len(labels)
        f=min(X,key=lambda f:sum(z*z for z in choices[f]))
        acc,s=min((([x+s*y for x,y in zip(acc,choices[f])],s)
                  for s in (-1,1)),key=lambda p:sum(z*z for z in p[0]))
        word[j,b]=[s*W(f,x) for x in X]
    assert acc==[sum(a*word[j,b][x]*W(b,l) for a,(j,b,x) in zip(A[r],hidden))
                 for l,r in labels]
    assert sum(z*z for z in acc)<=t*len(labels)
print(t,counts)
PY
~~~

Expected output is `64 [39, 32, 9]` for the width and counts with no defect,
distinct defective frequencies, and colliding frequencies respectively.
