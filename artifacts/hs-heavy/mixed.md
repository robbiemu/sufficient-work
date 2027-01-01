# Mixing the rows before clipping

For the [two-set test](../../docs/hs-pair.md#next-investigation) let $n=16^k$,
$r=\sqrt n$, $F$ a supplied raw sign Hadamard with rows $f_i$, $D$ a
balanced sign diagonal and $R,T$ disjoint row sets of size $r$. Put
$$
                  G=[F_R;(FD)_T]/\sqrt n .
$$
The target is a sign $z$ with $\|Gz\|^2\le 2(1+10^{-5})r$.
The [two trials](progress.md) use both $s$ and $Ds$ from an unused row.
There a row $Df_i$ from $i\in R$ immediately escapes the example.

We obtain two different conclusions about allowing **all** the heavy
rows as well.

* For arbitrary $F$ a deterministic algorithm either finds a sign of
  **zero** energy or constructs a sequence of mixed clippings and
  full responses that generates every physical row label. In particular
  it succeeds if the measured rows lie in any proper linear space closed
  under clipping and all physical row projections. Invariance under $D$
  is unnecessary. No description, conditioning, separation of column
  patterns or size bounds on their classes are needed.
  It costs $O(\log^2 n)$ bounded products and
  $O(n\log^2 n)$ other work including scattered reads.
* Keeping the nonlinear operations separate can fail even with a
  well-conditioned measured Gram. For $t=\Theta(n^{1/4})$ prescribed
  unused rows and **every** raw row of $R,T$ together, even after
  adjoining all their $D$-modulations, the entire span can capture only
  $O(n^{3/4})$ squared length of **any** bounded vector of energy
  $O(\sqrt n\,\operatorname{polylog}n)$. We give a tradeoff, a general
  bound in the opposite direction and a version with adaptive row choices.

Generating all labels gives no guarantee of identifying their entries.
This outcome can occur even when a zero-energy sign exists.
Unrestricted selection remains open.

## Force a larger set of rows or finish

Use the one-site clipping function $c(x)=\max(-1,\min(1,x))$ on all
sites at once. Allow linear combinations, clipping and projection
onto any individual physical row line. A nonzero response at label $i$
therefore generates $f_i$ up to scaling. Start with the actual measured
signs $f_i$ for $i\in R$ and $Df_i$ for $i\in T$. The initial list
of **raw** row labels is $A=R$. We know their indices and can apply
products without reading them in full.

At every stage with $m=|A|<n$, put $b=n/m$. Both are powers of two.
Keep one anchor row $\alpha$ of $F_R$ and orient columns by its signs.
A class consists of columns with the **same oriented pattern on $A$**.
There are at most $b$ sites in any class. Indeed for a class $C$,
$w=1_C\alpha$ has $|(Fw)_i|=|C|$ for all $i\in A$. Parseval gives
$m|C|^2\le n|C|$. Call a class full if it has size $b$.

### Recover full classes correctly even among arbitrary other columns

Let $L=\operatorname{diag}(\alpha)$ and form products by
$$
                        B=L F_A^\top F_A L/m .
$$
On any full class $C$ the rows of $B$ are **exactly** $1_C^\top$.
They equal one on $C$, and $B^2=bB$ with diagonal one proves that
the other entries vanish. This part of the [class count](classes.md)
survives arbitrary behavior off the full classes.

Run the median search of that note at **every** site, using known size
$b$ everywhere. Each site starts with interval $[1,n]$ and rank $b/2$.
At each of $\log_2 n$ rounds mark each site if its physical index is
in the left half of its own interval. Apply $B$ to this indicator.
Use the returned number at each site as the count, even when it is
fractional or negative. If it is at least the current rank follow the
left half, otherwise follow the right half and subtract the count
from the rank. Invalid sites can behave arbitrarily. In a full class
all intervals and ranks stay the same across its members and its
counts are correct, so each member gets its true lower median.

Group the sites by the returned indices. A full class therefore lies
entirely in a single group, and no group can contain two full classes.
The following tests either finish the signing or supply a signed
indicator $w$ on a nonempty set of **strictly fewer than $b$ sites**,
equal to $\alpha$ there, obtainable by the allowed operations.
To get the actual class of a given site $j$, compute
$$
                 x=F_A^\top F_A e_j,\qquad
                 w=\alpha_j\big(x-(m-1)c(x/(m-1))\big).
$$
For $m=1$ use $w=\alpha_j x$. The absolute extremum $m$ occurs precisely
on the true class and all other absolute values are at most $m-2$.
Here $x$ is just a linear combination of the current rows. Its
coefficients take $m$ scalar reads.

1. If some group has size different from $b$, query the class of any
   member. Use it if not full. If full, the group is oversized. Any
   member outside that full class must have a nonfull class, which we
   use instead.
2. Otherwise orient signs to give zero subtotal against $\alpha$ in
   each group, possible since $b$ is even. Use $\alpha$ on the first
   half in physical order and $-\alpha$ on the rest. Test the sign by
   the two forward products. If all tested responses vanish, return it.
3. A nonzero tested response supplies a measured sign $g$ whose oriented
   pattern $\alpha\odot g$ is nonconstant on some group. Read that row
   to find such a group, including the modulation where appropriate.
   Query the true class of one member. Use it if not full. A full
   class must now equal the group. Split its signed indicator into
   $w\pm g-c(w\pm g)$ and take the smaller part. These are precisely
   the two nonempty restrictions where $w=\pm g$ on its support.

In the tests above the choices of sites can use physical indices.
The claim about generation concerns the actual signed indicators and
their images. The auxiliary probes to select a mixed linear combination
need not themselves belong to the generated space.

### Grow by a factor of at least two

For the extracted $w$ write $a=|\operatorname{supp}w|<b$.
Every $i\in A$ still satisfies $|(Fw)_i|=a$. Obtain the entire $Fw$.
If some label $j$ has $0<|(Fw)_j|<a$, then $f_j$ is generated and
both signed indicators
$$
                         w\pm f_j-c(w\pm f_j)
$$
are nonempty. These are exactly the two parts where $w$ equals
$\pm f_j$ on its support. Keep the smaller. All the old rows are
still constant there up to the signs of $w$. Repeat until every
nonzero response has magnitude equal to the current support size $a$.

At this point $A'=\operatorname{supp}(Fw)$ contains $A$, and
$$
                   |A'|a^2=na,\qquad |A'|=n/a>m .
$$
Thus $A'$ is dyadic in size and has at least twice as many labels.
The new rectangle on $A'$ and the support of $w$ has rank one and
area exactly $n$. Record $w$ and its responses and continue with $A'$.
This uses at most $\log_2 n$ stages. If $A'$ ever becomes all labels, the
last $w$ is a signed singleton obtained by mixed operations starting
from the original measured signs.

**Access.** One $B$ product uses an indicator with anchor signs, a
forward product, restriction, a transpose on integers of magnitude at
most $n$, and rescaling. The count rule needs one comparison and at
most one subtraction per site in the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
Grouping by the returned indices uses arrays of length $n$.
All other products have signed indicator inputs or signed
row coefficients of height one. Each stage uses $O(\log n)$ products
and $O(n\log n)$ additional work. The two reports of a successful word
are already available. A splitting row $f_j$ costs at most $n$ reads
whenever needed. There is no scan of the entire enlarged list.
Unit products in the appropriate orientation can replace all these
column and row reads at the same asymptotic product count.

### What the exception means

Let $\mathcal S$ be any real subspace containing the measured sign
rows, closed under $c$ and the physical row-line projections.
Every recorded $w$ and every row at a label in the new list lies in
$\mathcal S$, so a proper $\mathcal S$ rules out the exception. There
is also an intrinsic description of this hypothesis.

Invariance under the row projections makes $\mathcal S$ the span of a
subset of the orthogonal raw rows. Multiply by the anchor $\alpha$
to put the constant in the space, retaining clipping since $c$ is odd.
Partition the columns by equality on this oriented space. One linear
combination distinguishes all distinct classes, by avoiding finitely
many proper hyperplanes. Affine rescalings followed by clipping separate
each consecutive pair of its distinct values by a step from $-1$ to
$1$. Taking differences and using the constant shows that the space
is **all functions constant on those classes**. Its projector has
constant diagonal $\dim(\mathcal S)/n$ because the raw rows are flat.
Thus the class sizes are all $n/\dim(\mathcal S)$. Conversely any
such signed partition space spanned by raw rows is invariant. The
algorithm needs neither the partition nor the row subset.
It uses exact products to deal with intermediate sets
for which many of the counts are meaningless.

One can also exchange the panels and seek $Dz$ by the same method.
The argument only uses the ability to test a proposed sign and retrieve
one failing sign row, together with the initial raw row set. It works
unchanged for other sign tests with those operations and even with just
one raw anchor as the initial set.

For example take order 16 Walsh in binary order with the constant
anchor and $R=\{0,1,2,3\}$. The first classes consist of sites with
the same low two bits. With $T=\{4,5,6,7\}$ and $D$ the character at 8,
the initial trial at frequency 8 gives zero. Here the measured rows
belong to the proper space spanned by frequencies $0,1,2,3,12,13,14,15$,
the characters in a subgroup, even though multiplication by $D$ itself
takes that space outside it.

With $T=\{4,5,6,9\}$ and $D$ the character at 1, the trial at 8 fails
the test at 9. The split gives a two-site set, say $\{0,4\}$, and
the next raw list consists of the eight frequencies with the
$2^2$ bit clear.
The trial at 4 then fails the test at 5, forcing the singleton.
Yet a sign at frequency 6 gives zero.

## Why mixing before clipping matters

Here is a boundary for every list containing **all** raw rows of $R,T$
and some unused rows, including their modulations. For any
$q=4^a\ge4$ with $4q^2\le r$, put $t=r/q$. Prescribe any $t$ physical
labels outside the $2r$ tested labels. There is a sign Hadamard for
which the span $\mathcal U$ of all $2r+t$ raw rows is $D$-invariant.
The measured row Gram $GG^\top$ has least eigenvalue at least $1/13$.
For every $z\in\mathbb R^n$,
$$
       \|P_{\mathcal U} z\|
          \le 2\sqrt{n/q}\,\|z\|_\infty+3\sqrt{13}\,\|Gz\|.          \tag{1}
$$
Even allowing arbitrary entries outside $\mathcal U$ does not undo
this bound on correlation with the **whole space**. Choosing the
largest allowed $q$ gives the claimed $n^{3/4}$ scale for squared
length. Row and column permutations permit arbitrary prescribed
$R,T$ and balanced $D$.

For comparison, take **any** $m=2r+t$ raw rows of an order-$n$
sign Hadamard and any $2r$ linear tests. In their raw row span there
is a vector in the unit box annihilating all tests with squared length
at least
$$
                            \frac{nt}{2m\ln(4n)}.                       \tag{2}
$$
Take $t$ orthonormal directions in the intersection with the kernel
and sum them with independent fair signs. The squared length is $t$
and the sum of the squared entries in any coordinate across the
directions is at most $m/n$ by the raw row projector. The sign tail
bound and the union bound give an outcome of maximum absolute entry
at most $\sqrt{2(m/n)\ln(4n)}$. Rescale. In our construction
$t/m=1/(2q+1)$, so (1) on the kernel is within a logarithmic factor of
this general existence scale. There is no algorithmic charge claimed
for (2).

### A small orthogonal change of basis

Use $X$ of size $q$ consisting of pairs of $a$-bit strings. Put
$$
 \phi(u)=(-1)^{u_1\cdot u_2},\qquad
 H_{u,x}=(-1)^{u_1\cdot x_2+u_2\cdot x_1}/\sqrt q,\qquad
 J=\operatorname{diag}(\phi).
$$
This is a symmetric Walsh basis. Summing over $x_2$ gives $H\phi=\phi$,
and hence
$$
        O=HJH=JHJ,\qquad O_{u,v}=\phi(u+v)/\sqrt q .
$$
Write $A_\sigma=\{u:\phi(u)=\sigma\}$ and $H_\sigma=H_{A_\sigma,A_\sigma}$
for $\sigma=\pm1$. The corresponding diagonal block of $O$ equals
$H_\sigma$ by $JHJ$ and equals $\sigma(2H_\sigma^2-I)$ by $HJH$.
In particular
$$
                H_\sigma^{-1}=2H_\sigma-\sigma I,\qquad
                \|H_\sigma^{-1}\|_{\rm op}\le2                       \tag{3}
$$
by the roots of the quadratic.

For a coefficient vector $v$ consider the square measurement
$$
                 L v=(v_{A_+},(Ov)_{A_-}).
$$
Knowing the first part, use (3) to solve for $v_{A_-}$. Thus
$\|v\|\le3\|v_{A_+}\|+2\|(Ov)_{A_-}\|\le\sqrt{13}\|Lv\|$.
Fix $u\in A_-$. If we omit just the second-part measurement at $u$,
the inverse column $g$ for it is supported on $A_-$ and equals
$H_-^{-1}e_u$ there. In physical sites it becomes
$$
          Hg=H(2\,1_{A_-} H e_u+e_u)=e_u-Oe_u+He_u .                 \tag{4}
$$
Here and below a set indicator in an operator product acts diagonally.
Thus $(Hg)_u=1$ exactly. Off $u$ the entries have magnitude at most
$2/\sqrt q$. For the remaining measurements $L'v$ write
$v=c_0g+v_0$, with $c_0=(Ov)_u$ and
$\|v_0\|\le\sqrt{13}\|L'v\|$. Evaluating at $u$ gives
$|c_0|\le |(Hv)_u|+\sqrt{13}\|L'v\|$. Since $\|g\|\le2$,
$$
                  \|v\|\le2 |(Hv)_u|+3\sqrt{13}\|L'v\| .             \tag{5}
$$
This holds also without the omission. Interchanging the two panels
replaces $v$ by $Ov$ and permutes the answers. The same physical
coordinate works because $HOv=JHv$.

### Fit the two row counts exactly

Take $Y$ binary of size $n/q$, and use the tensor of the raw versions of
$H$ and Walsh on $Y$. Fix a nonzero frequency $h$ on $Y$. Writing
$\chi_b$ for the characters on $Y$, take
$$
                         D(x,y)=\phi(x)\chi_h(y).
$$
It is balanced. Multiplication by $D$ exchanges the frequency slices
$b,b+h$, applying $O$ to their $X$-coefficients. Select
$p=t+t/(2q)$ disjoint pairs of such slices. There is room since
$2p\le |Y|$, and $t/q$ is a power of four at least four, so $p$ is
even. The selected slices define $\mathcal U$ by retaining **all**
their $X$-frequencies.

* On both slices of each of the first $p/2$ pairs put $A_+$ into $R$
  and $A_-$ into $T$. On both slices of each remaining pair exchange
  $R$ and $T$.
* In $t/4$ pairs of each kind omit the same $u\in A_-$ on **both**
  slices, leaving these labels unused. This drops $t/2$ rows from each
  panel, which previously had $pq=r+t/2$ rows.

Thus the $t$ unused labels in the selected slices can take all the
prescribed positions. In the first kind of pair, the measurements on
an input slice $b$ come from the raw panel at $b$ and the modulated
panel at $b+h$. They are exactly $L$ or $L'$ on its $X$-coefficients.
The second kind uses the interchanged system. The full square systems
have row Gram bounded below by $I/13$, and omitting rows takes principal
submatrices. Distinct input slices are orthogonal. This proves the
Gram bound for the actual tests.

Sum (5) in Euclidean norm over the selected slices. The first quantities
$|(Hv)_u|$ are magnitudes of the normalized $Y$-transform of $z(u,:)$.
Their combined norm is at most $\sqrt{n/q}\,\|z\|_\infty$. This proves
(1). A single omitted slice of the first kind gives the box vector
$z(x,y)=(Hg)_x\chi_b(y)$ with $Gz=0$ and
$$
         \|z\|^2=(n/q)(3+2/\sqrt q).
$$
Indeed $O_{x,u}=\phi(x)\phi(u)H_{x,u}$ and $\phi(u)=-1$, so (4)
differs from $e_u$ by entries of magnitude $2/\sqrt q$ on $A_+$,
of size $(q+\sqrt q)/2$, and nowhere else.

### Separate nonlinear moves and adaptive choices

A column from a single selected pair has form
$$
                         \chi_b(y)\,a(x,\chi_h(y)).
$$
The form persists under any physical row projection, multiplication
by $D$ and any common odd scalar function on the entries. One may take
many columns, each from one such pair. Multiplying all entries at
a site by a scalar function of **all** the column magnitudes there
also preserves the forms, since these magnitudes depend only on
$x,\chi_h(y)$. This includes simultaneous projection of each site
vector onto a Euclidean ball of common radius, as in the
[paired descent](progress.md#getting-the-fits-or-a-bounded-movement),
and odd grid rounding. A final arbitrary linear combination stays
in $\mathcal U$. The bound applies regardless of step counts and
adaptive scalar parameters. In particular starting that descent on
the full box with all the indicated single-row trials cannot produce
a bounded vector of squared length $n/\operatorname{polylog}n$
at squared energy $\|Gz\|^2=O(\sqrt n\,\operatorname{polylog}n)$
for the largest allowed $q$ and large orders, by (1).

For a precise adaptive version, hide the row permutation. One request
chooses a row and gets the **entire pair of slices containing it**,
with all raw entries and labels. Other computation is free.
Forward products on vectors in opened pairs and transpose products on
labels in opened pairs are already determined, including every output
coordinate. The oracle can keep every opened pair inside $\mathcal U$
for $t/2$ requests. For a fresh label in $R$ or $T$ use a fresh
complete selected pair. For a fresh outside label use a fresh selected
pair with omissions. There are at least $t/2$ of each kind initially.
Assign all remaining positions of that pair arbitrarily from the
unassigned physical labels of the required memberships, using up just
its own quotas. A request for an assigned label needs no new pair.
The remaining counts therefore always allow a completion.

Consequently even these adaptive trials, together with **every** heavy
row of the completed table, face (1). This is a limit on directions
correlating with the span. It is not a lower bound for arbitrary
physical products, for scattered probes or for freely chosen signs.
In particular a raw row in an unselected slice has energy zero.
Clipping a **sum across different pairs** need not preserve the
forms. The first algorithm above can use such sums.

In fact the first algorithm can solve the example without knowing
the hidden axes. Choose the $p$ pairs inside a proper linear subspace
$Y_0$ of the frequency labels on $Y$ containing $h$, of size the least
power of two at least $2p$. This is possible since $|Y|=rt>4p$.
The raw rows with frequencies in $X\times Y_0$ span the functions
constant on the cosets of the annihilator of that subgroup. This follows
by character orthogonality and dimension. The space is proper, closed
under clipping and raw row projections, and contains both panels since
the shift stays inside $Y_0$. All these facts persist under arbitrary
physical row and column permutations. Thus the mixed procedure must
return a sign of zero energy on this version of the obstruction.

## Exact check

This checks the two order-16 outcomes, the integer forms of (3) and
(4) at $q=16$, both kinds of missing measurement and the row counts
at $r=1024$. It uses the small factor rather than building an order
$2^{20}$ matrix.

~~~sh
python3 -B - <<'PY'
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def mv(A,x):
    return [dot(row,x) for row in A]
def w(i,j):
    return 1-2*((i&j).bit_count()%2)
F=[[w(i,j) for j in range(16)] for i in range(16)]
R=list(range(4))
def trial(A):
    b=16//len(A)
    labels=[0]*16
    ranks=[b*len(A)//2]*16  # scale the rank instead of dividing the counts
    for step in [8,4,2,1]:
        left=[int(a<=i<a+step) for i,a in enumerate(labels)]
        cnt=mv(F,[dot(f,left) if i in A else 0 for i,f in enumerate(F)])
        for i in range(16):
            if cnt[i]<ranks[i]:
                labels[i]+=step
                ranks[i]-=cnt[i]
    z=[0]*16
    for a in set(labels):
        C=[i for i in range(16) if labels[i]==a]
        assert len(C)==b and C[b//2-1]==a
        for j,i in enumerate(C):
            z[i]=1-2*(j>=b//2)
    return z
def check(T,d,z):
    return [i for i in R+T if dot(F[i if i in R else i^d],z)]
z=trial(R)
assert z==F[8] and not check([4,5,6,7],8,z)
T=[4,5,6,9]
assert check(T,1,z)==[9] and not check(T,1,F[6])
def split(A,g):
    x=[sum(F[i][j]*F[i][0] for i in A) for j in range(16)]
    a=[int(v==len(A))+b for v,b in zip(x,g)]
    v=[b-max(-1,min(1,b)) for b in a]
    return [i for i,h in enumerate(mv(F,v)) if h]
A=split(R,F[8])
assert A==[0,1,2,3,8,9,10,11]
assert trial(A)==F[4] and check(T,1,F[4])==[5]
assert split(A,F[4])==list(range(16))
q=16
X=range(q)
def swap(x):
    return 4*(x%4)+x//4
phi=[w(i%4,i//4) for i in X]
W=[[w(swap(i),j) for j in X] for i in X]  # 4 H
O=[[phi[i^j] for j in X] for i in X]  # 4 O
for i in X:
    for j in X:
        assert sum(W[i][l]*phi[l]*W[l][j] for l in X)==4*O[i][j]
        if phi[i]==phi[j]:
            assert sum(W[i][l]*(2*W[l][j]-4*phi[i]*(l==j))
                       for l in X if phi[i]==phi[l])==16*(i==j)
u=phi.index(-1)
g=[int(phi[i]<0)*(W[i][u]+2*(i==u)) for i in X]  # 2 g
z=mv(W,g)  # 8 H g
assert z[u]==max(map(abs,z))==8 and dot(z,z)==224
assert z==[8*(i==u)-2*O[i][u]+2*W[i][u] for i in X]
Jz=[a*b for a,b in zip(z,phi)]
for raw,mod,sgn in [(z,Jz,1),(Jz,z,-1)]:
    assert all(not dot(W[i],raw if phi[i]==sgn else mod) for i in X if i!=u)
    assert dot(W[u],mod if sgn==1 else raw)==32
r=1024
t=r//q
p=t+t//(2*q)
R=T=holes=0
for b in range(p):
    for i in X:
        if b%(p//2)<t//4 and i==u:
            holes+=2
        elif (b<p//2)==(phi[i]==1):
            R+=2
        else:
            T+=2
assert R==T==r and holes==t
print(R,T,holes,(r*r//q)*dot(z,z)//64)
PY
~~~

The expected output is `1024 1024 64 229376`. The open issue is
what to do when the mixed procedure reaches a singleton. The short
sequence reveals some full row combinations but gives no near-linear
description of the whole table.
