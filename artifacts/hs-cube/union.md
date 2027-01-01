# Signing when parity sees several pieces

The [intermediate-spectrum construction](midpoint.md) asks what to do
when one valuation has several affine pieces. Two changes suffice.
**Recover membership by finding the poles of a rational function. Then
choose the frequency subspace by counting crowded cosets.** Neither step
identifies the original pieces. The second works for any support with a
short formula.

## Scope

Use the [tests, coordinates and bounded products](midpoint.md#hypothesis-and-results)
there, with $n=2^k$, $1\le m\le n$ and $g_f=Wf$. All degree bounds and
numbers of pieces and layers below are fixed constants. A piece is
$$
         \{x\in L:\phi(x)=1\}
$$
for an unknown affine space $L$ and an unknown binary polynomial $\phi$
of bounded degree. This includes whole affine spaces. Allow the following
two promises.

* **One magnitude.** On the support of each nonzero test all $|g_f|$
  are equal. That support is a symmetric difference of boundedly many
  pieces. Ordinary unions are included by expanding OR over $\mathbb F_2$,
  since intersections are again pieces. Magnitude and size are unknown.
* **Several magnitudes.** Use the [known multipliers](midpoint.md#several-magnitudes-in-one-test)
  making $Y_f=\Gamma_f g_f$ integral, $\Gamma_f,1/\Gamma_f\le n^c$.
  On each nonzero row let $e_f$ be the least valuation at two.
  Nonzero entries have valuations $e_f+j$ with $0\le j<a$. On each
  such layer require constant absolute value and support an ordinary
  union of boundedly many pieces. The last layer can be a symmetric
  difference as above. The precise requirement for earlier layers is
  [weaker](#separating-valuations).

Call a whole support in the first case one layer. Impose size hypotheses
on **layer sizes**, with no lower bound on individual pieces. Thus
$r\le r_i\le Kr$ for retained layers $i$, with $r$ dyadic, $K$
polylogarithmic and $C=n/r$. The [smaller-layer exceptions](midpoint.md#smaller-supports)
are allowed.

This gives both conclusions of [midpoint](midpoint.md). At every scale,
for one scored request with live set $J$ of size $l$, probability weights,
$G=\sum_f w_f ff^\top$, $Q_G=G-\operatorname{diag}G$ and
$l\max_{j\in J}G_{jj}$ polylogarithmic, obtain $v$ on $J$ with
$$
  \|v\|_\infty,\ \max_f |f^\top v|\le 1,\qquad
  \|v\|^2\ge l/\mathrm{polylog}(2n),\qquad
  v^\top Q_Gv\le (2\nu/l)\|v\|^2
$$
for the requested inverse-polylogarithmic $0<\nu\le1$. When
$C\ge n^\gamma$ for fixed $\gamma>0$, get this conclusion with arbitrary
weights and constant absolute value $\Omega(1/\sqrt{\log(2n)})$ on $J$.
For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) at
these intermediate scales get a shared sign mask of peak at most
$\sqrt{2\ln(4mn)}$ on the normalized tests.

These deterministic reductions cost $\widetilde O(m)$ bounded products
by $A,A^\top$, no separate entry reads and $\widetilde O(mn)$ other
[exact-real operations](../kh-sprint-2026-12-19/h1/scan.md#statement).
Packed integers can use $\widetilde O(mn)$ bits each. We use the
measurement, signing and rounding steps of [midpoint](midpoint.md)
as specified below. This does not pay for products from a raw table,
establish the promise at successive walk states or settle general HS.

## Interpolating membership

After expansion let there be at most $b$ pieces of degree at most $d$
in a symmetric difference $S$. We will also mask $S$ by a binary
polynomial $\psi$ of degree at most $D$. Use a binary extension field of
degree $h=O(k+1)$ with $2^{h-1}>2bn$, embedding the frequency space $V$
linearly in a hyperplane $H$. Use the [doubling construction](midpoint.md#reading-all-the-support-equations).
Take $e\notin H$ and $s=b+d+D$. In a fixed basis of $H$ use
$$
       \mathcal Z=\{e+y:y\in H,\ \operatorname{wt}(y)\le2s\}.
$$
Each bit of $1/(z+x)$ is an indicator on the frequencies. Given parities
of sums against these indicators on the masked support, we know
$$
       R(z)=\sum_{x\in S}\frac{\psi(x)}{z+x}\qquad(z\in\mathcal Z).
$$
There are $O((k+1)^{2s+1})$ bit probes per mask. Row-dependent masks
below are simulated from common probes.

**Rational representation.** As a formal rational function
$R=N_*/D_*$, both polynomials have degree at most $bn$ and all exponents
have binary weight at most $s$. Indeed on a nonempty affine $L$ of
size $u=2^p$, let $P(X)=\prod_{x\in L}(X+x)$. It has a constant
term and powers of two only, leading term $X^u$ and constant nonzero
derivative. This follows by adjoining directions to a linear space via
$P(X)^2+P(v)P(X)$ and translating at the end. The numerator over $P$
for this piece has degree $<u$ and interpolates $P'\phi(x)\psi(x)$ on
$L$, by evaluating the sum after multiplication by $P$.

On $L$, each binary coordinate is a constant plus a linear combination
over the field of $X,X^2,\ldots,X^{2^{p-1}}$. On the direction space
these $p$ maps are independent by the root bound and span all
binary-linear maps to the field, a space of field dimension $p$.
Translate for $L$ and use constants for $p=0$. A product of at most
$d+D$ coordinates thus has exponents of weight at most $d+D$.
Reduce modulo $P$. Replacing a binary factor $X^{2^j}$ for $j\ge p$
by the $2^{j-p}$ power of the lower terms in $P$ strictly lowers
the exponent and never increases binary weight. This proves the bound
for the interpolant. Take the product of the at most $b$ denominators
and add the fractions, allowing repeated factors and cancellations.

**Reconstruction.** Solve the homogeneous linear system
$$
            N(z)=R(z)D_1(z)\qquad(z\in\mathcal Z)
$$
in the indicated exponent set for both unknown polynomials. Take any
nonzero solution. The cross product $ND_*-N_*D_1$ has binary degree at
most $2s$ on $e+H$, since raising to powers of two is binary-linear.
It vanishes on the ball defining $\mathcal Z$, so it vanishes throughout
$e+H$. Indeed evaluating a multilinear polynomial at the indicator of a
subset sums its coefficients on the subsets thereof, and induction
recovers every coefficient up through degree $2s$. The univariate degree
is at most $2bn<|H|$, so the cross product is identically zero. Thus
$D_1\ne0$ and the formal fraction is correct. In particular all-zero
evaluations are equivalent to an empty masked support, since each
surviving point gives a simple pole.

To test $x$, expand at $X=x+T$ and compare the first nonzero exponents
of $N$ and $D_1$, using $+\infty$ for a zero polynomial. The point
belongs exactly when the numerator's exponent is smaller. A denominator
zero alone could be spurious. For an exponent $j$, the expansion has
only terms $x^{j-i}T^i$ for binary submasks $i$ of $j$. There are at
most $2^s$ of them. For fixed $x$ every shifted coefficient bit is linear
in the stored row bits. For fixed row it is a binary polynomial of degree
at most $s$ in the bits of $x$. Either description gives a Boolean
formula of size $\mathrm{poly}(k+1)$, including the zero tests and the
comparison over polynomially many possible exponents. Field
constructions, systems and stored bits cost $\mathrm{poly}(k+1)$ per
row. No dense degree-$n$ polynomial arithmetic is needed per row.

## Obtaining the parities

Use the [indicator products and norm estimates](midpoint.md#reading-all-the-support-equations)
there. In the one-magnitude case take $\psi=1$. For an indicator $I$,
the exact squared normalized reply is
$$
         y_I=\langle g_f,I\rangle^2/\|f\|^2=A_I^2/r_i,
$$
where $A_I$ is the signed count. It is rational in $[0,n]$ with reduced
denominator at most $n$. Ignore scored rows of estimated squared norm
at most $n^{-8}$ as there. On the others, rounding product arguments to
denominator $n^{80}$ gives errors at most $n^{-79}$ in the numerator's
inner product and the squared norm. Since $\|I\|\le\sqrt n$, the error
in $y_I$ is below $n^{-40}$ at large widths.

Recover the rational exactly. Comparisons to distinct candidate rationals
of denominator at most $n$ have gap at least $1/n^2$, so use equality
tolerance $1/(3n^2)$. Bracket by consecutive integers, stopping on
equality. Between neighbors $a'/b'<c'/d'$ with $b'c'-a'd'=1$ compare to
their mediant. Every interior reduced fraction is a positive integral
combination of the two column vectors by the determinant, so the
mediant denominator is at most $n$ while the target is interior.
Accelerate consecutive updates of the lower endpoint by binary search
on $(a'+jc')/(b'+jd')$ for the largest valid $j$ with denominator at
most $n$ and value at most the target. Reverse for the upper endpoint.
Unless done, the runs alternate, giving at least Fibonacci growth of
successive updated denominators and $O(\log^2(2n))$ comparisons.

Some $A_I$ is odd by the nonempty-support test above. Thus among nonzero
$y_I$ the **minimum valuation at two** is exactly $-v_2(r_i)$ and is
attained precisely by the odd counts. This gives all needed parities.
After interpolation, count the support by the packed sum below. Use
that exact size in the subsequent signed probes. This works even when
the size has large odd factors.

## Separating valuations

For the integer case measure in units of $Y_f$ as in
[midpoint](midpoint.md#several-magnitudes-in-one-test). Include the
unmasked field probes. The least valuation of any nonzero unmasked
reply is $e_f$ since some bit probe sees odd parity on the first layer.
All-zero replies mean a zero row. Divide by $2^{e_f}$.

Write $S_j$ for the support at relative valuation $j$. The precise
additional promise is that for every $x\in S_j$ a degree at most $D$
binary polynomial vanishes on all lower layers and takes value one at
$x$. For ordinary unions below $j$, take a product over the lower pieces.
Outside the piece's affine space use a violated defining equation.
Inside it use $1+\phi$ when the point is absent. This costs constant
degree. For a symmetric difference this separation need not hold.
For example the full cube XOR one point leaves a hole whose indicator
has degree $k$.

Start with the space of all degree at most $D$ binary masks. At level
$j$ keep a basis for the subspace vanishing on the earlier layers.
For each basis mask, the masked replies divided by $2^j$ are integral.
Their parities give the field evaluations on the masked $S_j$. Decode
each by interpolation and take the OR of the resulting membership
tests. The separation promise ensures every point of $S_j$ is seen by
some basis member. The map from masks in this subspace to these
evaluations is binary-linear, since on $S_j$ only the parity matters.
Its kernel is exactly the masks also vanishing on $S_j$, by the
all-zero criterion. Binary elimination gives the next basis.

For common measurements include the field indicators multiplied by each
squarefree monomial of degree at most $aD$. A mask is an XOR of monomials
$m_i$ of degree at most $D$. Its integer lift modulo $2^{j+1}$ is
$$
    \sum_{1\le |U|\le j+1}(-2)^{|U|-1}\prod_{i\in U}m_i,
$$
by expanding $(1-\prod_i(1-2m_i))/2$. Hence every masked reply needed
after the first division is available by rowwise linear combinations.
The number of products and all rowwise processing retain polylogarithmic
overheads. Constant magnitude within a layer is unnecessary for this
integer decoder.

## Choosing a subspace from membership alone

The remaining steps only need membership formulas, the sizes, and
access to the signed probes. Pack one row for each test-layer pair
using the [formula construction](../kh-sprint-2026-12-19/h1/factor-codes.md#a-formula-version).
For each frequency form a column code whose residues give the membership
bits. Summing the codes and decoding once gives all sizes. In the
reverse orientation pack the frequencies instead, evaluate each smaller
layer on their bits and add. Decoding gives the union to forbid, whose
projection to any quotient is then an ordinary scan. This also permits
the [dyadic search for $r$](midpoint.md#smaller-supports).

Use the same $B,P=B^{40},\eta=B^{-2}$ as [midpoint](midpoint.md#selecting-and-reading-a-small-part-of-each-support).
For actual signs let $C\ge n^\gamma$ and take $t$ the least power of
two at least $\sqrt{PC}$. We want a subspace of size $t$ meeting
each retained layer in at most a constant number of points **in every
coset**. The construction below applies to arbitrary subsets of sizes
at most $Kr$.

Start with the zero subspace. At the current quotient of size $N$ let
$c_{ix}$ count the points of layer $i$ in coset $x$. Adjoining a nonzero
quotient vector $v$ replaces each pair $x,x+v$ by one label with summed
counts. Fix
$$
     q=\lceil16/\gamma\rceil+1,\quad H_0=2^q,\quad
     \alpha=2^{\lfloor\gamma k/4\rfloor},\qquad
     C_j=\#\{(i,x):c_{ix}\ge2^j\},\quad
     \Phi=\sum_{j=0}^q\alpha^j C_j .
$$
One may use a fixed rational lower bound for $\gamma$. Initially only
$C_0$ can be nonzero and $\Phi\le 2amn^2$ (take $a=1$ for one magnitude).
The count $C_0$ never increases. For $j\ge1$,
$$
 C'_j\le C_j+\sum_{i,x}
      [c_{ix}\ge2^{j-1}]\,[c_{i,x+v}>0].
$$
Indeed a newly qualifying pair must have two occupied sides and at least
one reaching half the threshold. For uniform nonzero $v$ the expected
second term is at most $Kr C_{j-1}/(N-1)$, by counting occupied labels.
Choose $v$ making the weighted sum of the second terms no larger than
its mean. Then
$$
       \Phi'\le(1+\alpha Kr/(N-1))\Phi .
$$
Before each merge $N\ge2n/t$, so the excess factor is at most
$\alpha Kt/C=O(K\sqrt P\,n^{-\gamma/4})$. Over at most $k$ merges the
growth factor is $1+o(1)$. Since $\alpha^q=\Omega(n^4)$ and $m\le n$,
at every step $\Phi<\alpha^q$ for large $n$. Thus $C_q=0$ throughout.

**Computing the choice.** Fix the bits of $v$ successively by conditional
averages. For a prefix map $\pi$ and candidate prefix $p$, write $U_x$
and $V_x$ for the two threshold bits in one layer, suppressing $i,j$.
The sum of its collision counts over all admissible $v$ is
$$
     \sum_z\left(\sum_{\pi x=z}U_x\right)
           \left(\sum_{\pi y=z+p}V_y\right)
            -[p=0]\sum_x U_x V_x .
$$
The subtraction excludes $v=0$. Divide by $N/2^{|p|}-[p=0]$, skipping
empty choices. Basis extension and relabeling after each merge use
binary elimination and a scan.

Keep the count codes as sums of original column codes. On counts
$0,\ldots,H_0-1$ the threshold bits are polynomials of degree at most
$H_0-1$ by interpolation. Multiply by $(H_0-1)!$ for integer
coefficients and allow its square in the collision sum. These are fixed
constants. Compute the displayed expression packed over layers, sum
over $j$ with weights and decode once per prefix choice, then sum over
layers. The scaled answer per layer is bounded by
$q\alpha^q N^2((H_0-1)!)^2$, polynomial in $n$. The
[integer codes](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding)
thus need only $O(\log(2n))$ bits per modulus. Each prefix uses
$\widetilde O(n)$ operations on unreduced column codes followed by
$\widetilde O(mn)$ decoding work. Sums over labels add $O(\log(2n))$
bits to maximum heights and polynomial evaluations multiply heights by
a constant. There are $O((k+1)^2)$ prefix trials, giving the claimed
operation and register bounds. In particular there is no separate
decoding of all cosets against all layers.

## Spending the counts

For the [all-scale scored construction](midpoint.md#the-scored-cube-at-all-scales)
use $s_0=PC$ slots on $N=n$ labels with weights $c_{ix}$ the membership
bits. For actual signs use $s_0=t$ slots on $N=n/t$ quotient labels
with weights the final coset counts. Both use
$$
       P_i=s_0 r_i/N,\qquad P\le P_i\le4KP.
$$
Forbid the smaller layers or their projections, respectively, so there
are at most $B^{-4}N$ forbidden labels. In each case choose slots
$x_u$ with
$$
       \sum_u c_{i,x_u}\le(1+\eta)P_i .
$$
Indeed the [sampling lemma](midpoint.md#selecting-and-reading-a-small-part-of-each-support)
extends to these nonnegative integer weights. Use the same initial
cycling on allowed labels. If the current total is $w_i$, the row of
pair differences has squared norm at most $H_0 w_i$ by
$(c-c')^2\le H_0(c+c')$. Normalize by rounding $\sqrt{H_0 w_i}$ up to
a dyadic power, preserving zero rows. The capped merge thus gives
next total at most $w_i/2+O(B^5\sqrt{H_0 w_i})$. The relative rise
over all stages against the current width times $r_i/N$ is at most
$O(B^6\sqrt{H_0/P})=o(\eta)$ while the ratio is at most two. Its
initial value is at most $1+O(B^{-4})$, proving the required induction.
For the first construction use $H_0=1$. In the second, each column
code for a coset is already a sum over all its points. Reuse these
codes for repeated slots.

There are only $O(aKP)$ hits per test even counting repetitions. Recover
all signed coefficients on the selected frequencies by the
[residue and bit probes](midpoint.md#selecting-and-reading-a-small-part-of-each-support).
The maximum hit count can itself be read from the packed sums. Denote
the squared spectral norm in layer $i$ of test $f$ by $\rho_i^2$.
For the first construction the layer contributes at most
$(1+\eta)\rho_i^2$ to the effective row's squared norm by constant
magnitude. The layers are disjoint, so the [signed objective and
rounding](midpoint.md#the-scored-cube-at-all-scales) give the claim.

For actual signs, use the [slot coefficients and swap layers](midpoint.md#from-selected-frequencies-to-actual-signs)
there. On a slot $u$ write $h_{iu}=c_{i,x_u}$. Under uniform placement
of that slot, Walsh orthogonality within its coset gives mean square
$\sum_{i\text{ of }f}\rho_i^2 h_{iu}/P_i$ for its coefficient. Summed
over slots this is at most $(1+\eta)\|f\|^2$. At any placement the
coefficient's square is bounded by
$$
      B_u=a\sum_{i\text{ of }f}\rho_i^2 h_{iu}^2/P_i
$$
by Cauchy–Schwarz across layers. Thus
$\max B_u\le aH_0^2/P$ and $\sum B_u\le a(1+\eta)H_0$. The coefficient
for swapping slots $u,v$ has magnitude at most $B_u+B_v$. Its row of
swap coefficients has squared norm $O(a^2 H_0^3/P)$, just as required
for the sparse conditional expectations there. The final row norms,
the sharp mask and the scored move follow by the same finishing
argument. Bounded widths use the [finite fallback](midpoint.md#reading-all-the-support-equations).

## Two pieces and exponentially many

Take even $h\ge2$, $Q=2^{2h}$ and $n=2Q^2$. Index columns by
$(a,y_1,y_2,z)$ with one bit $a$, two $h$-bit strings $y_1,y_2$ and
a $2h$-bit string $z$. Use the Walsh sign rows multiplied by
$$
                (-1)^{y_1\cdot M_a y_2}
$$
with $M_0,M_1$ invertible binary matrices, allowed to depend on the
row's frequency in $z$. Distinct last frequencies are orthogonal by
summing over $z$. Equal last frequencies use a common multiplier,
giving a sign Hadamard.

For the flat normalized bank, remove the frequency shift of each row.
Summing over $y_1$ forces $y_2=M_a^{-1}u$ at first inner frequency
$u$. The two signs in the sum over $a$ then agree exactly on
$$
        \sigma=v\cdot(M_0^{-1}+M_1^{-1})u ,
$$
where $\sigma$ is the frequency of $a$, $v$ the frequency of $y_2$
and the last frequency is zero. Hence there are $Q$ coefficients of
absolute value $1/\sqrt Q$. This graph uses a single quadratic selector
and $C=2Q$. Restricting to the live half fixing one $z$ bit frees the
corresponding last frequency and doubles the size with the same flatness
after normalization. Thus the example also works against every scored
output half.

* Set $M_0=I$ and $M_1=I+e_1e_2^\top$. The graph $\sigma=v_1u_2$
  splits at $u_2$ into two disjoint affine pieces at the same valuation.
  It is nonaffine since the two inputs $(v_1,u_2)=(1,0),(0,1)$ give
  zero and their sum gives one.
* Instead take $M_1$ block diagonal with blocks
  $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$.
  Then $I+M_1^{-1}$ is invertible. Every affine space in the graph
  projects injectively to a space on which the quadratic is affine.
  Its direction is orthogonal to itself under the nonsingular polar
  form, so has dimension at most $h$. Even an overlapping ordinary
  affine cover therefore needs at least $2^h$ pieces. An XOR of
  $O(h)$ affine pieces is immediate by expanding the quadratic.

These distinctions concern the chosen coordinates. Other ways to sign
the displayed family may exist. A further question is how to spend
a decoded support when different odd magnitudes within it carry very
different energies. Hit counts alone no longer control the sampled
norm in this case.

## Small replay

Run this block with Python 3.10 or newer. It solves for a fraction,
including a case with a forced common zero, checks both graphs at
$h=2$ with the independent last coordinate omitted, and compares the
prefix sums and collision bounds directly. It does not run the packed
arithmetic or the full signing algorithm.

~~~sh
python3 -B - <<'PY'
from itertools import product
from functools import reduce
from operator import xor

def mul(x,y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x & 512:
            x ^= 529
    return z

def power(x,j):
    return reduce(mul,[x]*j,1)
inv = {x: power(x,510) for x in range(1,512)}
assert all(mul(x,v)==1 for x,v in inv.items())

def check(S,n,b,s,force=False):
    E = [j for j in range(b*n+1) if j.bit_count()<=s]
    assert 2*b*n < 256
    rows = []
    for z in range(256,512):
        if (z-256).bit_count()<=2*s:
            r = reduce(xor,(inv[z^x] for x in S),0)
            u = [power(z,j) for j in E]
            rows.append(u+[mul(v,r) for v in u])
    if force:
        # Both unknown polynomials must vanish at the cancelled point 0.
        for i in [0,len(E)]:
            rows.append([int(j==i) for j in range(2*len(E))])
    basis = {}
    for row in rows:
        for i in range(len(row)):
            v = row[i]
            if v:
                if i not in basis:
                    basis[i] = [mul(x,inv[v]) for x in row]
                    break
                row = [x^mul(v,y) for x,y in zip(row,basis[i])]
    sol = [0]*(2*len(E))
    sol[next(i for i in range(len(sol)) if i not in basis)] = 1
    for i in sorted(basis,reverse=True):
        sol[i] = reduce(xor,map(mul,basis[i],sol))
    assert all(not reduce(xor,map(mul,row,sol)) for row in rows)
    def order(x,coeff):
        for i in E:
            if reduce(xor,(mul(c,power(x,j-i))
                           for j,c in zip(E,coeff) if i&j==i),0):
                return i
        return b*n+1
    N,D = sol[:len(E)],sol[len(E):]
    assert any(D)
    assert S=={x for x in range(n) if order(x,N)<order(x,D)}

check(set(),16,2,2)
check({0,1,2,3}^{0,4,8,12},16,2,2,True)
def W(x,y):
    return (-1)**((x&y).bit_count()%2)
for M in [(0,1,3,2),(0,2,3,1)]:
    def f(x):
        y,z = (x>>1)&3,x>>3
        return W(y,M[z] if x&1 else z)
    g = [sum(W(t,x)*f(x) for x in range(32)) for t in range(32)]
    S = {2*u+8*v+int(W(v,u^M.index(u))<0)
         for u,v in product(range(4),repeat=2)}
    assert all(abs(y)==8*int(t in S) for t,y in enumerate(g))
    check(S,32,1,3)
    if M[1]==1:
        check(S,32,2,2)

X = range(4)
for c in product(X,repeat=4):
    for j in (1,2):
        U = [v>=2**(j-1) for v in c]
        V = [v>0 for v in c]
        hits = [sum(U[x]*V[x^v] for x in X) for v in X]
        for v in (1,2,3):
            new = sum(c[x]+c[x^v]>=2**j for x in X if x<(x^v))
            assert new<=sum(t>=2**j for t in c)+hits[v]
        for mask in (0,2,3):
            for p in {x&mask for x in X}:
                def group(A,z):
                    return sum(A[x] for x in X if x&mask==z)
                zset = {x&mask for x in X}
                total = sum(group(U,z)*group(V,z^p) for z in zset)
                assert total-(p==0)*hits[0]==sum(
                    hits[v] for v in X if v and v&mask==p)
print("5 fractions, 2 graphs, 256 count vectors")
PY
~~~
