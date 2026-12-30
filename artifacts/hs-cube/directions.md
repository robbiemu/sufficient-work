# Passing row labels through the transform

Suppose many tests have the same intermediate Walsh support. Their
**parity measurements** can name that support without giving its
equations. Multiply in the other direction on those names. One
frequency may see several names, yet each resulting list can be short
even if the support sets have no short descriptions. This gives a way
to use [intermediate responses](midpoint.md) without interpolating a
membership formula for each test.

The direct [two-cube problem](../../docs/hs-structure.md#exact-next-experiment)
also admits a version with arbitrary coefficient magnitudes, mixed
scales, leakage and exceptional rows. We give that version first.
Throughout, $A$ is a raw sign Hadamard of order $n=2^k$,
$H=A/\sqrt n$ and $W$ is normalized Walsh in a known ordering.
One call is multiplication by $A$ or $A^\top$ on polynomially bounded
integers. Count [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
separately. No other scalar reads are needed.

## A cube direction from approximate blocks

Write $C=HW^\top$. Its rows are the Walsh spectra of the normalized
physical rows. Start with short bit strings $d_p$ labeling the rows
of $C$. A common label for many rows is allowed. We give a way to
generate the strings below. Use at most polylogarithmically many bits.
Set $R_g=\{p:d_p=g\}$. Suppose some unknown partition of the
frequencies into $Q_g$ with these labels satisfies
$$
               \sum_{p\notin R_g}|C_{p\xi}|<1/2
                      \qquad(\xi\in Q_g).                         \tag{1}
$$
Allow empty classes. For $m_g=|Q_g|$ and a physical row $p$ put
$$
      B_p=\sum_{g:m_g>0}\sqrt{m_g}
                           \max_{\xi\in Q_g}|C_{p\xi}| .           \tag{2}
$$
If $B_p\le K$ except on at most $e$ unknown rows, with $K\ge1$ and
$K,e$ polylogarithmic, one can find $x$ satisfying
$$
 \|x\|_\infty,\ \|Hx\|_\infty\le1,\qquad
 \|x\|^2\ge
 \frac{n}{4\max\{K^2,\,2(e+1)\ln(4n(1+e))\}} .                   \tag{3}
$$
This costs polylogarithmically many calls and $\widetilde O(n)$
other work, including the following labels when used.

For example, consider an unknown direct sum in $C$ after row and
frequency permutations. The square blocks may have different sizes
$r$. A block with maximum entry at most $M/\sqrt r$ can receive
the same label as other blocks with total size including itself at
most $Lr$. Then (2) is at most $M\sqrt L$ there. Within a block
the rows may have different, overlapping supports. In (1) even
small entries across different labels are possible. Their effect
on the chosen vector is charged in (2).

**Passing a bit.** Let $v=\sqrt n\,W e_j$ and $h=\sqrt n\,H e_j$
at any physical input $j$. These are signs and $Cv=h$,
$C^\top h=v$. For a row bit $d$ form
$$
           v_\xi\big(C^\top(h\odot d)\big)_\xi .
$$
For $\xi\in Q_g$ this differs from the corresponding bit of $g$ by
less than $1/2$. Subtract the constant bit times $v_\xi(C^\top h)_\xi$
and use (1). Rounding recovers that bit everywhere with one call and
one Walsh transform. In particular whole blocks transfer exactly
regardless of their internal signs. One may always try the procedure,
taking arbitrary fixed tie rules on unpromised instances.

**Choosing representatives.** Maintain a list $E$ of measured rows,
initially empty. Choose one frequency $q_g$ in each nonempty $Q_g$
minimizing $\sum_{p\in E}C_{p,q_g}^2$. Then
$$
                  \sum_{p\in E}\sum_g m_g C_{p,q_g}^2\le |E|
$$
by averaging each choice and using unit row norms. Let
$b_g=\lceil\sqrt{m_g}\rceil$ and $z_{q_g}=b_g\sigma_g$ for signs
$\sigma_g$, zero elsewhere. Put $u=W^\top z$. Its squared length
is at least $n$. Every input coordinate is a linear form of norm
at most two on these signs. The measured rows of $Cz$ have coefficient
norms at most $2\sqrt e$ while $|E|\le e$.

Choose the signs by [ordinary Walsh selection](../kh-sprint-2026-12-19/h1/circuit.md)
on the entire frequency domain. Use one bank member with entries
$b_g/\sqrt n$ on the representatives, plus one with entries
$b_g C_{p,q_g}$ there for each $p\in E$. Set all other entries to zero.
The raw Walsh outputs of the first give $u$. The zero-frequency
outputs of the others give the measured forms. Thus their absolute
values are at most $2L_*$ for
$L_*=\sqrt{2(e+1)\ln(4n(1+e))}$.

Measure $nCz$ exactly by the raw Walsh transform and one bounded
product. If $\|Cz\|_\infty\le2\max(K,L_*)$ return
$u/(2\max(K,L_*))$. Otherwise acquire one violating physical row
by a transpose unit call, take its Walsh transform and add it to
$E$. This row is new, and $|(Cz)_p|\le2B_p$ proves $B_p>K$.
At most $e$ repairs are needed. Even without (1), fixing the
inferred partition and running $e+1$ trials yields either (3) or
$e+1$ measured violations of (2) for that partition.

## How to name an unknown support

Here and below a polylogarithmic list of indicator probes $z_l$ on
the frequencies can be fixed in advance. Bit indicators of field
reciprocals as in [the parity decoder](midpoint.md#reading-all-the-support-equations)
are one option. There is no requirement that these sums invert to
affine equations.

For the direct problem query $Yz_l$ with $Y=nC$. For every row $p$
let $b_p$ be the minimum two-adic valuation of its nonzero entries in
$Y$ and let $S_p^*$ consist of the entries of valuation $b_p$. The
vector
$$
             d_p=\left(\sum_{\xi\in S_p^*}z_l(\xi)
                              \bmod 2\right)_l                     \tag{4}
$$
is observable whenever it is nonzero. Indeed the least valuation
among nonzero responses is then $b_p$. Divide all responses by
$2^{b_p}$ and take parity. If the probes see no odd count in the
first layer they may give a spurious name or all zeros. One can
still use the actual strings obtained by this rule in (1) and (2).
If $b_p$ is known use it directly, allowing zero names too.

In particular a signed permutation of the rows, including changing
their signs, presents no difficulty for (4). More generally to allow
a known input sign change in the choice of dictionary, put it into
$A$ for the cube and undo it on the answer. One can interchange $A$
and $A^\top$ and return the measured normalized image to interchange
the two boxes.

## Overlapping arbitrary sets

Consider $1\le m\le n$ bank inputs $u_i$ of norm one, or zero, and
the tests
$$
             f_{ip}(j)=A_{pj}u_i(j),\qquad
             C_i=A\operatorname{diag}(u_i) W^\top .
$$
Thus row $p$ of $C_i$ is the Walsh spectrum of the test. Skip zero
inputs. For a nonzero input require each row to be supported on
$S_{ip}$, with every nonzero magnitude $1/\sqrt{|S_{ip}|}$.
Here $S_{ip}$ denotes the exact support. We impose the following
conditions separately for each input.

1. The strings (4), using $S_{ip}$ in place of $S_p^*$, are nonzero
   and distinguish **different** supports. A shared support gets
   only one name. The probes may depend on $i$.
2. Each frequency is in at most $D$ distinct supports, where $D$ is
   polylogarithmic. Multiplicities of the same support do not count.

These hypotheses give all support memberships and one signed spectrum
per different support in $\widetilde O(m)$ bounded calls and
$\widetilde O(mn)$ other work. No column or row partition is supplied.
Write $S_g$ for the common support of the rows with name $g$.

**Exact conversion of a real input.** Put $R=\sqrt n\,W$ and
temporarily drop $i$. Choose $j_*$ maximizing $|u_j|$. On any one
physical row of support size $r$, inversion gives each
$\sqrt{nr}\, A_{pj} u_j$ as a sum of $r$ signs. Hence the ratios
$u_j/u_{j_*}$ have a common denominator at most $n$ and magnitudes
at most one. Find the least positive common denominator $d$ by
scanning these ratios. Start at one. If multiplying the next ratio
by the current denominator fails integrality, try its successive
multiples up to $n$ until it passes. This maintains the least
common denominator of the processed prefix and increases it by a
factor of at least two at each failure. Exact comparisons and
binary search test integrality, for $\widetilde O(n)$ time in all.
This use of the spectral hypothesis is only for the arithmetic of
the bank. No support size needs to be known.

With $a_j=d u_j/u_{j_*}$ we can now apply
$$
        Y=A\operatorname{diag}(a)R^\top
               =\frac{d\sqrt n}{u_{j_*}}C_i
$$
in either orientation on short integers. Its entries are integers
of magnitude at most $n^2$. In each row the first valuation layer
is the entire support. Thus the probes in (4) supply precisely the
required names. Sort the distinct names and number them from zero.

**Transferring several names.** Choose just the first physical row
$p_g$ of each name $g$. For a fixed frequency $\xi$ the vector
with entries
$$
                   y_g=Y[p_g,\xi]                               \tag{5}
$$
is at most $D$-sparse in the name index. One application of $Y^\top$
to the indicator of the representatives of any subset of names gives
the corresponding subset sum at every frequency. Use the
[residue and bit procedure](actions.md#estimating-an-action-and-learning-from-a-wrong-row).
In detail, split by residues of the name index modulo each of the
first $1+\lceil D^2\log_2(2n)\rceil$ primes. In every bucket read its
sum and the sums on each single bit of the name index. For each
frequency choose a prime with most nonzero bucket sums. Some prime
separates all nonzeros because any pair collides for at most
$\log_2(2n)$ primes. Thus every maximizing prime separates them.
Divide each bit sum by its bucket sum to obtain the bits, taking the
bucket sum itself as the signed entry in (5). This finds exactly the
desired incidences since every member of the group has the same
support. There are at most $Dn$ incidences per input.

**One direction with overlapping supports.** For the direct cube
with one flat bank these lists have an elementary use even when
the supports intersect. Suppose their sizes are in $[r,Kr]$ for
polylogarithmic $K$. Select a frequency, delete every frequency in
any support containing it, and repeat until all are gone. Each
step deletes at most $DKr$ points, and at most one selected point
is on each support. A frequency must belong to some support by
orthogonality. There are at least $n/(DKr)$ selected points.
For Walsh coefficients equal to $\sqrt r$ times signs on those
points, zero elsewhere, the output peak is at most one. Their
squared length $L$ is at most $n$ by orthogonality and at least
$n/(DK)$. Ordinary Walsh selection on their indicator bounds the
input peak by $\sqrt{(L/n)\,2\ln(4n)}$. Divide by the larger of
one and this bound. The two boxes hold with squared length at
least $\min(n/(DK),n/(2\ln(4n)))$. The choice of the vector uses
just the recovered incidences.

In fact for this direction alone the equal magnitudes can be
dropped. Allow any measurable row names with one common support per
name and at most $D$ incident names per frequency. Equation (5)
still gives every support using $Y=nC$ for the flat bank. If the
maximum entry on every support is at most $M/\sqrt r$, the output
bound before scaling becomes $M$. For $M\ge1$ replace $DK$ by
$DKM^2$ in the length bound.

## Sharp signing and scored directions

The same lists admit the sampling and signing arguments of
[the general coset construction](union.md#choosing-a-subspace-from-membership-alone).
For **both** conclusions assume that all nonempty supports lie in
one size range $[r,Kr]$ with $r$ dyadic and $K$ polylogarithmic.
Separating names and bounded incidence alone allow mixed scales.

* For $n/r\ge n^\gamma$ at fixed $\gamma>0$
  obtain one shared sign mask for the original real bank with the
  sharp raw peak $\sqrt{2\ln(4mn)}$ on the normalized tests.
* For a [scored move](midpoint.md#hypothesis-and-results) with
  multiplicative tests $f_{ip}=A[p,:]\odot V_i$ on a given live
  set $J$, take $u_i$ proportional to $V_i 1_J$, retaining
  $\rho_i=\|V_i 1_J\|_2\le1$ as the scale of the actual test.
  Use the hypotheses on these normalized inputs. This covers the
  flat live tests against any output half. For probability weights
  $w_{ip}$ set $G=\sum_{ip}w_{ip}\rho_i^2 f_{ip}'(f_{ip}')^\top$
  where $f'_{ip}=A[p,:]\odot u_i$. At every common scale $r$ and for
  $l=|J|>0$ with $l\max_{j\in J}G_{jj}$ polylogarithmic, find a
  vector $v$ supported on $J$ such that
  $$
     \|v\|_\infty,\ \max_{i,p}\rho_i|(f'_{ip})^\top v|\le1,\qquad
     \|v\|^2\ge l/\mathrm{polylog}(2n),\qquad
     v^\top(G-\operatorname{diag}G)v\le(2\nu/l)\|v\|^2
  $$
  for any inverse-polylogarithmic $0<\nu\le1$. At the intermediate
  scales $n/r\ge n^\gamma$ the diagonal restriction can be omitted
  and all live coordinates have one absolute value
  $\Omega(1/\sqrt{\log(2n)})$.

For each support store the sum of the row idempotents of its
physical tests in the [packed membership calculation](union.md#spending-the-counts).
For one frequency its membership code is the sum of these stored
codes over its incident groups across the inputs. There are only
$\widetilde O(mn)$ summands over the entire frequency list.
The same lists give sizes by ordinary counting. This supplies the
entire membership interface used to choose a subspace with bounded
coset intersections and to sample its fibers. In the first,
all-scale scored argument use the membership codes directly without
taking cosets. The [selected sign recovery](midpoint.md#selecting-and-reading-a-small-part-of-each-support)
uses $Y$ above, with the exact scalar conversion on each input.
There are polylogarithmically many hits per test. The sign assignment
and the signed objective estimates now use precisely the magnitudes
$1/\sqrt{|S_g|}$ times $\rho_i$ for scored tests, or times one for
HS. If necessary round the minimum size down to a power of two,
doubling $K$. All stated consequences retain $\widetilde O(m)$ calls
and $\widetilde O(mn)$ additional work, including the list construction.
This argument makes no assertion that an arbitrary live restriction
or affine change of the tests preserves these spectral hypotheses.

## Two names per frequency and arbitrary graphs

Let $q=2^b\ge4$. All six indices below run over binary $b$-strings,
and $e$ is the first unit bit. Write $h(d)$ for the first bit of $d$.
Choose two maps $F_0,F_1$ on these strings with
$$
       F_0(0)=e,\qquad F_0(e)=F_1(0)=F_1(e)=0 .
$$
At order $n=q^3$ index the rows by $(c,a,d)$ and the physical columns
by $(x,y,z)$. Use the raw signs
$$
  A[(c,a,d),(x,y,z)]=
   (-1)^{(a+x)\cdot(d+y)+z\cdot(c+F_{h(d)}(d+y))}.                \tag{6}
$$
In $HW^\top$ a row with $h=h(d)$ has support
$$
          S_{c,h}=\{(u,v,t): t=c+F_h(u)\}
$$
and entries $q^{-1}(-1)^{(a+v)\cdot u+d\cdot v}$ there. Indeed summing
over $x$ in the raw Walsh transform forces $u=d+y$ and summing over
$z$ forces the stated $t$. Distinct $d$ give zero row product sum by
the sum in $v$, since membership does not depend on $v$. At equal $d$
different $c$ give disjoint supports, and with both equal the sum in
$u$ gives orthogonality for different $a$. Each row has norm one.
This proves the sign Hadamard property. Take the flat bank. Arbitrary
physical row permutations and row signs may be hidden.

**Reading the names.** For each of $w=0,e$ and each bit of $t$, take
its indicator on the slice $v=0$, $u\ne w$, zero elsewhere.
The two resulting $b$-bit strings on $S_{c,h}$ are
$$
                   c+\sum_{u\ne w}F_h(u)\quad(w=0,e).
$$
Their difference is $e$ for $h=0$ and zero for $h=1$.
To rule out a zero name also use the indicator of the slice $v=0$,
$u\ne0$ without a $t$ bit. It has $q-1$ hits on every support.
Equal names therefore coincide exactly with equal supports.

Each frequency belongs to two supports, one per $h$. Thus (5)
has exactly two nonzeros at each frequency. We obtain the direct
cube and, with $n/r=q$, the sharp flat mask.

**What the example separates.** The support $S_{0,0}$ can encode all
values of $F_0$ except the two fixed ones. Even if the first bit of
$F_0(u)$ is required to be $1_{u=0}$ everywhere, there are
$2^{(b-1)(q-2)}$ distinct choices. In this ordering almost all such
sets are outside any fixed bound on the number and degree of the
[pieces in the interpolation hypothesis](union.md#scope).
Indeed an affine space and a polynomial of fixed degree in $3b$ bits
need only $\mathrm{poly}(b)$ description bits. All sets in the example
have the same size and the displayed name probes work for every choice.

The same first-bit requirement excludes the [partitioned rank
condition](growth.md#a-bank-dependent-alternative) with polylogarithmic
parameters on the flat bank. Compare the rows $c=a=0$, $h(d)=0$,
$d\ne0$ to $d=0$. In their bit differences the coefficient on the
first bit of $z$ is $1_{y=d}+1_{y=0}$. Any nonempty binary sum over
distinct such $d$ has distance at least $n/(2q)$ from either constant,
by varying that bit at one selected $y$. On $P$ parts with ideal
dimension at most $r_0$ per part modulo constants, the concatenated
ideal differences span dimension at most $P(r_0+1)$. The flat error
promise with parameter $L$ permits $L\sqrt{|I|}$ flips per part $I$
per row, hence at most $2L\sqrt{Pn}$ per difference. A dependence among
$P(r_0+1)+1$ differences would force a sum within
$O((P(r_0+1)+1)L\sqrt{Pn})=o(n/(2q))$ of zero, a contradiction.
These comparisons concern the stated hypotheses. A special algorithm
using the visible coordinates of (6) is possible too.

**A boundary.** If the indicators in (4) are polynomials in the
bits of $v$ of degree less than $b$ for each fixed $u,t$, every name
is zero. Every such monomial sums to zero over $v$ in binary
arithmetic. Even correct recovery of one common name would merge
the $2q$ supports, leaving (2) equal to $\sqrt q$. Neither parity
nor the norm identity gives a general separating list here.

## Small replay

At $q=4$ take $F_0(u)=e1_{u=0}$ and $F_1=0$. Then $S_{c,0}$ and
$S_{c,1}$ share twelve of their sixteen points. The following check
forms the actual raw table, hides row signs and order, obtains the
eight names and decodes the representative incidences. It also works through the
one-frequency-per-support construction. It does not run the packed
sampler or test its asymptotic cost.

~~~sh
python3 -B - <<'PY'
from itertools import product

def W(a,b):
    return (-1)**((a & b).bit_count() % 2)

def F(h,u):
    return int(h==0 and u==0)

P = list(product(range(4),repeat=3))
L = [P[(13*i+5)%64] for i in range(64)]
A = [[W(i,7)*W(a^x,d^y)*W(z,c^F(d&1,d^y))
      for x,y,z in P] for i,(c,a,d) in enumerate(L)]
assert all(sum(x*y for x,y in zip(a,b))==64*(i==j)
           for i,a in enumerate(A) for j,b in enumerate(A))
R = [[W(u,x)*W(v,y)*W(t,z) for x,y,z in P] for u,v,t in P]
Y = [[sum(x*y for x,y in zip(a,r)) for r in R] for a in A]
probes = [[int(v==0 and u!=w and bool(t&bit)) for u,v,t in P]
          for w in (0,1) for bit in (1,2)]
probes.append([int(v==0 and u!=0) for u,v,t in P])
groups = {}
for i,row in enumerate(Y):
    assert set(map(abs,row))=={0,16}
    scores = [sum(x*y for x,y in zip(row,z)) for z in probes]
    g = tuple((v//16)%2 for v in scores)
    assert any(g)
    groups.setdefault(g,[]).append(i)
assert len(groups)==8 and all(len(I)==8 for I in groups.values())
names = sorted(groups)
found = {g:set() for g in names}
def measure(J):
    return [sum(Y[groups[names[j]][0]][s] for j in J) for s in range(64)]
messages = []
for p in (2,3,5):
    bins = []
    for b in range(p):
        J = range(b,8,p)
        bits = [measure([j for j in J if (j>>k)&1]) for k in range(3)]
        bins.append((measure(J),bits))
    messages.append(bins)
for s in range(64):
    bins = max(messages,key=lambda B:sum(v[s]!=0 for v,bits in B))
    for v,bits in bins:
        if v[s]:
            j = sum((w[s]//v[s])<<k for k,w in enumerate(bits))
            g = names[j]
            assert Y[groups[g][0]][s]==v[s]
            found[g].add(s)
for g,I in groups.items():
    for i in I:
        assert found[g]=={s for s,v in enumerate(Y[i]) if v}
assert all(sum(s in S for S in found.values())==2 for s in range(64))
live = set(range(64))
T = []
while live:
    t = min(live)
    T.append(t)
    for S in found.values():
        if t in S:
            live -= S
assert len(T)==4
z = [1,1,1,-1]
x2 = [sum(a*R[s][j] for a,s in zip(z,T)) for j in range(64)]
assert set(map(abs,x2))=={2}
assert all(abs(sum(a*b for a,b in zip(row,x2)))==16 for row in A)
print("8 names, 128 incidences, 4 frequencies, squared length 64")
PY
~~~

The next question is whether the names can be obtained on arbitrary
intermediate supports, or avoided when many blocks remain indistinct.
The bounded products are still unpaid in the raw model, and
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
remains open. OpenAI Codex developed this construction in the
[cube investigation](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
