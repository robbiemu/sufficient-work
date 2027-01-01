# Adaptive batches with both product orientations

In [one batch](both.md) the selector can learn the action of a
smaller Hadamard on a constant vector. A second batch could then
ask for a product on a vector with distinct entries, distinguishing
the column permutations used there. To iterate the obstruction,
commit instead to the action on an **indicator**. Both the input
and output supports can be chosen so that a still smaller table
remains available after the next batch. Even the replies to new
transpose products can be made to depend on just this action.

## Model and bounds

Let $n=16^d$, $r=\sqrt n$, $R,T$ any two disjoint $r$-sets of rows
and $D$ any balanced sign diagonal. The unknown $F$ is a raw sign
Hadamard of order $n$. In each of $s\ge1$ batches a deterministic
selector can specify

* up to $b$ arbitrary cells to read,
* up to $q$ integer inputs to $F$ and up to $q$ integer inputs to
  $F^\top$, with every coefficient of magnitude at most $n^c$
  for fixed $c\ge0$.

Each batch can depend on all previous replies. Within a batch the
requests are simultaneous. All coordinates of every product are
returned. Other computation is free. The only output required is
a sign vector $z$. Consider the following two tasks.

* The [local test](../../docs/hs-pair.md#next-investigation) asks for
  $$
        \|1_R Fz\|^2+\|1_T FDz\|^2\le 2(1+10^{-5})nr .
  $$
* For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
  take either the two flat inputs $\mathbf1/r,D\mathbf1/r$ or the
  single normalized indicator of the positive half of $D$. A peak
  exceeding $\lambda r$, $\lambda=\sqrt{2\ln(8n)}$, in $Fz$ or $FDz$
  defeats the first bank. The same threshold in $F(1_{D=+}z)$
  suffices for the second, before normalization.

**For fixed $s$**, the budgets $b\le n^{1+\delta}$ and
$q\le n^\delta$ are insufficient for all sufficiently large $n$
when $\delta\ge0$ is strictly below the corresponding entry.

| Task | Mixed reads and products | Products only, $b=0$ |
| --- | ---: | ---: |
| Local | $1/[3(3^s-1)]$ | $1/(6s)$ |
| HS | $1/[2(3^s-1)]$ | $1/(4s)$ |

**For growing $s$**, with $b=n\,\operatorname{polylog}n$ and
$q=\operatorname{polylog}n$ per batch, either task requires
$$
              s\ge\log_3\log n-O(\log\log\log n).
$$
With just the products and $q=\operatorname{polylog}n$ the required
number of batches is $\Omega(\log n/\log\log n)$. These bounds
allow both orientations throughout. See [the transpose
construction](nonadaptive.md) for stronger bounds in its model.

## Quantitative construction

Take powers of two $M_i$ for $1\le i\le s$, with
$$
   M_i\ge\max(64,4q(c+4)\log_2 n).
$$
Put $m_i=M_i-1$, $u_i=\log_2 M_i$, and take $B_i$ the least
power of two at least $8192 M_i u_i^2$. Define
$$
 \begin{aligned}
  P_i&=\prod_{j\le i}B_j,\qquad N_i=n/P_i^2,\qquad P_0=1,\quad N_0=n,\\
  A&=P_s,\qquad K=N_s,\qquad \eta_i=\prod_{j>i}m_j/B_j .
 \end{aligned}
$$
Assume
$$
      64\cdot17^s A^2\le r,\qquad
      m_i\eta_i\ge512 b/N_{i-1}\quad(1\le i\le s).                 \tag{1}
$$
All $N_i$ are then integer powers of two with $K\ge4$. We will
force local energy at least $AK^2/2=n^2/(2A^3)$ and a raw peak
at least $K/2$ on each bank. In particular, it suffices for failure
to have $A^3\le r/8$ for the local test or $A^2\le r/(4\lambda)$
for HS.

### Signed groups from two pools

At step $i$ abbreviate $M=M_i$, $m=M-1$, $B=B_i$ and $u=u_i$.
Each site carries a label of at most $q$ integers of absolute value
at most $n^{c+1}$. For $1\le d'\le h$, suppose we have disjoint pools
of sizes at least
$$
                   64 M^2 d',\qquad 64 M^2 d'+8 B h .
$$
We can form $h$ disjoint signed groups of length $B$.

* Each of the first $d'$ groups uses $m$ first-pool sites whose
  signs sum to one. All these groups have the same signed label
  total over the full group.
* The other groups have signed label total zero. All sites outside
  the specified $m$ in each of the first $d'$ groups are drawn
  from the second pool.

Here are the details of the [one-batch argument](both.md) with
these sizes. For a prime power $p\ge M/2$ with $6p\le n$, any
$6p$ sites have a signed zero relation using $p$ sites of each sign.
Indeed color the $(2p-1)$-subsets by their totals. There are at most
$(4pn^{c+1}+1)^q<2^p$ colors. Within a color having no pair meeting
in $p-1$ places, the matrix $\binom{|X\cap Y|}{p-1}$ is the identity
in the characteristic of $p$, by $(1+t)^p=1+t^p$. It factors
through the $(p-1)$-subsets, so this color contains at most
$\binom{6p}{p-1}$ members. The product formula gives
$\binom{6p}{2p-1}/\binom{6p}{p-1}\ge 2^p$. Subtract the totals
of a pair meeting in $p-1$ places.

In each pool sample independently at rate $\rho=1/(4Md')$.
Fewer than $3M$ sampled sites can be on no relation of length $M$
in the sample, by the preceding argument with $p=M/2$. Taking
expectations shows that fewer than $6M/\rho=24 M^2d'$ sites have
conditional probability below $1/2$ of lying on such a relation
given inclusion. Choose one other site as an anchor. Conditioned
on its inclusion, the probability of meeting any other site from
fewer than $d'$ previous relations through it is at most
$\rho Md'=1/4$. Thus we can choose $d'$ relations through this
anchor disjoint off it. Orient each with a minus at the anchor and
delete it. The remaining $m$ signs sum to one and their signed
label sum is the anchor label. Pair the lists from the two pools,
reversing the second list, to get $d'$ groups with the same total.

To pad $2M-2$ to $B$ by zero relations, use lengths $2p$ for
primes $M\le p\le128Mu$, then lengths $M$. Indeed there are at
least $16M$ primes up to $128Mu$. With $t=64Mu$, we have
$\binom{2t}{t}\ge2^t$ and each prime contributes a factor at most
$2t$, by summing $\lfloor2t/p^j\rfloor-2\lfloor t/p^j\rfloor$
over positive $j$. Also $\log_2(2t)\le4u$. After discarding primes
below $M$, the others therefore occupy at least $M/(18u)$ distinct
unit residues modulo $M/2$, each occurring at most $256u+1$ times.
Let $C$ consist of these residues and zero. For any nonempty set
$U$ in this cyclic group,
$$
                   |U+C|\ge\min(M/2,|U|+|C|-1).
$$
Induct on $|C|$ for sets of zero and units. Unless $U$ is full or
$C=\{0\}$, some $v\in U$ has $v+C$ not contained in $U$ since a
unit generates the group. Replace $U,C$ by $U\cup(v+C), C\cap(U-v)$.
The sum of sizes stays fixed, the sumset can only shrink, and the
second set is smaller and still contains zero. This proves the
inequality. At most $16u$ additions of $C$ starting at zero give
the whole group. Choose primes summing to one modulo $M/2$ in at
most this many terms. Their doubled lengths sum to two modulo $M$
and at most $4096 M u^2$, as needed. In the second pool there is
room for every fresh relation, including those of length $B$ for
the remaining $h-d'$ groups. Fewer than $Bh+2$ sites are used or
reserved before each choice, and $6p\le3B$ throughout.

### Prescribing the visible action

For each $1\le i\le s$ prescribe subsets $X_i$ of the $N_i$ columns
and $Y_i$ of the $N_i$ rows with sizes
$$
       y_i=|Y_i|=\prod_{j>i}m_j B_j,\qquad
       x_i=|X_i|=K y_i=\eta_i N_i,\qquad
       a_i=K\prod_{j>i} B_j .
$$
Use $Y_s=\{0\}$. At the end of batch $i$, keep available **every**
raw sign Hadamard $G_i$ of order $N_i$ with
$$
                 G_i 1_{X_i}=a_i 1_{Y_i}.                            \tag{2}
$$
This also commits to $G_i^\top 1_{Y_i}=(N_i/a_i)1_{X_i}$.
At $i=s$ we may take any column permutation of Walsh, since
$X_s$ is all $K$ sites.

Here is the algebra for passing from $G_{i-1}$ to $G_i$ when
$i\ge2$. Index the old rows by $(g,l,y)$ and columns by $(e,f,j)$,
each with ranges of sizes $B,B,N_i$. Use the binary group of
order $B$, writing addition for XOR and $W[g,e]=(-1)^{g\cdot e}$
for its raw Walsh matrix. Form
$$
 H[(g,l,y),(e,f,j)]=
   \alpha_{g,l,y}\beta_{e,f,j}\,W[g,e] W[l,f]\,H_{g,f}[y,j],          \tag{3}
$$
with row and column signs and with each $H_{g,f}$ satisfying (2)
at level $i$. Take $H_{0,0}=G_i$ and fix all other children. The
table is sign Hadamard by summing first over $e$ for distinct $g$,
then over $j$ for distinct $y$ at fixed $g$, then over $f$ for
distinct $l$ at fixed $g,y$.

Choose any $m$ binary addresses forming a set $L$ and signs
$\sigma_v$ there summing to one. Extend $\sigma$ by zero and put
$$
                Z_{ef}=\sigma_{e+f}(-1)^{(e+f)\cdot f}.
$$
Each row and column has $m$ nonzeros. The matrix $WZ$ is symmetric,
since
$$
     (WZ)_{gf}=(-1)^{g\cdot f}\sum_{v\in L}\sigma_v(-1)^{(g+f)\cdot v}.
$$
Require the old coordinate assignments and signs to satisfy
$$
 \begin{aligned}
  \beta_{e,f,j}1_{X_{i-1}}(e,f,j)&=Z_{ef}1_{X_i}(j),\\
  \alpha_{g,l,y}1_{Y_{i-1}}(g,l,y)&=Z_{lg}1_{Y_i}(y).
 \end{aligned}                                                       \tag{4}
$$
The support sizes agree because both old sizes are $mB$ times
the corresponding new sizes. At row $(g,l,y)$, multiplying (3)
by $1_{X_{i-1}}$ gives
$$
    \alpha_{g,l,y} a_i 1_{Y_i}(y)\sum_f W[l,f](WZ)_{gf}
      =\alpha_{g,l,y} a_i 1_{Y_i}(y) B Z_{lg}
      =a_{i-1}1_{Y_{i-1}}(g,l,y).
$$
Thus $H$ qualifies as $G_{i-1}$. This proves existence of the
families in (2) by backwards induction.

Crucially, at $f=0$ and $j\in X_i$ we need exactly $m$ old sites
in $X_{i-1}$ with signs summing to one. They can be put in the
order of the nonzero signs of $Z_{e0}=\sigma_e$. For $j\notin X_i$
all sites must be outside $X_{i-1}$. The same rule for $g=0$
applies to the row groups over $l$, with $Y$ in place of $X$.
All signs off the old supports are free. Once these groups have
been laid out, (4) can be completed by matching remaining support
counts. These are precisely the freedoms needed for the two-pool
construction on **both** axes.

### Where the replies come from

At level $i$ the only entries of $F$ still varying lie in a
rectangle. Its rows are in disjoint groups $I_y$ of size $P_i$
and columns in disjoint groups $J_j$ of size $P_i$, indexed by
$0\le y,j<N_i$. In the rectangle
$$
       F[u,v]=\gamma_u \theta_v G_i[y,j]\qquad
                          (u\in I_y,\ v\in J_j),                     \tag{5}
$$
with known signs. Initially $G_0=F$ has no constraint, the groups
are singletons, and the signs are positive. Using (3) inside (5)
retains this form by merging the groups for $g=0$ over $l$ and
$f=0$ over $e$, multiplying the old signs by $\alpha,\beta$.
The factors $W[0,e]$ and $W[l,0]$ are both one.

In batch $i$, the requests induce at most $b$ observed cells in
the old $G_{i-1}$. A column in it has the label consisting of
$\sum_{v\in J}\theta_v w_v$ for its old group $J$ over each new
forward input $w$. Use $\sum_{u\in I}\gamma_u w_u$ on the old
row groups $I$ for transpose inputs. Each coordinate is an integer
of magnitude at most $n^{c+1}$.

It suffices to keep the $g=f=0$ rectangle clear of the observed
cells and have

* signed column-label sums over $e$ at $f=0$ equal to one common
  vector times $1_{X_i}(j)$,
* signed row-label sums over $l$ at $g=0$ equal to one common
  vector times $1_{Y_i}(y)$, possibly identically zero.

Indeed the only products of $G_i$ needed are then known from (2)
and its transpose consequence. Off that rectangle everything is
fixed. This settles every coordinate of the replies. We could
even reveal the new layout and all fixed entries after the batch.
The following choices are made after the requests and before the
answers in each batch. No choices of later layouts are needed yet.

### Keeping enough rows for extraction

Fix sets $S_i=Y_i\cup U_i$ of rows at each level, with $U_i$
disjoint from $Y_i$, and let $d_i=|S_i|$. Start with $U_s=\{1\}$,
$d_s=2$ and prescribe backwards for $i=s,\ldots,2$
$$
                       |U_{i-1}|=16 B_i^2 d_i .
$$
These sizes fit because
$$
 d_{i-1}\le17 B_i^2 d_i,\qquad
 d_i\le 2\cdot17^{s-i}(A/P_i)^2\le N_i/8
$$
by (1). For each $y\in S_i$, its group over $l$ at $g=0$ will be
entirely in $S_{i-1}$ if $i\ge2$. At the first level use prescribed
halves of the group in $R$ and $T$.

**First batch.** Take $B=B_1$. In (3) at the top there is no (4)
to satisfy. Fix a nonzero frequency $f_*$. For each $y\in S_1$,
use $B/2$ rows from $R$ where $W[l,f_*]=1$ and $B/2$ from $T$
where it is $-1$. Choose each half by a fresh zero relation on its
transpose labels with $p=B/4$, using signs $\alpha$. Restrict to
the at least half of each pool with at most $2b/r$ observed cells
per row. There is room, since (1) gives
$$
                  B d_1\le 2\cdot17^{s-1}A^2/B\le r/(32B).
$$
All these rows together touch at most $2bB d_1/r\le n/32$ columns
by observations, using $b\le n B/512$ from (1).

Avoid those columns and all columns with more than $16b/n$
observations. At least $n/4$ sites remain of each sign of $D$.
Use the two-pool construction with positive sites first, negative
second, $d'=x_1$ and $h=N_1$. The pool conditions follow from
$n=B^2 N_1$ and the size of $B$. Put the groups at $f=0$, using
their signs $\beta$, with the first $x_1$ groups assigned to
$X_1$. Use only positive sites at $f=f_*$, possible since each
band has size $n/B$. Complete the rest arbitrarily.

The $f=0$ columns have observations on at most $16b/B\le n/32$
rows. Keep the protected rows already chosen and complete the
$g=0$ groups by fresh disjoint relations of length $B$ on rows
avoiding these observations. Only $n/B$ rows are required altogether,
leaving at least $3B$ available before each choice. Take the
relation signs as $\alpha$ and complete the rest arbitrarily.
Use (3) with all children fixed except $G_1$. Thus the first
replies are settled, with zero signed transpose totals.

**Every subsequent batch.** Write $N=N_{i-1}$, $x=x_{i-1}$,
$y_0=y_{i-1}$ and $v=|U_{i-1}|$. First form the protected groups
at $g=0$ using the two-pool construction on the transpose labels
with $d'=y_i$ and $h=d_i$. Take as pools

* the rows of $Y_{i-1}$ with at most $2b/y_0$ observations,
* the rows of $U_{i-1}$ with at most $2b/v$ observations.

At least half of each is eligible. The size requirements follow from
$y_0=mB y_i$, $v=16 B^2 d_i$. Use the first $y_i$ groups for $Y_i$
and the remaining groups for $U_i$, ordered and signed as in (4).
Exactly $m y_i$ rows from the first pool and at most $B d_i$
from the second have been used. They touch at most
$$
          \frac{2b m y_i}{y_0}+\frac{2b B d_i}{v}
                 \le\frac{3b}{B}\le x/32
$$
columns by observations, since $Bx=m\eta_i N$ and (1) holds.

Avoid these columns and the at most $x/16$ columns with more than
$16b/x$ observations. This leaves at least $x/2$ eligible sites
in $X_{i-1}$ and at least $N/2$ outside it, since $x/N\le m/B$.
Form the $f=0$ groups from these two pools in that order, using
$d'=x_i$ and $h=N_i$. Again the sizes suffice as $x=mB x_i$ and
$N=B^2 N_i$. Assign the first $x_i$ to $X_i$, with the ordering
and signs required by (4). The chosen $N/B$ columns together see
observations on at most
$$
                   \frac{16bN}{Bx}=\frac{16b}{m\eta_i}
                         \le N/32
$$
rows. Keep all protected groups and complete the $g=0$ groups
by disjoint zero relations of length $B$ avoiding these rows
and $Y_{i-1}$. There are at least $3B$ sites left at every
choice since $y_0\le x\le Nm/B$ and the groups use only $N/B$
rows in total. Complete (4) elsewhere and apply (3). This gives
the required replies and proves the induction.

### Extracting physical responses

Fix the returned sign word $z$. At the first layer set
$$
 t_1(j)=\sum_{e:\,D_{(e,0,j)}=+1}\beta_{e,0,j} z_{(e,0,j)}
$$
using the top-level physical indexing. The entries are odd on
$X_1$ and zero elsewhere. For $y\in S_1$ use $Fz$ at the rows
$(0,l,y)$ in $R$ and $FDz$ at those in $T$. Multiply by $\alpha$
and average over $l$. On positive sites the average of $W[l,f]$
leaves only $f=0$. On negative sites it leaves only $f=f_*$
because the additional factor is $W[l,f_*]$, and that whole band
is positive. Thus the result is exactly $(G_1 t_1)_y$. The same
identity follows for $F(1_{D=+}z)$ by taking just that response
on every row.

At each subsequent level use the indexing and signs of that step
to set
$$
                t_i(j)=\sum_e\beta_{e,0,j}t_{i-1}(e,0,j).
$$
By (4), every $j\in X_i$ gets exactly $m_i$ odd contributions
and all other contributions vanish. Thus $t_i$ is odd on $X_i$
and zero elsewhere. For $y\in S_i$ multiply the old responses
$(G_{i-1}t_{i-1})_{(0,l,y)}$ by $\alpha_{0,l,y}$ and average over
$l$. All are available by the reservation in $S_{i-1}$. Equation
(3) gives exactly $(G_i t_i)_y$, killing all $f\ne0$ terms.

In particular both terminal responses at $0,1$ are signed averages
over disjoint groups of $A$ physical responses apiece. The vector
$t_s$ is odd everywhere. Choose the column permutation of terminal
Walsh to place the plus signs of row one at the $K/2$ largest
entries of $t_s$. Write $V=(G_s t_s)_0$, $C=(G_s t_s)_1$. If at
least half the entries are positive then $V+C\ge K$, and otherwise
$C-V\ge K$. Hence
$$
         V^2+C^2\ge K^2/2,\qquad \max(|V|,|C|)\ge K/2 .
$$
This includes the case of equal signed subtotals, when the fixed
row alone has magnitude at least $K$. No fixed part outside the
rectangle can cancel these averages. Cauchy–Schwarz gives local
energy at least $A(V^2+C^2)$, and the largest physical magnitude
for each bank is at least $\max(|V|,|C|)$. All previous replies
are unchanged by the permutation, proving the claim.

## Substituting the budgets

For fixed $s$ choose $\delta'$ strictly between $\delta$ and the
indicated exponent. Take $M_i$ to be the least power of two at
least $n^{\beta_i}$, with $\beta_i=3^{i-1}\delta'$ in the mixed
case and $\beta_i=\delta'$ for products alone. Then
$B_i=n^{\beta_i+o(1)}$ and $\eta_i=n^{-o(1)}$. For the mixed case,
$$
              \beta_i=\delta'+2\sum_{j<i}\beta_j ,
$$
so $m_i\eta_i\ge512 b/N_{i-1}$ for all large orders. The exponent
of $A$ is $\delta'(3^s-1)/2+o(1)$ or $s\delta'+o(1)$ respectively.
It is strictly below $1/6$ locally and $1/4$ for HS, giving (1)
and the failure inequalities.

For the growing mixed case let $b\le n(\ln n)^t$,
$q\le(\ln n)^t$ with fixed $t\ge0$. Take
$$
 s=\left\lfloor\log_3\ln n-3\log_3\ln\ln n\right\rfloor,\qquad
 M_i\text{ the least dyadic integer at least }
                 (\ln n)^{C_0(s+1)} P_{i-1}^2
$$
with $C_0=t+10$. We have $\ln P_s=O(3^s(s+1)\ln\ln n)=o(\ln n)$.
Indeed while $M_i\le n$, the recurrence is
$\ln P_i\le 3\ln P_{i-1}+O((s+1)\ln\ln n)$. The resulting bound
also precludes a first $M_i>n$ by the rule defining $M_i$.
Since $B_j/m_j\le(\ln n)^3$ eventually for all $j$, we have
$\eta_i\ge(\ln n)^{-3s}$, giving (1) and both failures. For
products alone take all $M_i$ the least powers of two at least
$(\ln n)^{C_0}$ and take $s$ the floor of
$\ln n/(12(C_0+3)\ln\ln n)$. Then $A\le n^{1/12}$ eventually
and $17^s=n^{o(1)}$, again sufficient.

The loss to scattered reads enters through $b/N_{i-1}$ in (1).
Even granting the whole layout after each batch, the next table
has to retain a rectangle avoiding probes in its own coordinates.
This argument leaves open fully adaptive near-linear algorithms.
In particular, once the final layout and the fixed entries are
known, one extra forward product can read the action of the last
Walsh permutation on distinct integers. Place a signed copy of
$j$ at one representative of each final column group, subtract
the fixed part and invert Walsh. This is possible for inputs
bounded by $n$.

## A small check of the second step

Take $B=4$, $m=3$, $K=4$, and
$\sigma=(1,1,-1,0)$. Here
$$
 Z=\begin{pmatrix}
  1&-1& 1&0\\
  1& 1& 0&1\\
 -1& 0& 1&-1\\
  0&-1& 1&1
 \end{pmatrix}
$$
with the signs given by the modulation in (4). The old input has
48 supported sites and the old output has 12. The $f=0$ group at
each $j$ has three supported sites. After multiplying by $\beta$,
if two of these signed values are $+1$ and one is $-1$ at every
$j$, we obtain terminal scores $(4,0)$. The fixed row again
matters. Omitting the modulation would give a matrix constant on
$e+f$, with $WZW$ diagonal. It could not have the required action
on these supports.

The check supplies the labels directly, outside the asymptotic
bounds. It runs over all 24 final permutations and all 256 possible
terminal words from three signs per group. The second pair of
product requests can distinguish an earlier allowed column swap,
while all final permutations preserve both replies.

~~~sh
python3 -B - <<'PY'
from itertools import permutations, product
I=range(4)
L=list(product(I,I,I))
def w(i,j):
    return 1-2*((i&j).bit_count()%2)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def mv(H,x):
    return [dot(row,x) for row in H]
Z=[[ [1,1,-1,0][e^f]*w(e^f,f) for f in I] for e in I]
print(Z)
b=[Z[e][f] or -1 for e,f,j in L]
a=[Z[l][g] or -1 for g,l,y in L]
X=[abs(Z[e][f]) for e,f,j in L]
Y=[abs(Z[l][g])*(y==0) for g,l,y in L]
assert (sum(X),sum(Y))==(48,12)
def table(p):
    return [[s*t*w(g,e)*w(l,f)*w(y,p[j] if g==f==0 else j)
             for (e,f,j),t in zip(L,b)] for (g,l,y),s in zip(L,a)]
def check_action(H):
    assert mv(H,X)==[16*t for t in Y]
    assert mv(zip(*H),Y)==[4*t for t in X]
def queries(H):
    return mv(H,x),mv(zip(*H),y)
x=[(11*j+2*e+f)%13 for e,f,j in L]
y=[(7*k+g+l)%11 for g,l,k in L]
for j in I:
    cols=[L.index((e,0,j)) for e in I]
    rows=[L.index((0,l,j)) for l in I]
    x[cols[0]]+=b[cols[0]]*(2-sum(b[i]*x[i] for i in cols))
    y[rows[0]]+=a[rows[0]]*((j==0)-sum(a[i]*y[i] for i in rows))
T={p:table(p) for p in permutations(I)}
H=T[tuple(I)]
ans=queries(H)
for A in T.values():
    check_action(A)
    assert queries(A)==ans
    assert all(dot(v,r)==0 for i,v in enumerate(A) for r in A[:i])
E=[row[:] for row in H]
for row in E:
    row[4],row[5]=row[5],row[4]
check_action(E)
assert queries(E)!=ans
def scores(t):
    h=[s*w(j,e) for (e,f,j),s in zip(L,X)]
    for j in I:
        for e in range(3):
            i=L.index((e,0,j))
            h[i]=b[i]*(1 if 2*e<3+t[j] else -1)
    order=sorted(I,key=lambda j:-t[j])
    p=[0]*4
    for i,j in enumerate(order):
        p[j]=2*(i%2)+i//2
    u=mv(T[tuple(p)],h)
    V,C=[dot(t,[w(y,k) for k in p]) for y in (0,1)]
    for k,v in enumerate((V,C)):
        assert sum(s*z for (g,l,y),s,z in zip(L,a,u) if g==0 and y==k)==4*v
    assert V*V+C*C>=8 and max(abs(V),abs(C))>=2
    return V,C
for t in product((-3,-1,1,3),repeat=4):
    scores(t)
print(scores([1]*4),scores([1,-1,1,-1]))
PY
~~~

The last line should be $(4,0)$ and $(0,4)$.
