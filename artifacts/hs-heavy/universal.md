# A stalled walk can read addresses from heavy columns

In the [two-set test](../../docs/hs-pair.md#next-investigation) let
$n=16^d$, $h=2\sqrt n$, $A=[F_R;(FD)_T]$, $B=A/\sqrt{2n}$ and
$\mu=1/\sqrt n$. The rows of each panel before stacking are orthogonal.
Thus $\|B\|_{\rm op}\le1$ and every column has squared norm $\mu$.
Use any prescribed support $S$ of size $N\ge n/\operatorname{polylog}n$.
Ask for a sign on every site of $S$, zero elsewhere, with
$$
                      \|Bz\|\le e\sqrt{\mu N}.                       \tag{1}
$$
Here $0<e\le1$ has polylogarithmic reciprocal. Full support and $e=1$
would suffice for the test. The results below are alternatives to (1).
They require no signing primitive, circuit or hypothesis on the table.

## The alternatives

Fix $0<\delta\le1/4$, $0<\gamma\le1$, and an integer $p\ge1$ with
$1/\delta,1/\gamma,p$ polylogarithmic. For sufficiently large $n$ the
following deterministic algorithms use bounded integer products by the
physical $F,F^\top$. Work outside products uses the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).

* With polylogarithmically many products and $\widetilde O(n)$ other
  work we obtain (1), an address decoder, or a spectral certificate.
  The latter two outputs refer to a reached set $J\subseteq S$ of
  dyadic size $k>\sqrt N$.
* With $\widetilde O(n^{1/4})$ products and $\widetilde O(n^{5/4})$
  other work we obtain (1) or an address decoder on a reached set
  of size $k>n^{1/8}\sqrt N$. This version has **no spectral exception**.

The decoder uses $O(\log n)$ linear forms on the $h$ signs in a column
of $A$. Their signs recover the site's address in $J$ and any prescribed
sign attached to it on at least $(1-\delta)k$ sites. The addresses can
be permuted and the signs set arbitrarily when the request on $J$ starts.
Give the decoder a column or its negative. It recovers the same address
and the attached sign times that orientation. All forms have absolute
margin at least $1/2$ on these sites, and the algorithm supplies their
actual values and the successful sites. In particular the heavy columns
there are pairwise different even up to sign. We bound the norms below.

The spectral certificate gives $E\subset J$ of size at most $\delta k/4$
and $p$ orthonormal vectors in $\operatorname{range} B_J$. For every $y$
in their span,
$$
             \|B_{J\setminus E}^\top y\|^2\le(\gamma/4)\|y\|^2.       \tag{2}
$$
There is an $I$ between $J\setminus E$ and $J$, restoring at most $p$
columns, with at least $p$ eigenvalues of $B_I B_I^\top$ in $(0,\gamma)$.
The vectors witness this implication without finding $I$.

The [clipping procedure for rough words](repair.md) starts with a
signing hypothesis. Here we start with arbitrary public labels. A long
step can fail to emerge simply because the initial vectors collapse.
The extra observation is that **simultaneous collapse gives a decoder
even after allowing a low-rank residual**. We can remove each slow
measured direction from later descents. The final combination must
restore all the omitted conditions. The more expensive version instead
fits the labels directly with a smooth convex objective.

## From one support to the whole word

Set
$$
\begin{aligned}
 r&=64\lceil\log_2(2n)\rceil,&
 t&=\lceil 2^{14}p r/\delta\rceil,&
 \alpha&=\delta/(2^{14}r),\\
 L&=\lceil (64p/\gamma)\ln(2n)\rceil,&
 C&=\lceil\sqrt{16(t+p)L/\delta}\rceil,&
 \rho&=\alpha/(C^2t),\\
 m&=6\log_2 n,&
 \xi&=\rho/(128m),&
 M&=\lceil \xi^{-1}\ln(4n^4)\rceil .
\end{aligned}
$$
These parameters and their reciprocals are bounded by polylogarithms.
Take $T_0=1$ or $n^{1/4}$ respectively. On each requested $J$ it suffices
to find
$$
 \|u\|_\infty\le1,\qquad \|u\|^2\ge\rho k,\qquad
               \|B_Ju\|\le H:=e\sqrt{\mu N}/(4M).                  \tag{3}
$$
The common **absolute** budget $H$ lets us handle smaller sets without
learning their columns.

For $k\le\sqrt{T_0 N}$ split $J$ into groups of at most
$b=\lfloor H^2/(\mu k)\rfloor$ sites. This is at least one for large $n$.
Get the image of each unsigned group by products, and choose a common
sign for that group minimizing the squared norm after addition. The
average of the two choices adds its own squared norm, at most $\mu b$
times its size by the triangle inequality. The total squared norm is at
most $\mu b k\le H^2$. Taking full groups except possibly the last gives
$O(1+M^2 k^2/(e^2 N))$ groups.

For completeness, use the [dyadic walk](../hs-structure/motion-products.md)
on $S$ from zero. Freeze sites with $r_j=1-|x_j|\le n^{-6}$ and put
$\Phi=\sum_{\rm live}\sqrt{r_j}$. Of the $m$ bands
$b/2<r_j\le b$, $b=1,1/2,\ldots,2^{1-m}$, take one contributing most,
and any subset $J$ of the largest dyadic size that fits in it. Try
$x\pm(b/2)u$ on $J$. Both stay in the box. For each moved site the mean
new summand is at most
$$
       \tfrac12(\sqrt{r_j+v}+\sqrt{r_j-v})
       \le\sqrt{r_j}(1-u_j^2/32),\qquad v=b|u_j|/2.
$$
Use the supporting line of $1-|x|$ at the old site and square the first
expression to get the bound. Freezing only decreases the sum. Since
$J$ covers at least half the band by count and its summands vary by at
most $\sqrt2$, choosing the better sign contracts $\Phi$ by at least
the fraction $\xi$. After $M$ steps even one live summand would exceed
the upper bound $n/(4n^4)$. Round to the nearer signs. The measured
norm is at most $MH+\sqrt n\,n^{-6}$ by (3) and $\|B\|\le1$, giving
(1). Any failure of (3) below occurs at $k>\sqrt{T_0 N}$.

## Public labels with redundant bits

For the first algorithm, give the $k$ sites their distinct binary
addresses $a_j$ of length $\log_2 k$, with prescribed signs $s_j$. Use
$t$ distinct binary frequencies $f_\ell$ and put
$$
                 Z_{j\ell}=s_j(-1)^{a_j\cdot f_\ell}.
$$
Thus $Z^\top Z=kI$. We can insist that all $2k$ signed rows of $Z$
have pairwise Hamming distance at least $t/8$.

Indeed start with unit weights on $(v,\sigma)$ for $v\ne0$ and
$\sigma=\pm1$. Choose a fresh frequency minimizing the weight with
$\sigma(-1)^{v\cdot f}=1$ and double those weights. Over all frequencies
each pair is hit half the time. Since $t=o(k)$ the minimum hits at most
$0.55$ of the current weight. At the end the total is at most
$2k(1.55)^t<2^{7t/8}$. This gives the distance by taking the difference
of two addresses and the product of the two signs. Opposite orientations
at one address differ everywhere. A Walsh transform of the difference
of the two weights at each $v$ gives all candidate costs after adding
the common total and dividing by two. Sum and difference butterflies
over the address bits take $O(k\log k)$ operations per choice.

## Deflate only the slow measured directions

Write $G=B_J$. Start with no measured directions and let $P$ project
orthogonally off the measured directions already retained in $\mathbb R^h$.
Process the columns of $Z$ in order. To process $s=Z_{:,\ell}$ start
$u=s$ and use the energy $Q(u)=\|PGu\|^2$. Stop successfully on this
column as soon as $Q(u)\le H^2/t$. Otherwise put
$$
      v=\operatorname{clip}_{[-C,C]}(u-G^\top PGu),\qquad d=u-v .
$$
If $\|d\|^2\le\gamma Q(u)/(4p)$ retain $y=PGu/\sqrt{Q(u)}$ as a new
measured direction. Restart this same column with the new $P$, unless
there are now $p$ directions. In the remaining case use $v$ rounded
within the box to a nearest multiple of $n^{-10}$ as the next $u$.
Keep the set $E$ of every coordinate clipped in any trial, including
restarts and the steps recording directions.

Each run takes at most $L$ updates. To see this, the norm before rounding
does not increase since $I-G^\top P G$ is a positive contraction.
Through $L$ steps $\|u\|\le\sqrt k(1+L n^{-10})\le2\sqrt k$.
Projection on the box gives $\langle G^\top PGu,d\rangle\ge\|d\|^2$,
so $Q(v)\le Q(u)-\|d\|^2$. The rounding costs at most $5n^{-9}$ in
energy. Since $H^2/t$ grows faster than any fixed power of $\log n$,
each continuing update contracts the energy by at least the fraction
$\gamma/(8p)$ for large $n$. After $L$ such updates it would be below
the stopping threshold. Before clipping at most $4k/C^2$ sites can
exceed $C$ in magnitude. Thus
$$
                 |E|\le 4(t+p)Lk/C^2\le\delta k/4.
$$

The retained unit vectors are orthogonal and belong to
$\operatorname{range} G$ by induction. Outside $E$ a recording step
has $G^\top y=d/\sqrt{Q(u)}$. Hence $p$ such steps give (2) by
Cauchy–Schwarz. For the positive eigenvalue conclusion work inside
$\operatorname{range}G$ and let $d_0$ be the rank lost by deleting $E$.
Restore $\min(d_0,p)$ columns each increasing the rank. Their total
Gram perturbation has norm at most $p\mu\le\gamma/4$. If $d_0\le p$
the new Gram is positive definite in this space, and (2) gives $p$
eigenvalues at most $\gamma/2$. If $d_0>p$ the former $d_0$-dimensional
kernel now has Rayleigh quotient at most $\gamma/4$ and only $d_0-p$
zero eigenvalues remain. This is the restoration argument of
[the rough-word walk](repair.md#one-support).

Otherwise every column eventually stops successfully. Let $U$ be the
matrix of terminal vectors and $Y_{:,\ell}$ the sum of $PGu$ over the
updates in the last run of that column, using the projection of that
run. The final projection $P_*$ removes at least the directions removed
in each run. We have
$$
  \|P_* G U\|_F^2\le H^2,\qquad \|Y\|_F^2\le4L^2kt,\qquad
  Z=U+G^\top Y+D_0\quad\text{on }J\setminus E,                      \tag{4}
$$
where the error there has Frobenius norm at most $Ln^{-10}\sqrt{kt}$.
This follows by telescoping the unclipped coordinates.

Determine the positive index of $U^\top U-\alpha k I$ by symmetric
elimination. Diagonal pivots suffice, using the sum of two coordinates
with nonzero cross term when the diagonal vanishes and the form is
nonzero. If the index exceeds $p$, take a unit $c$ on a positive
subspace with $GUc$ perpendicular to every retained direction. There
are fewer than $p$ such conditions. Then $u=Uc/(C\sqrt t)$ satisfies
(3). In particular $GUc=P_* GUc$ so this step has restored all the
conditions.

## What a low index reveals

Otherwise take the orthogonal projector $\Pi$ on a nonpositive
subspace of dimension at least $t-p$ for the same form, using the
elimination and orthonormalization. Thus $\|U\Pi\|_F^2\le\alpha kt$.
Put $Y'=Y\Pi$. By (4), on the sites outside $E$,
$$
 \|Z-G^\top Y'\|_F^2
      \le3pk+3\alpha kt+3L^2n^{-20}kt
      \le\frac{7\delta}{2^{14}r}kt .                               \tag{5}
$$
Indeed the lost term $Z(I-\Pi)$ has squared norm at most $pk$ even
before restriction, by the orthogonality of the public labels.

Discard form indices with squared error outside $E$ above
$\delta k/(16r)$ or with $\|Y'_{:,\ell}\|>16L\sqrt k$. Equations (4)
and (5) discard fewer than $t/32$ in total. Each pair of distinct
signed addresses therefore differs on at least $3t/32$ surviving bits.
Greedily choose a bit separating the largest number of pairs not yet
separated. At most $r$ choices leave none, since each removes at least
the fraction $3/32$ of the remaining pairs, initially fewer than $2k^2$.
For each candidate bit count pairs from the two child sizes in each
group of still identical signatures. This uses only
$k\operatorname{polylog}n$ work in all.

Outside $E$, each selected bit errs by at least $1/2$ on at most
$\delta k/(4r)$ sites. Removing their union leaves more than the
claimed count. Sorting the distinct short signatures of the $2k$
signed addresses gives the dictionary. Its input at a site consists
of the signs of the chosen forms $Y'_{:,\ell}/\sqrt{2n}$ on the raw
column. This proves the decoder statement. In particular for any two
good sites the Hamming distance of their columns, minimized over an
overall sign, is at least
$$
                            2n/(4\cdot16^2 L^2 k).
$$
Some selected form must change by at least one between the two
orientations being compared, so this follows from Cauchy–Schwarz.

**Products.** Every $u$ used in a run is on the stated grid. Compute
$Gu,G^\top Gu$ exactly on the integer numerator, keeping normalizations
outside. To obtain $PGu,G^\top PGu$ subtract the corresponding linear
combinations of already retained $y,G^\top y$. At a recording step this
also supplies the new $G^\top y$ by division. Thus no irrational
projection coefficient is passed to a raw product. Keep the sums for
$G^\top Y$ in the same way. Rounding uses comparisons by binary search
on polynomially bounded grids. All products have polynomial input height,
the small matrices have polylogarithmic sizes, and the claimed costs
include constructing and testing all the labels.

## Removing the spectral alternative with more products

Use the same walk, now with $T_0=n^{1/4}$. On a large $J$ take just
$1+\log_2 k$ labels, the constant and the individual binary characters
of the address, all multiplied by the prescribed site sign. For each
column $s$ minimize
$$
 d(y)=\tfrac{\tau}2\|y\|^2+\sum_j\psi(s_j-(G^\top y)_j),\qquad
 \tau=H^2/(16k),\qquad
 \psi(a)=\begin{cases}a^2/2&|a|\le1,\\ |a|-1/2&|a|\ge1.\end{cases}
$$
Here $0<\tau<1$ and $1/\tau\le\sqrt n\operatorname{polylog}n$.
Its gradient is $\tau y-G\operatorname{clip}_{[-1,1]}(s-G^\top y)$.
The function is $\tau$-strongly convex and its gradient is 2-Lipschitz.
At the minimizer $y_*$ we have $\|y_*\|\le\sqrt{k/\tau}$ by comparison
with zero. Obtain a grid point $y$ within $n^{-8}$ of it. For
$u=\operatorname{clip}_{[-1,1]}(s-G^\top y)$,
$$
                  \|Gu\|\le\sqrt{\tau k}+3n^{-8}\le H .
$$
Thus either (3) holds or at most $4\rho k$ sites have label error
at least $1/2$ before clipping. If the latter happens in every column,
the union of these exceptions has size at most $\delta k$.
The constant bit gives the orientation times the attached sign, and its
products with the other bits give the address. Here the raw forms
$y/\sqrt{2n}$ use $\|y\|\le2\sqrt{k/\tau}$.

### Accuracy and work of the solve

Here are details of the accelerated estimate, using the quadratic
potential as in [the smooth search](../hs-transcripts/soft.md).
In a phase initialize $x=z$ to the starting point and $a_0=0$. With
current weight $a_0$ choose $b>0$ by $2b^2=a_0+b=:a_1$. Set
$$
     w=(a_0x+bz)/a_1,\qquad
     z'=z-bg,\qquad x'=w-g/2=(a_0x+bz')/a_1 ,
$$
where $\|g-\nabla d(w)\|\le\varepsilon=n^{-20}$. Continue with the
new weight and points. For
$V=a_0(d(x)-d(y_*))+\|z-y_*\|^2/2$,
$$
                   V'\le V+b\varepsilon\|z'-y_*\|.
$$
Indeed use the linear lower bounds at $w$ for $d(x),d(y_*)$ and the
upper bound at $w$ with quadratic term $\|x'-w\|^2$ for $d(x')$.
The linear term remaining is $b\langle\nabla d(w),z'-y_*\rangle$.
The quadratic term is $\|z'-z\|^2/2$ and cancels upon adding the
change of squared distance and using $z'=z-bg$.
Consequently $\sqrt{2V'}\le\sqrt{2V}+2b\varepsilon$.

After $l$ iterations $l^2/8\le a_l\le l^2/2$ by taking successive
square-root differences. Strong convexity bounds the new distance
of $x$ from $y_*$ by the starting distance divided by
$\sqrt{\tau a_l}$, plus $2\sqrt{a_l/\tau}\varepsilon$. Take
$l=\lceil16/\sqrt\tau\rceil$, restart at $x$ and repeat $O(\log n)$
times from the initial zero. Each phase contracts the distance by a
factor at most $1/4$ up to $32\varepsilon/\tau$. This suffices for the
stated accuracy after final rounding.

The potential bound and convex combinations keep all iterates
polynomially bounded. To compute gradients round $w$ to denominator
$n^{24}$ by comparisons. Use the transpose on the integer numerator,
then rescale, subtract from $s$, clip and round the resulting vector
to the same grid. Use the forward product on those integer numerators,
and rescale. The error is at most
$(2\sqrt h+\sqrt k)n^{-24}<\varepsilon$.
Only the transpose is needed to form the final exact clipped trial.
The solve therefore takes $O((1+1/\sqrt\tau)\operatorname{polylog}n)$
bounded products with near-linear work per iteration. This and the
smaller-group bound give the second cost claim.

## A boundary and a small check

For raw Walsh, choose the public addresses in order and all attached
signs positive. In the first full-support request both sets of public
labels are Walsh rows. Put all these frequencies into $R$.
Choose a nonzero shift $q$ outside the pairwise differences of those
frequencies, possible since their count is polylogarithmic. Enlarge
$R$ to size $\sqrt n$ taking at most one point per shift pair, and put
$T=R+q$, $D$ the character $q$. Thus $T$ is disjoint from $R$ and $D$
is balanced. The two panels now agree up to row order and $B^\top B$
is the projection onto the rows in $R$. In the first procedure every
trial falls to zero in one step. In the second the exact fitted
residual on a label $s$ is $\tau s/(1+\tau)$, too short at these
parameters even after the stated errors. Both produce decoders on
this request. Yet any row outside $R$ solves (1) at zero cost in
measured norm. Decodability alone is no hardness statement.

The order-64 check below uses the shorter binary code only. It tests
the collapsed projection, the address readout in both orientations
and a zero-energy alternative. The parameters of the asymptotic walk
are not used.

~~~sh
python3 -B - <<'PY'
def w(i,j):
    return 1-2*((i&j).bit_count()&1)
n=64
R=[0,1,2,4,8,16,32,3]
q=63
T=[a^q for a in R]
assert not set(R)&set(T)
A=[[w(i,j) for j in range(n)] for i in R]+[
    [w(i,j)*w(q,j) for j in range(n)] for i in T]
def proj(x):
    y=[sum(a*b for a,b in zip(row,x)) for row in A]
    return [sum(a*b for a,b in zip(col,y)) for col in zip(*A)]
assert all(proj(x)==[2*n*a for a in x] for x in A[:7])
for j in range(n):
    for s in (-1,1):
        b=[s*A[i][j] for i in range(7)]
        addr=sum((b[i+1]!=b[0])<<i for i in range(6))
        assert (addr,b[0])==(j,s)
assert not any(proj([w(5,j) for j in range(n)]))
print(2*n, len(R), len(T))
PY
~~~

The expected output is `128 8 8`. The open step is to use a returned
decoder to change the trials in a way that rules out another collapse
without spending a product per heavy row.

## Changing all the addresses in advance can still fail

Here is a boundary for **lists**, even if the addresses and attached signs
in the different trials are unrelated. Use the two algorithms above and
fix $a$ proposed addressings with their signs, for any polylogarithmic
$a\ge1$. We choose a support size within the stated range and show that
all these first requests can fail simultaneously. The construction uses
the [independent private tables](repair.md#access-and-a-failure-on-the-first-support)
mixed by an outer Walsh.

Choose a dyadic $g$ between $4p(a+1)/\gamma$ and twice this number,
let $k=n/g$, and prescribe $S=\{(0,x):0\le x<k\}$ in the columns
$(b,x)$ with $0\le b<g$. Thus $N=k$ and even the more expensive
algorithm uses its large-set rule. Take a nonzero binary shift $q=g/2$
on the outer labels and $D(b,x)=(-1)^{q\cdot b}$. For each $l=1,\ldots,a$
reserve the private frequencies for both public codes (the redundant
frequencies and the constant and binary characters) in outer row band
$l$. Use fixed ties in the construction of the frequencies, independently
of the assigned addresses and signs. All these reserved physical rows
belong to $R$. Fill $R$ to size $\sqrt n$ with the first frequencies
in band zero. Take $T$ by shifting the outer labels of $R$ by $q$.
These sets are disjoint. The support, sets, diagonal and frequencies
can thus be fixed **before** the list is given.

For addressing $l$, let $a_l(x)$ and $s_l(x)$ denote its permutation
and arbitrary sign. Use
$$
 F[(l,f),(b,x)]=(-1)^{l\cdot b}P_l[f,x],\qquad
 P_l[f,x]=s_l(x)(-1)^{f\cdot a_l(x)}\quad(1\le l\le a).
$$
Use ordinary Walsh in band zero. Give each shifted partner the same
private table as its original band and use Walsh on unused bands.
This is a sign Hadamard by summing first over $b$ between different
bands. The diagonal is balanced and the two heavy panels agree up to
row order.

For $G=B_S$ we have $G^\top G=g^{-1}\sum_{l=0}^a \Pi_l$, where
$\Pi_l$ projects onto the private rows reserved or used in band $l$.
Each code column $s$ in trial $l$ is itself a heavy row restricted
to $S$.

* For the accelerated rule, setting just that row coordinate of $y$
  to $\sqrt{2n}$ gives $G^\top y=s$ and objective $\tau n$. Since
  $\min(1,|u|)^2\le2\psi(u)$, the squared norm of the clipped residual
  at the optimum is at most $2\tau n=o(\rho k)$, using
  $\tau=e^2\mu/(256M^2)$ and polylogarithmic $g$. The numerical allowance
  preserves failure. This produces the decoder for **every** addressing
  in the list.
* The first rule records a slow direction at every nonterminal
  trial, since $\|G\|^2\le(a+1)/g\le\gamma/(4p)$ and clipping cannot
  increase the distance to the current point in the box. With fewer
  than $p$ directions recorded it cannot finish all $t$ labels of
  any one addressing. In that case $U=Z$ in (4), but
  $Z^\top G^\top GZ\succeq(k/g)I$ since $\Pi_l Z=Z$. Removing fewer
  than $p$ directions leaves $\|P_*GZ\|_F^2\ge(t-p)k/g>H^2$.
  Thus this rule returns the spectral certificate. Here the spectrum
  is small already because of the choice of support density.

The same public list gives a cheap solution on these tables. Let $b_0$
be the number of reserved rows in bands $1,\ldots,a$. For each such
label $s$, the sum of $\langle s,w\rangle^2$ over the $k$ ordinary
Walsh rows $w$ is $k^2$. Among the $k-\sqrt n+b_0$ Walsh rows outside
the filler frequencies, choose one minimizing the sum over these
$b_0$ labels. Its measured squared norm on $S$ is at most
$$
        \frac{b_0 k^2}{n(k-\sqrt n+b_0)}=o(e^2\mu k).
$$
The fillers contribute zero. All the candidate scores use
$O((1+b_0)k\log k)$ work by Walsh transforms. The failure concerns
these specified trials. Adaptive use of the actual products and a lower
bound for (1) remain open.

For a small check use $g=16$, $k=256$ and two unrelated addressings.
Keep the shorter binary codes, without the redundant frequencies.
The array $X$ below consists of the distinct physical row indices
in $R$ restricted to the first column band. Thus $G^\top G=X^\top X/n$.
Check the immediate slow-step inequality with $\gamma=p=1$, decode
both addresses, and find the cheapest nonfiller Walsh row.

~~~sh
python3 -B - <<'PY'
n,g=4096,16
k=n//g
def w(i,j):
    return 1-2*((i&j).bit_count()&1)
def label(l,x):
    return (37*x+10)%k if l==1 else (81*x+29)%k
def s(l,x):
    return 1-2*((17*x*x+41*l*x+3*l*l)%103<50)
W=[[w(i,x) for x in range(k)] for i in range(k)]
F=[0]+[1<<i for i in range(8)]
Z=[[s(l,x)*w(f,label(l,x)) for x in range(k)] for l in [1,2] for f in F]
m=64-len(Z)
X=W[:m]+Z
def dot(r,t):
    return sum(a*b for a,b in zip(r,t))
for v in Z:
    y=[dot(row,v) for row in X]
    p=[dot(col,y) for col in zip(*X)]
    assert dot(y,y)>=k*k and 4*dot(p,p)<=n*dot(y,y)
for i,l in enumerate([1,2]):
    C=Z[9*i:9*i+9]
    for x in range(k):
        r=[row[x] for row in C]
        assert (sum((r[b+1]!=r[0])<<b for b in range(8)),r[0])==(label(l,x),s(l,x))
opt=min((sum(dot(v,wrd)**2 for v in Z),f) for f,wrd in enumerate(W) if f>=m)
assert opt[0]<64*k
print(len(Z), m, opt)
PY
~~~

The expected counts are 18 label rows and 46 fillers. Frequency 153
attains the minimum raw sum of squares 1040 on $R$.
