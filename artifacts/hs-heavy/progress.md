# Two trials from each unused row

In the [two-set test](../../docs/hs-pair.md#next-investigation) let
$n=16^d$, $r=\sqrt n$, $F$ any raw sign Hadamard, $D$ a balanced sign
diagonal, and $R,T$ disjoint sets of $r$ rows each. Write
$$
 U=F_R/\sqrt n,\qquad V=F_T/\sqrt n,\qquad G=[U;VD].
$$
The rows of $U,V$ taken together are orthonormal. Use Frobenius inner
products on matrices. For $1\le t\le r$, let the columns of $S$ be any
$t$ distinct raw rows of $F$ outside $R\cup T$, transposed. Thus
$US=VS=0$ and $S^\top S=nI$. Try both $S$ and $DS$.

This is one way to use the unscored rows in place of the public labels in
[the motion test](universal.md). It gives a checkable alternative to a
bounded step even with variable coordinate limits. There is a sharp
obstruction to continuing the paired argument by simply tapering or
dropping sites. The obstruction already occurs with a perfectly
conditioned full Gram. It concerns correlation with the chosen trials.
It is not a lower bound for finding a word.

## How much can the discarded coordinates hide?

Take $0\le M\le I$ diagonal. Write $E=I-M^2$ and $m=\operatorname{tr}E$.
For a live-set indicator, $m$ counts the deleted sites. Consider fits
$$
 W=M(S-A-DB),\qquad Z=M(S-C-DL)
$$
with $A,L$ in the row space of $U$ and $B,C$ in the row space of $V$,
column by column. The second fit is to $DS$ after undoing $D$. Assume
each of $A,B,C,L$ has operator norm at most $K\sqrt n$, $K\ge1$.
If
$$
 m\le n/(256K^2),\qquad
 \|W\|_F^2+\|Z\|_F^2\le tn/(16K^2),                                  \tag{1}
$$
then
$$
 \Delta:=\langle EA,C\rangle-\langle EB,L\rangle\ge tn/3,\qquad
 \|UEV^\top\|_*\ge t/(6K^2),\qquad m\ge tn/(6rK^2).                  \tag{2}
$$
Here $\|\cdot\|_*$ is the sum of singular values. In particular, at
fixed $K$ one must lose order $t\sqrt n$ coordinates for *all* of these
bounded linear fits to work. The loss can include coordinates on which
a fitting algorithm clipped its predictions.

For the proof expand $\langle M(S-A),M(S-C)\rangle$ two ways. The two
cross terms on the discarded sites have **opposite signs**. Precisely,
$$
 t(n-m)=-\langle ES,A+C\rangle+\Delta
       +\langle W,DML\rangle+\langle DMB,Z\rangle+\langle W,Z\rangle.
$$
Indeed $\langle A,C\rangle=\langle B,L\rangle=0$ and $S$ is orthogonal
to both row spaces. Also $\|E^{1/2}S\|_F^2=tm$ by flatness. The first
term costs at most $2Kt\sqrt{mn}\le tn/8$. By Cauchy–Schwarz the next
two terms after $\Delta$ together cost at most $\sqrt2\,tn/4$, and the
last at most $tn/32$. This gives the first bound of (2).

For the second bound write $A=U^\top A_0$, $C=V^\top C_0$.
The coefficient matrices have the same operator norms as the originals.
Each rank-one term in a singular value decomposition of $UEV^\top$
contributes at most $K^2 n$ times its singular value to
$\operatorname{tr}(A_0^\top UEV^\top C_0)$. The same applies to
$\langle EB,L\rangle$. Finally $UEV^\top$ is a sum over sites of
rank-one terms of nuclear norm $E_{jj}r/n$, giving the third bound.
The same proof with Frobenius norms on $A_0,C_0$ also gives
$\|UEV^\top\|_{\rm op}\ge1/(6K^2)$.

## Getting the fits or a bounded movement

For sufficiently large $n$, let $0<\gamma\le1$ have polylogarithmic
reciprocal and $n^{-2}\le H\le\sqrt n$. Use
$$
 N=\lceil 2048\ln(2n)/\gamma\rceil,\qquad K=2N,\qquad P=1024N^2.
$$
Start with coordinate caps $0\le M_0\le I$ diagonal and deficit
$m_0=\operatorname{tr}(I-M_0^2)\le n/(4096K^2)$. One deterministic
procedure returns one of the following.

* A movement $u$ with $|u_j|\le (M_0)_{jj}$,
  $\|u\|\ge\sqrt n/(16KP\sqrt t)$ and $\|Gu\|\le H$.
* A diagonal $M$ obtained by zeroing some caps, and a unit measured
  vector $y\in\operatorname{range}(GM_0)$ with
  $\|MG^\top y\|^2\le\gamma/4$.
* Such a reduced diagonal $M$ and the four matrices certifying
  (1)–(2). In particular the signed overlap $\Delta$ is observable.

In both alternatives with a reduced diagonal,
$$
               m\le 4m_0/3+8Nn/P^2\le n/(256K^2).                  \tag{3}
$$
The second alternative can include loss of rank on deleting sites.
No count of small *positive* eigenvalues there is asserted.
The procedure uses $O(tN)$ bounded integer products through the original
table in both orientations and $\widetilde O(nt)$ additional charged work,
including the $nt$ raw entries of $S$. For polylogarithmic $t$ this gives
a long step at the desired price whenever the two certificates are
excluded. For example it suffices that at every such reduction the
second alternative is impossible and $\|U(I-M^2)V^\top\|_{\rm op}<
1/(6K^2)$. Neither property is automatic.

Run the following descent separately from $X=M_0S$ and $X=M_0DS$.
Constrain **each row of $X$** to its Euclidean ball of radius $P\sqrt t$.
Projection onto these balls multiplies the whole row by the same factor.
This keeps an operator bound on *all* linear combinations of trials,
needed for the factor $t$ in (2).

At an iteration round $M_0X$ entrywise to the nearest multiple of
$n^{-20}$, breaking ties toward zero, giving $J$. Compute $Y=GJ$.
If $\|Y\|_F\le H/2$ the run has
succeeded. Otherwise put
$$
   g=M_0G^\top Y/2,\qquad X'=\operatorname{proj}(X-g),\qquad B_0=X-X'.
$$
Record all sites clipped in this projection, across both runs. If
$\|B_0\|_F^2\le(\gamma/16)\|Y\|_F^2$, choose a nonzero column of $Y$
satisfying this same comparison with the corresponding column of $B_0$
and divide it by its norm to form $y$. Such a column exists by summing.
The image lies in $\operatorname{range}(GM_0)$ since rounding preserves
zeros. Off the recorded sites, $B_0=g$. Set $M$ to $M_0$ with all
recorded sites and sites where $(M_0)_{jj}<1/2$ zeroed. This gives the
second alternative. Otherwise continue at $X'$.

Here are the descent and access details. The rounding error in Frobenius
norm is at most $\eta=n^{-19}$, and $\|G\|_{\rm op}\le\sqrt2$.
For $Q(X)=\|GM_0X\|_F^2/2$ one has $\|g-\nabla Q(X)/2\|_F\le\eta$
and $I-M_0G^\top GM_0/2$ is a positive contraction. Thus before or
after each projection, through $N$ updates, the operator norm is at most
$\sqrt n+N\eta\le2\sqrt n$. Projection gives
$\langle g,B_0\rangle\ge\|B_0\|_F^2$. Expanding the quadratic yields
$$
               Q(X')\le Q(X)-\tfrac12\|B_0\|_F^2+2\eta^2 .
$$
On a continuing step $\|Y\|_F^2\ge Q(X)/2$ for large $n$, since
$\|Y-GM_0X\|_F\le\sqrt2\eta$ and $\|Y\|_F>H/2$. The step therefore
contracts $Q$ by at least the fraction $\gamma/128$. Starting at
$Q\le nt$, by the check after $N$ updates the run must have succeeded
unless it already stopped. Before each projection at most $4n/P^2$
sites can exceed the cap, by the Frobenius bound $4nt$ on the squared
norm. There are at most $4m_0/3$ sites with starting caps below $1/2$.
This proves (3). All raw products use the integer numerators of $J$
and their raw images, of polynomial height. Normalizations are applied
afterwards. Rounding by comparisons on a polynomial grid, and every
row projection, use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).

If both runs succeed, any terminal column $x$ with
$\|M_0x\|\ge\sqrt n/(16K)$ gives the stated movement $M_0x/(P\sqrt t)$
by the terminal test and rounding bound. Otherwise take $M$ as above.
In each run retain the sum of $Y/2$ over its actual updates.
This matrix has operator norm at most $K\sqrt n$, since each $Y$
has operator norm at most $\sqrt2(2\sqrt n+\eta)$.
Applying $G^\top$ to the two sums gives $A+DB$ and $L+DC$, respectively,
with the required separate operator bounds. Keep the two panel terms
from the transpose products to obtain these matrices. On the retained
sites, telescoping the **actual** updates shows that $W$ is the first
terminal matrix and $Z$ the second multiplied by $D$, restricted to
those sites. No unrounded gradient is being substituted. Each such
column has norm at most $\sqrt n/(8K)$ because the retained caps are
at least $1/2$. Hence (1) holds and we obtain (2).

## A sharp deletion and why tapering can still fail

Let $t$ be a power of four, $1\le t\le r/4$. Put $q=r/t$ and use ordinary
Walsh on $X\times Y$ with $|X|=q$ and $|Y|=n/q$. Take $\phi(x)=(-1)^{a\cdot b}$
where $x=(a,b)$ has equally many bits in the two halves. Its Walsh
coefficients in raw units are $\pm\sqrt q$ by summing over $b$.
Write $\chi$ for the high-bit character on $Y$. Set
$$
 D(x,y)=\phi(x)\chi(y),\quad E_0=\{(0,y):y\in Y\},\quad
 s_i(x,y)=\chi_i(y)\quad(0\le i<t).
$$
Here character indices are in binary order. $D$ is balanced.
Let $f_i=\sqrt q\,1_{E_0}\chi\chi_i$. The two fields
$$
                      B_i=Ds_i+f_i,\qquad L_i=Ds_i-f_i
$$
have disjoint Walsh supports. Both use the high-bit shift of $i$ in
$Y$, and in $X$ the unsigned spike has raw Walsh coefficients all
$\sqrt q$. Put the support of $B_i$ in $T$ and that of $L_i$ in $R$.
The $tq=r$ frequencies used across both panels leave room to fill both
to size $r$ using disjoint further frequencies with high bit set,
in $Y$-slices distinct from the first $t$ shifted ones.

Thus all $s_i$ are unused rows. The rows of $G$ are orthonormal since
$D$ takes the $V$ rows to frequencies in $Y$ whose high bit is zero,
while $U$ stays in the high half. The Gram after deleting $E_0$ still has smallest
eigenvalue at least $(1-1/\sqrt q)/2$ if the fillers use at most
$(q+\sqrt q)/2$ frequencies per panel per slice. This filling is
possible, for example by using distinct sets of $Y$-slices for the two
fillers, at most $\lceil 2r/q\rceil=2t$ slices each, when $n$ is large.
Indeed the Gram on $E_0$ has a block of ones divided by $q$ per used
slice and panel, with zero cross terms. The number of positive and
negative Walsh signs of $\phi$ are $(q+\sqrt q)/2$ and $(q-\sqrt q)/2$
by inversion at zero.

With $M=1_{E_0^c}$, use $A=C=0$ and the above $B,L$. Each has operator
norm at most $2\sqrt n$ by orthogonality across $i$. Both residuals
vanish exactly. On the discarded sites the two fields have opposing
values $(1+\sqrt q)\chi\chi_i$ and $(1-\sqrt q)\chi\chi_i$. Therefore
$\Delta=t(n-|E_0|)$ and $|E_0|=n/q=t\sqrt n$. This attains the scale
in (2) whenever $t/r$ is small enough for (1) at $K=2$. For $t$
polylogarithmic the lost fraction tends to zero.

The omitted sites need not come from an arbitrary mask. For an unused
low frequency $b$ in $Y$ whose high-bit shift is also unused,
$x=(1+1_{E_0})\chi_b/2$ has $Gx=0$, lies in the cube, and has squared
length at least $n/4$. Exactly $E_0$ is at an endpoint. This is a
feasible earlier movement, without a claim that any specified walk
must take it.

Even restoring all the omitted sites to the box cannot give a large
correlation with either trial at small energy. For **every** bounded
$|z_j|\le1$ one has
$$
 \max\{|\langle s_i,z\rangle|,|\langle Ds_i,z\rangle|\}
             \le n/\sqrt q+2\sqrt n\,\|Gz\|.
$$
Use $s_i=DB_i-Df_i$ and $Ds_i=L_i+f_i$ and the two row memberships.
Thus for polylogarithmic $t$ and $\|Gz\|\le n^{1/4}\operatorname{polylog} n$
neither trial can correlate to order $n/\operatorname{polylog} n$,
regardless of any additional taper. This bound concerns **correlation**.
A bounded direction can have large length even when both correlations
vanish. In fact $D$ times *any* raw row of $R$ is a sign of zero energy
here. Its first response uses the low half of $Y$, and its second
uses the original row outside $T$. Two products can check this trial
without knowing the Walsh layout.

### The actual descent on the full box

Start the procedure above at $M_0=I$, with $t$ polylogarithmic,
$\gamma=1/2$ and $H=n^{1/4}$. On these trials it returns the **third**
alternative for all sufficiently large $n$. The deletion can arise
inside the very first call.

Write $J_0=E_0^c$. In each run each column has the form
$$
              v_i(a1_{J_0}+b1_{E_0})
$$
for $v_i=s_i$ or $Ds_i$, respectively, and scalars $a,b$ common to
the columns of that run. To see this, put $\Pi=G^\top G$. The support
split into $B_i,L_i$ gives
$$
\begin{array}{ll}
 \Pi s_i=DB_i/2, &\Pi(1_{E_0}s_i)=DB_i/(2\sqrt q),\\
 \Pi Ds_i=L_i/2, &\Pi(1_{E_0}Ds_i)=-L_i/(2\sqrt q).
\end{array}
$$
Indeed $Ds_i=(B_i+L_i)/2$ and $f_i=(B_i-L_i)/2$, with the other
panel absent in each projection by the high bit. Each result has the
displayed form. Rounding respects signs and every row norm on each
piece is $\sqrt t$ times the absolute value of its scalar, so the
projection onto the balls also preserves the form.

The column norm before clipping is at most $2\sqrt n$. Thus
$|a|\le2/\sqrt{1-1/q}<3$ and only $E_0$ can clip. In fact the first
unrounded descent step in the first run sends $s_i$ to $s_i-DB_i/4$,
which clips on $E_0$ for large $q$ at these parameters. Rounding does
nothing to the initial signs. The Gram bound on $J_0$ rules out the
second alternative since $1/4>\gamma/4$.

For any terminal column $w$ we have $\|Gw\|\le H$ and $|b|\le P$.
Rescaling the correlation inequality by $P$ gives
$$
  |a|(n-|E_0|)\le |\langle v_i,w\rangle|+P|E_0|
                 \le Pn/\sqrt q+2\sqrt n H+Pn/q .
$$
Consequently $\|w\|=O(P\sqrt{n/q}+H)<\sqrt n/(16K)$ for large $n$.
No column supplies the movement. The use of the whole column here
matters, since a bound on correlation alone would not exclude movement.

## Exact small check

Take $n=256$, $r=16$, $q=t=4$. Check both fits at all sites, the
opposing overlap, every Gram entry after deletion, the four projection
identities, a previous point with these saturated sites and the sign
from a shifted row.

~~~sh
python3 -B - <<'PY'
q=t=4
r=q*t
n=r*r
m=n//q
high=m//2
def w(i,j):
    return 1-2*((i&j).bit_count()&1)
def phi(x):
    return 1-2*(x==3)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
sites=[(x,y) for x in range(q) for y in range(m)]
def row(a,b):
    return [w(a,x)*w(b,y) for x,y in sites]
D=[phi(x)*w(high,y) for x,y in sites]
E=[x==0 for x,y in sites]
R=[(3,high+i) for i in range(t)]+[(a,high+i) for i in range(4,8) for a in range(3)]
T=[(a,high+i) for i in range(t) for a in range(3)]+[(a,high+i) for i in (8,9) for a in range(2)]
assert len(R)==len(T)==r and not set(R)&set(T) and sum(D)==0
def mod(a):
    return [x*y for x,y in zip(D,a)]
G=[row(*p) for p in R]+[mod(row(*p)) for p in T]
def project(v):
    coeff=[dot(g,v) for g in G]
    return [dot(c,coeff) for c in zip(*G)]  # n times the projection
for j,x in enumerate(G):
    for k,y in enumerate(G):
        assert dot(x,y)==n*(j==k)
        assert sum(a*b*c for a,b,c in zip(x,y,E))==m*((R+T)[j][1]==(R+T)[k][1] and (j<r)==(k<r))
delta=0
for i in range(t):
    s=row(0,i)
    f=[2*e*b for e,b in zip(E,row(0,high+i))]
    B=[a+b for a,b in zip(mod(s),f)]
    L=[a-b for a,b in zip(mod(s),f)]
    for v,K in ((B,T),(L,R)):
        assert sum(dot(row(*p),v)**2 for p in K)==n*dot(v,v)
    for v,W,sgn in ((s,mod(B),1),(mod(s),L,-1)):
        assert project(v)==[n*a//2 for a in W]
        assert project([a*e for a,e in zip(v,E)])==[sgn*n*a//4 for a in W]
    assert all(e or (u==v and a==b) for e,u,v,a,b in zip(E,s,mod(B),mod(s),L))
    delta-=sum(a*b*c for a,b,c in zip(B,L,E))
assert delta==t*(n-m)
x=[(1+e)*a for e,a in zip(E,row(0,10))]
assert all((abs(a)==2)==e for a,e in zip(x,E))
assert not any(dot(v,x) for v in G)
for p in R:
    assert not any(dot(v,mod(row(*p))) for v in G)
print(sum(E),delta,len(R))
PY
~~~

The expected output is `64 768 16`. The small example tests the identities
without the asymptotic parameter choices. The unresolved issue is how to
use an observed cross overlap to change the trials on a general table.
