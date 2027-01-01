# One two-cap request for a diffuse bank

The [flat lift](lift.md#a-sign-hadamard-with-two-output-caps) can
accommodate several inputs with different magnitudes and the affine
terms of the [relative walk](../hs-transcripts/converse.md#spending-the-products).
The key is to realize a mask that has zeros using two copies with
different row orders. This lets a single output cap check every input
while the narrow cap controls a weighted sum of quadratic forms.

This is an extension by the OpenAI Codex investigation agent of the
flat construction proposed by ChatGPT 6.3 Pro in the [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
It gives a conditional reduction. Both the search with two caps and
the cost of products on arbitrary raw tables remain open.

## Assumptions and conclusion

Use the notation and the [rounded data of the walk](lift.md#implementing-the-request-in-the-walk)
at one state with $1\le m\le d$. All claims below are for sufficiently
large $d$. Take a nonempty support $J$ of size $k$, with zero extension
elsewhere. Suppose $|u_{ij}|\le K/\sqrt k$ for $j\in J$ and every
normalized input or zero row, where $K\ge1$. The rounded tests
$U_i+\sigma A[p,\cdot]\odot V_i$ satisfy
$$
 |V_{ij}|\le K/\sqrt k,\qquad |U_{ij}|\le M/k,\qquad
 M=\Lambda K^2,\qquad \Lambda=\sqrt{2\ln(4md)} .
$$
Indeed before rounding $U_{ij}=-t_{ij}s_j V_{ij}$ and
$|t_{ij}|\le\Lambda|u_{ij}|$. Rounding toward zero preserves these bounds.

Use rounded probability weights with hats implicit. Define
$$
 \omega_{ip}=w_{ip+}+w_{ip-},\quad W_i=\sum_p\omega_{ip},\quad
 b_i=d\max_p\omega_{ip},\qquad B=\sum_i b_i .
$$
We assume $K,B,1/\nu$ have known polylogarithmic upper bounds.
Here $1\le B\le d$. A within-input bound $\omega_{ip}\le B_* W_i/d$
implies $B\le B_*$. Individual inputs may have much greater concentration
if their total mass is small. Rounding changes $B$ by at most
$d\|\widehat w-w\|_1=O(d^{-21})$ relative to the original probabilities.

**Result.** A polylogarithmic list of shifts suffices. For each we
construct one sign Hadamard of order $\widetilde O(md)$ and a half
of its input positions. We specify two output caps and a lower bound
on squared length. One trial is feasible. Any passing answer gives
[the original scored request](lift.md#the-request-and-the-shifts)
with a known inverse-polylogarithmic fraction of $k$ in squared length.
The construction costs $\widetilde O(md)$ other work and
$\widetilde O(m)$ bounded integer products, including checking one
candidate per trial. The cost of a solver is additional.

## The matrix to compress

First omit $U_i$ and denote the resulting scaled off-diagonal Gram by
$L_V$. Write $D_x$ for the diagonal with entries $x_j$ and put
$$
 f_i=\sqrt k\,V_i/K,\qquad \xi_i=b_i/B,\qquad
 m_{ip}=(d\omega_{ip}-W_i)/b_i,\qquad
 C_i=(H^\top D_{m_i}H)_{JJ}.
$$
Use $m_i=0$ if $b_i=0$. Each profile $m_i$ sums to zero and has
absolute entries at most one since $W_i\le b_i$.
Flatness of $H=A/\sqrt d$ gives zero diagonal for $C_i$. In fact
$$
 Z=\frac{L_V}{BK^2}=\sum_i \xi_i D_{f_i} C_i D_{f_i},
 \qquad \operatorname{tr} Z=0,\qquad \|Z\|_{\rm op}\le1.            \tag{1}
$$
The term $-W_i$ in the profile subtracts precisely the original
diagonal contribution of input $i$ after factoring out $V_i$.
The norm bound uses $\sum_i\xi_i=1$ and $|f_{ij}|\le1$.

Apply the [bin argument](lift.md#the-request-and-the-shifts) to $Z$
with
$$
 \nu'=\frac{\nu}{2BK^2},\qquad T=100\ln(64d/\nu'),\qquad
 \delta=\frac{\nu'}{10^6 T},\qquad \rho=\frac{\nu'\delta}{24T}.
$$
Start at $\Delta=1+2\nu'\le3$, decrease by a factor $1-\delta$ while
$\Delta\ge\nu'$, and take $\lambda=2\nu'-\Delta$.
We will obtain a vector satisfying
$$
 \|v\|_\infty\le1,\qquad \|v\|^2\ge\rho k/4,\qquad
 v^\top L_V v\le\nu\|v\|^2.                                      \tag{2}
$$
For $k<(128KM/(\rho\nu))^2$ skip the construction entirely.
A unit coordinate on $J$ passes all original boxes with zero
off-diagonal score and already supplies a fraction
$(\rho\nu/(128KM))^2$ of $k$.

## Splitting magnitudes into signs

Take $\ell$ least with $2^\ell\ge\max(2d,4/(\delta\nu'))$.
For each input express $f_i$ to coordinate error $2^{-\ell}$ by
$\widetilde f_i=\sum_{r=1}^\ell 2^{-r} t_{ir}$ with sign vectors
$t_{ir}$. Choose each sign to agree with the current residual,
using plus at zero. At step $r$ the new residual has magnitude at most
$2^{-r}$. Do the same for $g_i=kU_i/M$ with signs $z_{ir}$.
Replacing $f_i$ by $\widetilde f_i$ in (1) changes $Z$ by at most
$2\cdot2^{-\ell}\le\delta\nu'/2$ in operator norm.

For each $i$ expand $D_{\widetilde f_i} C_i D_{\widetilde f_i}$
as $\ell^2$ terms $\gamma D_t C_i D_t$ with ternary $t$.
Each $r$ contributes $t=t_{ir}$ and $\gamma=2^{-2r}$.
For $r<a$ use the two masks
$$
 t_\pm=(t_{ir}\pm t_{ia})/2,\qquad \gamma_\pm=\pm 2^{1-r-a}.
$$
Indeed twice the difference of the masked Grams equals the sum of
the two cross terms before weighting. Keep all the diagonal masks
even if $\xi_i=0$. Also add $\ell$ terms of coefficient zero with
masks $t=z_{ir}\odot A[p_0,J]$, using a single fixed physical row
$p_0$ read once. These extra rows will test the offset $U_i$.

There are $Q=\ell^2+\ell$ terms per input. Make
$n_i=\max(1,\lceil m\xi_i\rceil)$ copies of its list. Pad to the next
power of two $R$ with zero-coefficient terms, taking the same size
if already dyadic. We have $\sum_i n_i\le2m$ and $R\le4mQ$.
On a term of input $i$ use
$$
 \eta=\frac{R\xi_i\gamma}{n_i},\qquad |\eta|\le4Q,\qquad P=1+4Q .
$$
The average of these rescaled terms is exactly the desired truncated
sum. Repetition keeps $P$ polylogarithmic even when one label carries
almost all the mass. Padding can use $\eta=0$ and any sign mask.

## Realizing one ternary mask

Let $q$ be the first power of two at least $6P/(\delta\nu')$.
Fix a term $(i,t,\eta)$ and a trial $\lambda$. We want a compression
approximating
$$
                  (\eta D_t C_i D_t-\lambda I_k)/P.                \tag{3}
$$
For $F=W_q\otimes H$, with normalized Walsh $W_q$, choose a sign
diagonal $E$ on its rows. At physical row $p$ use the nearest integer
to $q(1+(\eta m_{ip}-\lambda)/P)/2$ plus signs among the $q$ copies,
rounding ties up. This count lies in $[0,q]$. The mean sign differs
from $(\eta m_{ip}-\lambda)/P$ by at most $1/q$.

Since the profile sums to zero, the overall mean differs from
$-\lambda/P$ by at most $1/q$. Choose a row permutation $\Pi$ so the
plus counts per physical row of $\Pi^\top E\Pi$ differ by at most one.
For example distribute the plus positions cyclically across the $d$
physical rows, then fill unused slots with the minus positions.
Every new mean differs from the overall mean by at most $2/q$, hence
from $-\lambda/P$ by at most $3/q$.

Build the sign Hadamard and sign diagonal
$$
 K_*=\frac1{\sqrt2}\begin{pmatrix}F&\Pi F\\F&-\Pi F\end{pmatrix},
 \qquad E_*=\operatorname{diag}(E,E).
$$
Orthogonality follows by cancellation between the halves for columns
from different blocks. The same cancellation gives
$$
 K_*^\top E_* K_*=
 \operatorname{diag}(F^\top E F,\ F^\top\Pi^\top E\Pi F).
$$
For each $j\in J$ choose one column with Walsh index zero and physical
index $j$. Use the first block and multiply the column by $t_j$
if $t_j\ne0$. Use the second block if $t_j=0$. Permute columns
to place these at the same $k$ positions in every term. Write $K_r$
for the resulting signed and permuted matrix of term $r$ and $E_r$
for its $E_*$. The selected columns of the first block average $E$
over the Walsh index. On these columns the compression differs from
(3) by at most $1/q$ in operator norm. On the selected columns of
the second block the target is $-\lambda I/P$ and the error is
at most $3/q$. The cross terms vanish exactly. Thus the whole error
is at most $3/q$, independent of the number of zero positions.

## One common input and two output caps

Set $n=2qdR$ and use
$$
 H_0=\operatorname{diag}(K_1,\ldots,K_R)(W_R\otimes I_{2qd}),
 \qquad D_0=\operatorname{diag}(E_1,\ldots,E_R).
$$
Each entry of $H_0$ is a Walsh entry times one entry of one $K_r$,
so $H_0$ is a normalized sign Hadamard. Take $I$ to be the common
$k$ positions on the first outer Walsh slice. The first Walsh column
gives the arithmetic average of the $R$ compressions. For
$C_0=H_0^\top D_0H_0$ we obtain
$$
 \|(C_0)_{II}-(Z-\lambda I_k)/P\|_{\rm op}
 \le 3/q+2\cdot2^{-\ell}/P\le\delta\Delta/P.                       \tag{4}
$$
Take
$$
 \mathcal H=\frac1{\sqrt2}
   \begin{pmatrix}D_0H_0&H_0\\D_0H_0&-H_0\end{pmatrix},
 \qquad h=2\delta\Delta/P,\qquad b=\sqrt{k/n}.
$$
Ask for $v$ on $I$ and $w$ on its complement in the separate blocks,
with $(y_+,y_-)=\mathcal H(v,w)$ satisfying
$$
 \|(v,w)\|_\infty\le1,\quad \|y_+\|_\infty\le b,\quad
 \|y_-\|_\infty\le hb,\qquad \|(v,w)\|^2\ge\rho k.                 \tag{5}
$$

The [two-cap proof](lift.md#one-trial-is-feasible) applies with $P$
as the scale in (4). Indeed in the good bin there are at least
$\nu'\delta k/3$ dimensions on which $\|(C_0)_{II}v\|\le h\|v\|$.
Taking $w=P_{I^c}C_0v$ makes each normalized row have norm at most
two on that span, since every row of $H_0$ restricted to $I$ has
norm $b$. Independent signs in an orthonormal basis divided by
$\sqrt{8T}$ give length at least $\rho k$ in squared norm and failure
probability at most $8ne^{-T}<1$ since $n=\widetilde O(md)$ and $m\le d$.

Conversely allow even $5/4$ times both output caps. The same
[projection and length estimates](lift.md#every-passing-trial-gives-a-move)
use $h\le3\delta$ and yield
$$
 \|v\|^2\ge\rho k/4,\qquad
 \|(Z-\lambda I_k)v\|\le5\delta\Delta\sqrt k,\qquad
 \|H_0v\|_\infty\le5(1+h)b/(4\sqrt2)<b .
$$
Thus the quotient for $Z$ is below $2\nu'$, proving (2).
The last inequality checks every row in every block on the **same**
vector. For any mask with no zeros the chosen columns are all from
the first block of $K_*$. Their row entries on $I$ are exactly
$t_j A_{pj}/\sqrt n$ since both first Walsh columns are constant.
The diagonal terms and the zero-coefficient tests at $p_0$ give
$$
 \left|\sum_{j\in J} t_{ir,j} A_{pj} v_j\right|\le\sqrt k
 \quad\text{for all }i,r,p,\qquad
 \left|\sum_{j\in J}z_{ir,j}v_j\right|\le\sqrt k
 \quad\text{for all }i,r .
$$
Summing the signed expansions and allowing truncation error
$k2^{-\ell}\le\sqrt k$ gives
$$
 |\langle V_i\odot A[p,\cdot],v\rangle|\le2K,\qquad
 |U_i^\top v|\le2M/\sqrt k.                                        \tag{6}
$$

## Restoring the affine terms

Write $\widehat L$ for the rounded full scaled off-diagonal Gram.
Adding $U_i$ changes the square of each projection by at most
$8KM/\sqrt k+4M^2/k$ by (6). The subtracted diagonal changes the
corresponding quadratic by at most $2KM/\sqrt k+M^2/k$, using
$|v_j|\le1$ and summing the coordinate bounds. Thus
$$
 |v^\top(\widehat L-L_V)v|
 \le k(10KM/\sqrt k+5M^2/k)\le \tfrac12\nu\|v\|^2.
$$
For the last inequality use $M/\sqrt k\le\rho\nu/(128K)$
and $\|v\|^2\ge\rho k/4$. By (2) the rounded quotient is at most
$3\nu/2$. The [rounding errors](lift.md#implementing-the-request-in-the-walk)
in the original quotient and the projections are $O(d^{-21})$
and $O(d^{-23})$ respectively. The same proof there of these errors
works on any support. Hence $v/(4K)$ passes all the original tests
with score quotient at most $2\nu$ and squared length at least
$\rho k/(64K^2)$. Taking the smaller of this fraction and the
small-support fraction gives a uniform guarantee, using upper bounds
on $K,B$ to lower bound $\rho$ throughout the run.

## Cost of the reduction

Here $\ell=O(\log d)$, $R=O(m\ell^2)$, and $P,q,1/h,1/\rho$ are
polylogarithmic. Construct all masks, permutations and diagonal signs
in $\widetilde O(md)$ work. Computing grid indices and counts by
binary search suffices. Reading $A[p_0,\cdot]$ costs $d$ scalar
probes or one transpose product. Given the public construction, each
raw entry of the lifted matrix uses one more raw entry of $A$ and
polylogarithmic work. A raw bounded integer product by $\mathcal H$
or its transpose uses $O(Rq)$ products by $A$ or $A^\top$ and
$\widetilde O(md)$ other work by the displayed factorizations.
The Walsh operations, sign changes, permutations and block sums
increase the input bound to a raw product by at most $4Rq$.
After checking input support, length and box, round to denominator
$d^{24}$ to check outputs within $9/8$ times their requested caps.
The errors are at most $\sqrt{2n}/d^{24}=o(hb)$, covered by the
$5/4$ allowance. This costs one lifted product. All trial counts
are polylogarithmic.

A deterministic solver costing $\widetilde O(n)$ work and scalar
probes plus polylogarithmically many bounded products per trial
would therefore give $\widetilde O(md)$ work per request if each
original product cost $\widetilde O(d)$, with access and setup
included. It must return a valid reply on at least one feasible trial
and respect the budget even on infeasible trials. Each lifted order is
dyadic if $d$ is. The [motion argument](../hs-transcripts/motion.md#paying-for-a-list)
would apply if these assumptions held at every reached request.

## When the assumptions hold

The support condition holds for globally diffuse inputs
$|u_{ij}|\le K/\sqrt d$. More generally compute
$D_*=\max(1,\sum_j\max_i|u_{ij}|^2)\le m$.
From a requested set of size $k_0$, discard positions with
$\max_i |u_{ij}|>\sqrt{2D_*/k_0}$. At least $k_0/2$ positions
remain and on that set $K=\sqrt{2D_*}$ suffices. The resulting
score bound uses the new $k$ in $kQ$, so this restriction alone
would weaken the original bound. Run the reduction with $\nu/2$
to compensate, since $k_0/k\le2$. This costs at most a constant
factor in the length fraction as well. In particular a polylogarithmic
bank size suffices for the support condition even with arbitrary inputs.

The spread bound has its own obstruction. Initially $B=1$ before
rounding. For an interior state with one flat input on binary Walsh
take $t=\tanh(\Lambda/\sqrt d)$ and set
$s_j=\ln(d)/(2dt)$ throughout at large $d$. With $x=t s_j$, the
two unnormalized weights of the constant row are $(1\pm x)^d$.
All other weights are $(1-x^2)^{d/2}$. The average weight is
$1+o(1)$, yet the constant row alone gives $B\sim\sqrt d/2$.
This shows that a small mean weight and an interior state do not
imply the required bound. Whether such a state is reached by a
particular solver is a separate question. Unrestricted HS remains open.

## Exact compression replay

Take $d=k=4$, two sign digits and three labels with masses
$\xi=(3/4,1/4,0)$. The first pair of digit masks
$(1,1,1,-1)$ and $(1,1,-1,1)$ gives ternary masks
$(1,1,0,0)$ and $(0,0,1,-1)$. Each needs both column blocks.
The copy counts $(3,1,1)$ give 30 terms and two padding positions.
The last label has no weight but must still pass its peak tests.

This replay forms just the four selected columns of $H_0$ in raw
units. It checks orthogonality, inclusion of the rows for every
digit and the signed compression against the directly weighted
matrix. Use $\lambda=-1/2$, $P=4$ which covers the actual
$1+\max|\eta|$, and small $q$ to exercise the rounding.
The maximum absolute entry errors are $3/32$ with $q=4$ and zero
with $q=16$. This tests finite identities, without imposing the
asymptotic precision parameters or solving (5).

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
from itertools import product

def A(p, j):
    return 1 - 2*((p & j).bit_count() % 2)

J = range(4)
M = [(1,1,-1,-1), (1,-1,1,-1), (0,0,0,0)]
mass = [F(3,4), F(1,4), F(0)]
copies = [3, 1, 1]
T = [(1,1,1,-1), (-1,1,-1,1), (1,1,-1,1)]
U = [(1,1,-1,1), (1,-1,-1,1), (-1,-1,1,1)]
f = [[F(2*a+b,4) for a,b in zip(t,u)] for t,u in zip(T,U)]
R, P, lam = 32, 4, F(-1,2)
terms, required = [], set()
for i, (t,u) in enumerate(zip(T,U)):
    masks = [(t, F(1,4)), (u, F(1,16))]
    for s in (1,-1):
        masks.append(([(a+s*b)//2 for a,b in zip(t,u)], F(s,4)))
    for mask in (t,u):
        for p in J:
            required.add(tuple(A(p,j)*mask[j] for j in J))
        z = tuple(mask[(j+1)%4] for j in J)
        required.add(z)
        masks.append(([z[j]*A(1,j) for j in J], F(0)))
    for _ in range(copies[i]):
        terms.extend((M[i], mask, R*mass[i]*c/copies[i]) for mask,c in masks)
assert len(terms) == 30
terms.extend([(M[2], T[0], F(0))]*2)

for q in (4,16):
    rows, signs = [], []
    for prof, t, eta in terms:
        assert abs(eta)+1 <= P
        counts = [int(q*(1+(eta*x-lam)/P)/2+F(1,2)) for x in prof]
        e = [1 if a < c else -1 for a in range(q) for c in counts]
        order = sorted(range(4*q), key=lambda r: -e[r])
        dest = {r: n for n,r in enumerate(order)}
        for s in (1,-1):
            for r, sign in enumerate(e):
                signs.append(sign)
                rows.append(tuple(t[j]*A(r%4,j) if t[j]
                                  else s*A(dest[r]%4,j) for j in J))
    n = len(rows)
    assert n == R*8*q and required.issubset(set(rows))
    errors = []
    for j,l in product(J, repeat=2):
        assert sum(r[j]*r[l] for r in rows) == n*(j == l)
        actual = F(sum(s*r[j]*r[l] for s,r in zip(signs,rows)), n)
        C = [F(sum(A(p,j)*A(p,l)*m[p] for p in J), 4) for m in M]
        Z = sum(mass[i]*f[i][j]*f[i][l]*C[i] for i in range(3))
        errors.append(abs(actual-(Z-lam*(j == l))/P))
    assert max(errors) <= F(3,q)
    assert (max(errors) == 0) == (q == 16)
    print(q, n, max(errors))
PY
~~~
