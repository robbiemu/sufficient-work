# One orthogonal circulant, with every shift protected

robbiemu proposed reopening circulants. The side discussion with ChatGPT
6.3 Pro suggested keeping the supplied Hadamard and using an orthogonal
circulant as an **auxiliary** basis. The [first construction](orbit.md)
chooses from a short list of first columns, allowing a different circulant
for each. Here OpenAI Codex develops a complementary algorithm. It controls
the whole orbit in one construction. After any scoring weights are given
we find a favorable shift by comparing two averages at a time.

## Result

Let $F$ have $N$ real rows $f_p^\top$ on $k$ coordinates, each of norm
at most one. Put $n=\max(2,N,k)$. Supply a linear circuit of size $S$
counting wire incidences and setup, usable on exact registers. Assume
the realized matrix is rational with a known common denominator of
polylogarithmic bit length. An approximation in this format with Euclidean
error at most $(100n)^{-20}$ per row suffices. Include the $k$ coordinate
rows in $F$ if desired, increasing $N$ accordingly.

In $\widetilde O(S+n)$ deterministic
[exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
construct the first column of a real **exactly orthogonal circulant**
$Q$ of order $k$ such that for its columns $q_l$
$$
       \max_{p,l}|\sqrt k f_p^\top q_l|\le\sqrt{2\ln(4Nk)} .         \tag{1}
$$
There are $Nk$ entries in this guarantee. None of the steps needs to
write them all. Given any signed weights $w_p$ with $\sum_p|w_p|\le 2$,
in the same additional work return a shift $l$ satisfying
$$
       \sum_p w_p k(f_p^\top q_l)^2
          \le \sum_p w_p\|f_p\|^2 + n^{-5}.                         \tag{2}
$$
The weights may be chosen **after** seeing $Q$. We take $N\ge1$.
Increasing the polynomial precision throughout, including the supplied
approximation if any, gives any fixed inverse-polynomial error in (2).

As an application take an arbitrary live set $J$ of size $k$. Use the
affine tests $f_p$ on it from [the scored walk](equations.md#data-for-a-trial)
and append coordinates. Put their probability weights on the tests and
the negatives of the diagonal of their weighted Gram matrix on the
coordinates. The right side of (2) is $n^{-5}$. With
$L_0=\sqrt{2\ln(4Nk)}$,
$$
                  v=\sqrt k\,q_l/L_0
$$
has both peaks at most one, squared length $k/L_0^2$ and the required
score for the walk at large widths. The diagonal uses only the
[affine product formula](lift.md#implementing-the-request-in-the-walk).
For each label compute the two squared terms using $A_{pj}^2=1$,
and use a transpose for $2U_{ij}V_{ij}$ times the signed weighted
column sum. With a near-linear circuit for the raw table the cost
is $\widetilde O(md)$, including approximating the coefficients on
a common fine grid. This is also a construction for **all** choices
of scoring half after the basis has been fixed. In the flat case use
all $d$ restricted raw rows divided by $\sqrt k$ and the coordinates.
For $H=A/\sqrt d$ the bounds on $Q,H_{:,J}Q$ are respectively
$L_0/\sqrt k,L_0/\sqrt d$.

Fast circuits already give [sharp signing](../kh-sprint-2026-12-19/h1/circuit.md).
The new issue here is the joint bound over **every shift** and the
cost of locating a good one. No assumption about the existence of a
circulant sign Hadamard is needed. A circuit usable on large registers
is a stronger access assumption than a short integer product routine.
We give a separate use below with only a dictionary circuit and
bounded products on the actual table.

## Representing all the shifts

Use the [phase map](orbit.md#turning-the-signs-into-circulant-columns)
for order $k$. Write $\zeta=\exp(2\pi i/k)$. For each real frequency
$u=0$ and also $u=k/2$ when $k$ is even, use one variable
$\lambda_u=z_j$. For each $0<u<k/2$ use two variables
$\lambda_u=(z_j+i z_{j+1})/\sqrt2$ and
$\lambda_{k-u}=\overline{\lambda_u}$. Place variables in order of
increasing representative $u$. There are exactly $k$ variables.
For signs $z$, the ideal circulant with these multipliers is real
orthogonal. If $x_l$ is $\sqrt k$ times its column at shift $l$, then
$$
        f_p^\top x_l
        =\sum_{u=0}^{k-1} c_{pu}\lambda_u\zeta^{-ul},\qquad
        c_{pu}=k^{-1/2}\sum_j f_{pj}\zeta^{uj}.
$$
For every shift the map from real variables $z$ to $x_l$ is an
isometry by Parseval. Thus every linear test on $z$ has norm at
most one.

Use a formal variable $X$ in the ring of Laurent polynomials modulo
$X^k-1$ with Gaussian rational coefficients. Replace $\zeta^l$ by
$X$. Use the [dyadic chirp construction](../h-circulant/phase.md#a-charged-construction-for-arbitrary-lengths)
to approximate the coefficient transform, including $1/\sqrt k$
and the factors $1/\sqrt2$, to entry error $(100n)^{-30}$.
Enforce conjugate pairs and real modes exactly. Each coefficient
of a variable then has a rational real and imaginary part with a
common denominator of polylogarithmic bit length and is supported at
the two exponents $\pm u$ or one real mode. This circuit for the
coefficient matrix and its transpose costs $\widetilde O(S+n)$.
For example multiply the circuit approximation to $F$ by the real
and imaginary parts of the approximated Fourier matrix on its right.
Telescoping the entry errors using $\|f_p\|_1\le\sqrt k$ and
the allowed input error gives error below $(100n)^{-16}$ per
variable uniformly on the roots. Divide by $1+(100n)^{-12}$ to give
polynomials $a_{pj}(X)$ whose represented rows at every root have
norm at most one. Each differs from its original row in norm by
at most $3(100n)^{-12}$.

### Two operations on implicit rows

We use arrays of $N$ such polynomials, with pointwise additions and
multiplications represented by the ring operations. The first operation
needed is summation over every row and every shift. For any Laurent
polynomial $g$,
$$
                  \sum_{l=0}^{k-1}g(\zeta^l)=k[X^0]g .              \tag{3}
$$
The coefficient here is taken **after** reduction modulo $X^k-1$.

The second operation returns such an array. A binary merge tree uses
consecutive blocks of variables, padding with zeros to a power of two.
For any selected blocks $B$ on a single level, fixed variable signs
$s_j$, and a common polynomial $P_1$ of polylogarithmic degree, compute
$$
        \sum_B P_1\left(\sum_{j\in B}s_j b_{pj}(X)\right),
        \qquad b_{pj}(X)=P_{2,j}(a_{pj}(X)),                         \tag{4}
$$
where the $P_{2,j}$ can depend on the individual column, have
polylogarithmic degrees and may vanish. All polynomial coefficients
here have common denominators and bit lengths polynomial in
$\log(2n)$. Different signs of a test can be handled separately.

Both operations can be performed in $\widetilde O(S+n)$ arithmetic.

* **Across frequencies.** On a block of width $b_0$ the representative
  frequencies lie in an interval $[u_0,u_0+b_0]$. Before folding, each
  monomial in either expansion has exponent $v u_0+w$ with $|v|$
  polylogarithmic and $|w|\le b_0\,\mathrm{polylog}(2n)$. Keep $v,w$
  as two indices throughout the expansions. First form each
  individual column polynomial in the variable $Y=X^u$, in time
  polynomial in $L$, then scatter those terms into the two indices
  before powering the block sum.
  Ordinary polynomial multiplication on $w$ for each pair of $v$
  indices costs $\widetilde O(b_0)$ in total per block. Use a power
  of two transform with exact half-angle arithmetic as in the chirp
  construction. Fold the resulting coefficients into the $k$ positions
  and sum over blocks. The sum of the block widths is $O(k)$. Products
  of whole arrays use ordinary cyclic convolution.
* **Across physical rows.** Clear common denominators and use the
  [one-axis residue calculation](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis).
  Give one distinct prime power and idempotent to each of the $N$
  rows. Apply the transposed coefficient circuits to the vector of
  idempotents to form the packed columns of $a$ in numerator units.
  Thereafter every coefficient position is one packed integer per
  real or imaginary component. Polynomial convolution on these
  integers gives the required convolution in every residue, since
  the output coefficients before division by known denominators
  are integers. Intermediate real FFT gates are evaluated exactly,
  with no modular interpretation needed inside the transform.
* **Decisions.** For (3) decode just one packed constant coefficient
  by the remainder tree and sum the $N$ short answers. Include
  arbitrary real row weights at this point if needed. The decoded
  mean is real by conjugacy. Evaluating at $X=1$ instead of averaging
  uses the sum of coefficients and again just one decoding. In
  particular degree-two energies on one designated shift can be
  compared as in the [list algorithm](orbit.md#a-list-preserving-all-inner-products).

Here is the size check used throughout. The sign choices, frozen sets
and rational walk coordinates are ordinary short data. In (4) put each
of the two polynomial families over one denominator and use the maximum
degree for clearing, including on shorter blocks. The one-row
numerator and denominator bit lengths stay polylogarithmic. Each
polynomial evaluation with input bit bound $b$ and coefficient bound
$b'$ costs at most $O((1+\deg)(b+b'+\log(2n)))$ bits per coefficient
by bounding absolute sums through additions, convolutions and powers.
Below we use a constant number of such compositions, followed by a
product of polylogarithmically many factors of that size. Repeated
products are of **fresh** factors. The old product is never raised
to a growing power. Thus a uniform polylogarithmic bit bound on
one-row integers can be set in advance. Use prime powers exceeding
twice the absolute bound. With $P$ their product the initial packed
coefficients only add $O(\log(2NP))$ bits. The same estimates on the
unreduced arithmetic give $\widetilde O(N)$ bits per packed integer,
so the single root division and output tree per decision cost
$\widetilde O(N)$. There is no division per frequency to unpack its
rows. These are arithmetic costs with long registers.

## A cap that only needs aggregate comparisons

Use $M=2Nk$, $L=\lceil\ln(64M)\rceil$ and
$\eta=1/(10^4L^4)$. Consider the
[capped merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
on the $M$ rows $b$ in (4), evaluated implicitly at the $k$ roots,
including both signs. Suppose their norms are at most one.
The cap is $D_0=16\cdot10^4 L^5$. We need to implement the merge
using only (3), (4) and a polylogarithmic number of ring operations
on whole arrays.

Recall that the relative signs at each level are chosen for a matrix
$c$ with row $\ell_1$ norm at most two and squared row norm at most
$8\eta$. Its entries are half the difference of the same capped
polynomial on a sum and on a difference of siblings. The polynomial
has polylogarithmic degree and rational coefficients of polylogarithmic
bit length with a common denominator. Thus **any common subset sum**
of $c$ has the form (4) twice. The final reversal at each level
uses (4) with a square, multiplication by the current weight array
and (3). It makes the total weighted squared block energy
nonincreasing.

The other decision in the merge is the rough signing of $c$. A sum
of exponentials of implicit rows would require more justification.
Instead use the [hashes and grid](../kh-sprint-2026-12-19/h1/walk_all.md#2-rough-signing-from-subset-sums)
with a **product of linear factors**.

Use the least prime $q$ at least
$\lceil 10^4 L^4\lceil\log_2(8k+1)\rceil\rceil$. It is polylogarithmic
with $\ln q<11L$ by the cited estimates. The $q$ evaluations of the
polynomial of binary digits of an index modulo $q$ send the fewer
than $2k$ sibling pairs to bins. Each pair of distinct indices
coincides in at most an $\eta$ fraction of the maps. Start $y=0$.
Take $12Lq^2$ steps cycling through the maps. In one step freeze
coordinates already at $\pm1$ and add $\epsilon_h/q$ to each remaining
coordinate in bin $h$. Write $z_{rh}$ for the sum of live entries of
$c$ in that bin for test $r$. With $\theta=4L^2$, minimize conditionally
one bin sign $\epsilon_h$ at a time, using the potential
$$
 \sum_{r,\sigma=\pm1}
   \prod_{\text{steps taken},h}
        (1+\sigma\theta\epsilon_h z_{rh}/q)
   +(1-q^{-2})^{-\mathrm{step}}\sum_j(1-y_j^2).
$$
The sum ranges over all tests and both signs. Every factor is
positive, since $|z_{rh}|\le2$ and $2\theta/q\le1/2$.
Unchosen independent fair signs give mean factor one. Each live
coordinate loses $1/q^2$ in expected survival $1-y_j^2$ over a
step. Thus the potential never increases. All decisions use (3),
common subset sums and the ordinary grid coordinates.

The sum $V_r$ of $z_{rh}^2/q^2$ over the steps and bins is at most
$12L(8\eta+4\eta)=144L\eta$. Indeed count the diagonal at every
step and bound cross terms by absolute values times their total
collision counts. Freezing only removes terms in this upper bound.
The initial potential is at most $e^L$. An unfinished grid point
would cost at least $e^{12L}/q>e^L$. Taking logs of each product
and using $\ln(1+x)\ge x-x^2$ on $|x|\le1/2$ gives
$$
      |(cy)_r|\le L/\theta+\theta V_r
      \le(1/4+576/10^4)/L<1/(2L).
$$
This is the full rough-signing guarantee needed by the cited
merge. In particular we have a direction $\xi$ of signs with
$|b_r^\top\xi|\le D_0$ and
$\sum_r W_r((b_r^\top\xi)^2-\|b_r\|^2)\le0$ whenever the weights
$W$ are available as arrays in the ring. Every substep used
polynomially many operations in $L$ of the two required types.

## Reaching the sharp bound

We need a smooth replacement for the clipped coefficients of the
[outer walk](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions).
Use $\lambda=\sqrt{2\ln(4Nk)}$ and write $a_j=a_{pj}(\zeta^l)$.
Index a test by $(p,l,\tau)$ with $\tau=\pm1$. Set
$$
       x=\lambda\tau a_j,\qquad t_j=t(x)=e^{-x^2/2}\sinh x .
$$
For a sign $s_j$,
$e^{s_j x-x^2/2}\le 1+s_j t_j$ by the bound on cosh.
Also $|t(x)|\le |x|$ by $|\sinh x|\le |x|\cosh x$, and
$|t(x)|\le e^{1/2}/2<5/6$ by completing the square in the
larger exponential.

Take $C=\lceil10\lambda\rceil$, $B=2 C D_0$,
$K=\lceil 10^6 L B^3\rceil$, $h=1/K$, $T=128 L K^2$.
Start at $s=0$ and freeze coordinates at the endpoints of
$[-1,1]$. On the live set use
$$
       c_j=t_j/(1+s_j t_j),
$$
with $c_j=0$ elsewhere. Then $\|c\|\le6\lambda$.
Use $\hat c_j=P_{2,j}(a_j)$ with error at most $(100nK)^{-40}$
and zero on frozen positions. To obtain such polynomials take
the difference of the Taylor approximations of
$e^{\pm x-x^2/2}$ divided by two, then use a finite geometric sum
for the reciprocal. In detail, round $\lambda$ within
$\alpha=(100nK)^{-60}$ on a common dyadic grid. The derivative
of each of the two exponentials as a function of $x$ is bounded
by two. The new exponent arguments have magnitude at most $4L$.
Degree $\lceil1000(L+\ln K)\rceil$ suffices for error $\alpha$
by the Taylor remainder $e^{4L}(4L)^{j+1}/(j+1)!$ at degree $j$.
The resulting approximation to $t$ has error at most $3\alpha$
and magnitude below $9/10$. Take $\lceil 1000(L+\ln K)\rceil$
terms in the geometric sum. Its error is at most
$10(9/10)^{\lceil1000(L+\ln K)\rceil}$, and the derivative of
$u/(1+s_j u)$ on $|u|\le9/10$ is at most 100. These bounds give
the required accuracy. Factorials, the dyadic approximation and
the common grid denominator $K$ give common denominators and bit
lengths polynomial in $L$. Use separate expressions for $\tau=\pm1$.

Initialize the positive weights $W_r=1/M$ to upper bound
$M^{-1}\prod_j(1+s_j t_j)$. At each step apply the merge to
$b=\hat c/C$, whose row norms are at most one, with the current
weights. Put $Z=c^\top\xi$, $v=\|c\|^2$ row by row, using hats
for the same expressions with $\hat c$. Then
$$
 |\hat Z|\le B/2,\quad |Z-\hat Z|\le h^2,\quad
 |v-\hat v|\le 2 C h^2,\qquad
 \sum_r W_r(\hat Z_r^2-\hat v_r)\le0 .
$$
For either orientation $\beta=\pm1$ the multiplier for moving the
live coordinates by $\beta h\xi$ satisfies
$$
 \prod_j(1+\beta h c_j\xi_j)
 \le 1+\beta h Z+\tfrac12h^2(Z^2-v)+10h^3B^3
 \le 1+\beta h\hat Z+\tfrac12h^2(\hat Z^2-\hat v)+12h^3B^3.
$$
For the first inequality use the outer walk's Taylor estimate
with $|Z|\le B$, $\|c\|\le B$ and $hB\le1/10$. For the second
the replacement costs at most $h^3+h^4(B+C)$, allowing either
sign of the approximation error. Multiply each $W_r$ by the
last expression. Choose the orientation minimizing the new
$$
        \sum_r W_r+(1-h^2)^{-\mathrm{step}}
                        \sum_j(1-s_j^2)/(10k).
$$
Both $\hat Z$ and $\hat v$ use (4), at the root and singleton
levels respectively. Every new multiplier is computed afresh
from the current short grid and the original coefficients,
independently of the sizes of the old weights. This verifies
the growth condition for the packed calculation.

The average potential after one more step is at most $1+12h^3B^3$
times the old one, using the energy guarantee for the first
term and expected loss $h^2$ per live coordinate for the second.
By step $T$ the potential is at most
$1.1\exp(128\cdot12\cdot10^{-6})<1.5$.
Since $\ln K\le32L$ as in the cited walk, a live coordinate
would cost at least $e^{128L}/(10kK)>1.5$. Hence $s$ consists of
signs, and
$$
        e^{\lambda\tau a^\top s}
        \le e^{\lambda^2/2} M W_r
        < \tfrac34 e^{\lambda^2}.
$$
There is room $\ln(4/3)/\lambda$ in the peak.

Use $s$ for the ideal multipliers and construct the
[exact orthogonal output](../h-circulant/phase.md#exact-orthogonal-output)
by the squared Cayley map. Here the multipliers are already given
by square roots and signs. Take rational chirps and the skew kernel
to sufficiently fine polynomial precision, for example
$\tau_0=(100n)^{-30}$ in that construction. Its operator error
is at most $4\tau_0+24k\tau_0^3<(100n)^{-16}$. This step costs
$\widetilde O(k)$ independently of the precision of the output
fractions. The errors from coefficient approximation and this
step change each scalar by at most $4\sqrt k(100n)^{-12}$, less
than the room above. This proves (1).

## Selecting after the weights arrive

In (4) take the square of $g_p(X)=\sum_j a_{pj}(X)s_j$.
For a nonempty interval $I$ of shifts, dot its folded coefficient
array with the $k$ moments
$$
              t_v=|I|^{-1}\sum_{l\in I}\zeta^{lv}.
$$
This averages $g_p^2$ over $I$. Approximate the moments to
$(100n)^{-24}$ by the same rational chirp calculation on the
indicator, clearing one denominator. The dot uses just one
decoding for each real or imaginary component. Take the real
part and sum with weights $w_p$. Indeed the coefficient absolute
sum of $g_p$ is at most $3k$ by construction. Thus the error per
row from the moments is at most $9k^2(100n)^{-24}$. Each scalar
used in the square differs from the final one by at most
$4\sqrt k(100n)^{-12}$ and both have magnitude at most $\sqrt k$.
The error in the whole weighted average is below $(100n)^{-9}$.

Start with all shifts. Bisect into two nonempty intervals differing
in size by at most one and keep the one with smaller estimated
average. One true child average is at most the parent's even for
unequal sizes. The loss is at most $2(100n)^{-9}$ per level.
At the root the exact average is $\sum_p w_p\|f_p\|^2$ by
orthogonality. This proves (2).

## One short list from the same circulant

There is another way to make the choice **after** constructing $Q$.
It also helps when only a dictionary has a circuit. For prescribed
$0<\delta\le1$ with $1/\delta$ polylogarithmic, we can find a
multiset $I$ of polylogarithmically many shifts of this **one**
circulant satisfying
$$
 \left| f_i^\top\left(\frac{k}{|I|}\sum_{l\in I}q_lq_l^\top-I_k\right) f_j\right|
       \le\delta \quad(1\le i,j\le N).                                \tag{5}
$$
The cost is again $\widetilde O(S+n)$. We may pad with extra zero
rows to increase $n$. Take sufficiently large $n$ or increase
precisions depending on $\delta$.

Form a linear circuit for $B/C$ approximating $\sqrt k FQ$, with
$B$ integral and $C$ a common denominator of polylogarithmic bit
length. Use the rational approximation to $F$ and a circulant with
first column $\sqrt k q_0$ rounded within $(100n)^{-20}$ entrywise.
The convolution and its transpose each cost $\widetilde O(k)$.
Every output entry error is at most $3\sqrt k(100n)^{-20}$,
so the squared and pair product errors are below $\delta/4$.
By (1) each entry is bounded by $L_0+1$.

Write $u_l=B e_l$ and $S_0=BB^\top$. Define
$$
 X_{ij,l}=(k u_{i,l}u_{j,l}-S_{0,ij})/(k C^2).
$$
Their averages over all shifts vanish. Let
$M_0=\lceil2(L_0+1)^2\rceil$, $\rho=\delta/2$,
$h_0=\lceil4 M_0^2/\rho\rceil$,
$T_0=\lceil2h_0\ln(2N^2)/\rho\rceil$. Start both signed weight
arrays $W^\pm_{ij}$ at one. At each step choose a shift with
$\sum_{ij}(W^+_{ij}-W^-_{ij})X_{ij,l}\le0$, and update
$$
 W^\sigma_{ij}\gets W^\sigma_{ij}
        \left[h_0 k C^2+\sigma(k u_{i,l}u_{j,l}-S_{0,ij})\right].
$$
After dividing out $h_0 k C^2$ per step, the sum does not increase.
Since $|X_{ij,l}|\le M_0$, the same logarithm bound as for the
[paired weights](orbit.md#a-list-preserving-all-inner-products)
gives an absolute mean at most $h_0\ln(2N^2)/T_0+M_0^2/h_0\le\rho$
for each pair. Undoing the two approximations gives (5).

The key decision is to compare the **means** on two child intervals.
The term $S_0$ is the same in both. Pack over $i$ with idempotents
$E_i$, keeping $w_j^\sigma$ with residue $W_{ij}^\sigma$.
For an interval $U$ compute
$$
       \sum_{l\in U} (B^\top E)_l
                      \left(B^\top(w^+-w^-)\right)_l .              \tag{6}
$$
One decoding, addition over $i$ and division by $|U|$ give the
desired comparison quantity. The two transpose calls are shared by
all levels of bisection in a step. The smaller child mean never
exceeds the parent mean. Thus we can find the required single
shift. Compute $u_l$ by the forward circuit, keep $b=B(B^\top E)$
from setup and multiply each $w_j^\sigma$ by
$h_0 k C^2+\sigma(k u_{j,l} E^\top u_l-b_j)$.
This is the exact update in every residue.

For example use prime powers above
$4kN C^2(L_0+1)^2 ((h_0+M_0)k C^2)^{T_0}$
so (6) decodes uniquely. In the unreduced computation each factor
of a packed weight adds $\widetilde O(N)$ bits by
$|E_i|<\prod_i p_i$, where $p_i$ are these moduli, and
$|u_{i,l}|\le C(L_0+1)$. Thus (6) has $\widetilde O(N)$ bits and
one division and remainder tree suffice. This proves the cost
including all pair decisions.

### Unknown combinations of templates

Use the [flat dictionary promise](orbit.md) with $V=0$, and supply
only the dictionary circuit. Stack the rows $b/\sqrt k$ and the
coordinates as $F$, padding to at least $d$ rows and rounding the
scalar normalization as above.
Each true $A[p,J]/\sqrt k$ is a combination with total absolute
coefficient at most $2K$ including the error. No representation
needs to be given. Equation (1) implies
$$
  \sqrt k\|Q\|_{\max}\le L_0,\qquad
  \sqrt d\|H_{:,J}Q\|_{\max}\le 2K L_0 .
$$
Take $\delta=\nu/(16K^2)$. By (5) the empirical square of each
actual projection $\sqrt d (H_{:,J} q_l)_p$ differs from one by
at most $\nu/4$. For **any** half $R$ the mean of
$q_l^\top H_{:,J}^\top(2P_R-I)H_{:,J}q_l$ over the short list
is therefore at most $\nu/4$. Choose a minimizer to tolerance
$\nu/2$ by the [bounded forward products](orbit.md#spending-a-successful-list)
on the actual table. This selects a shift of the very same
circulant. Even the list can be fixed before seeing any table
entries, given the dictionary and promise. Construction costs
$\widetilde O(d)$ if the charged dictionary does.

The same argument applies to the scored bank with a uniform bound
on the total absolute coefficients of each affine test. Without
such a bound, [learning from failures](orbit.md#learning-from-failed-checks)
can still be run using (5) in place of the list of different
circulants. For the same trial tolerance use its choice of
$\delta$, pad to the maximum dictionary size, and use the actual
list length in its second moment checks. This gives a **short
list** of tested shifts from the final circulant even with the
unknown low-dimensional term. A passed check controls only these
shifts for that term. It does not certify a cap for the other
shifts. The general costs of obtaining the dictionary and paying
for products on the true table remain open.

## Small checks and boundary

Take $k=4$, binary Walsh and $R=\{0,3\}$. Start with
$q=(2+\sqrt2,-\sqrt2,2-\sqrt2,\sqrt2)/4$, the first of the
[order-four columns](orbit.md#small-checks-and-boundary).
For any real column $x$ the quadratic score is
$2(x_0x_3+x_1x_2)$ since the score matrix exchanges indices
by XOR with three. At $q$ the score is $1/2$. Moving the last
entry to the front makes it $-1/2$. The four scores alternate.
Thus the first two-child comparison may tie, but the next one
finds a favorable shift.

For $g=X+X^{-1}$ and $k=4$, the average of $g^4$ is eight.
The ordinary constant coefficient is six. The two additional
units are from exponents $\pm4$, illustrating why (3) folds.
Run `python3 -B artifacts/hs-cube/shift_check.py`
for [finite checks](shift_check.py) of packed moments, signs and
interval choices. These cover 180 synthetic row queries, the
Nyquist wrap, and every phase word for Walsh orders four and
eight. The interval calculation uses a small numerical grid. Eight
further steps of (6) on a five-by-seven array compare packed and
explicit pair decisions on intervals of unequal sizes.
They do not run the large-constant walks or measure asymptotic cost.
