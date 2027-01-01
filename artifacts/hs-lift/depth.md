# Signing by reducing the number of remaining signs

Let $A$ be the supplied raw sign table of order $d=2^n$, let $m\ge1$,
and put $x=\ln(4md)$, $p=\lfloor x\rfloor$ and $T=\sqrt{2x}$.
Use the [seed comparison model](seed.md#one-bit-about-many-correlations).
Each observation compares a real linear combination of the even
averages $M(S)$, including a constant, with zero. Coefficients can
depend on the bank and the preceding bits. Computation is free.

**Depth $O(x\log(2x))$ suffices at degree $2p$.** In particular,
for one flat input this gives $O(\log d\log\log d)$ adaptive
comparisons at the same degree as the $O(\log^2 d)$ seed construction.
The resulting mask meets the [sharp HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
for every bank. The proof only uses that the table entries are signs.

The first step of the argument is especially simple on a flat input.
Combine $d$ coordinates into $d^{1/4}$ equal buckets, rounding the
exponent of two upwards. Choose a sign per original coordinate.
In each row the sum of squares of the resulting bucket sums has
mean one, and its fluctuation has standard deviation $O(d^{-1/8})$.
A sufficiently high **constant** moment controls every row at once.
Now the residual problem has only about $d^{1/4}$ signs. Repeat with
moments of increasing order. Each round costs $O(x)$ bits until the
number of signs is polynomial in $x$.

For general inputs, a bucket could contain two large coefficients.
Their cross term need not concentrate at all. We treat these collisions
separately, keeping track of how many signs are lost to them.

## A hierarchy fixed from the bank

Normalize each nonzero bank vector $u_i$ to Euclidean norm one and
take $u_i=0$ for zero input. We work for sufficiently large $x$.
Set $K=4096$ and $n_0=d$. While $n_{t-1}>x^{4K}$, set
$$
            n_t=2^{\lceil(\log_2 n_{t-1})/4\rceil}.
$$
Stop at $n_h\le x^{4K}$. There are $h=O(\log(2x))\le x$ rounds.
If $h=0$, apply [the seed bound](seed.md#one-bit-about-many-correlations)
directly. This also handles bounded $x$, adjusting the absolute
constant in the depth. Otherwise $n_h>x^K$.

Write $\eta_t=n_t^{-1/16}$, so $\eta_{t-1}\le 2^{1/4}\eta_t^4$.
Use a single permutation of the coordinates and split the resulting
list into $n_t$ equal consecutive buckets at level $t$, starting with
singletons. Denote the partition at that level by $\mathcal B_t$.
For each input put
$$
 \beta=x^{-8},\qquad
 H_i=\{j:|u_{ij}|>\beta\},\qquad L_i=[d]\setminus H_i,\qquad
 R_{it}=\{j:|u_{ij}|\le\eta_t\}\quad(1\le t\le h).
$$
The $R_{it}$ increase with $t$ and are contained in $L_i$.
Let $D_t(G)$ count the elements of $G$ beyond the first in each
occupied bucket, so $D_t(G)=|G|-\#\{B\in\mathcal B_t:B\cap G\ne\varnothing\}$.

Choose a permutation with all three properties
$$
\begin{aligned}
 D_t([d]\setminus R_{it})&\le x &&\text{for all }i,t,\\
 \sum_{j\in B\cap R_{it}}u_{ij}^2&\le4x\eta_t^2
                         &&\text{for all }i,t,\ B\in\mathcal B_t,\\
 \frac1m\sum_{i=1}^m 2^{D_h(H_i)}&\le 1+1/x .
\end{aligned}                                                     \tag{1}
$$
Here and below $t$ in these properties ranges from $1$ to $h$.
Free search suffices. To prove existence use a uniform permutation.
For a fixed set of $g\le n_t^{1/8}$ elements, reveal their positions
one by one. Each new position has conditional probability at most
$2g/n_t$ of a collision, as at least half the positions remain.
Thus the chance of more than $x$ collisions is at most
$(2g^2/n_t)^{\lceil x\rceil}$ by taking a union over specified arrival
times. This applies to the first line since $\eta_t^{-2}=n_t^{1/8}$.
For $H_i$ we have $g\le x^{16}$, and multiplying the conditional
bounds on the factors $2^{1_{\rm collision}}$ gives
$\mathbb E\,2^{D_h(H_i)}\le\exp(2x^{32}/n_h)$.
Markov's inequality on the excess over one gives the third line
with probability $1-o(1)$.

For the second line write $w_j=u_{ij}^2/\eta_t^2\le1$ on $R_{it}$.
The probability that a fixed subset $J$ lies in a specified bucket
is at most $n_t^{-|J|}$. Expand the product of
$1+(e^{w_j}-1)1_{\{j\in B\}}$ to obtain
$$
  \mathbb E\exp\left(\sum_{j\in R_{it}\cap B}w_j\right)
    \le \prod_{j\in R_{it}}\big(1+(e^{w_j}-1)/n_t\big)
    \le \exp((e-1)/(n_t\eta_t^2)).
$$
The probability of exceeding the stated mass bound is $O(e^{-4x})$.
Union bounds over the first two lines cost at most $mdh$ events each.
This proves (1).

## One comparison search per level

Start with multiplier $s_j=1$ on every coordinate. At level $t$,
multiply $s_j$ by a common sign $\epsilon_C$ on each old bucket
$C\in\mathcal B_{t-1}$. For input $i$, physical row $a$ and subset
$S\subseteq L_i$ write
$$
 v_S(B)=\sum_{j\in S\cap B}a_j u_{ij}s_j,\qquad
 M_S=\max_{j\in S}|u_{ij}|
$$
with zero for the empty maximum. At a given level take $v_S$ over
that level's buckets with the current multipliers. We will maintain
$$
 \left|\|v_S\|_2^2-\sum_{j\in S}u_{ij}^2\right|
          \le t x^4 (M_S^2+\eta_t^{1/2})                          \tag{2}
$$
after level $t$ for every $i,a$ and
$$
  S=L_i\quad\text{or}\quad
  S=R_{i\ell}\cap B',\qquad t\le\ell\le h,\quad B'\in\mathcal B_\ell
  \quad(\ell\ge1).
$$
At level zero equality of the two energies is automatic. The extra
subsets will bound local energy in all future mergers.

Fix $i,a,S$ for level $t$. Before the multiplication write the old
bucket sums as $z_C+y_C$, with $y_C$ from $S\cap R_{it}$ and $z_C$
from the rest. Inside each new bucket $B$, the light part is either
empty or comes from exactly $R_{it}\cap B$ by nesting. Hence (1)
and the preceding instance of (2) give
$$
 \sum_{C\subseteq B} y_C^2
   \le 4x\eta_t^2 + (t-1)x^4(\eta_t^2+\eta_{t-1}^{1/2})
   \le 8x^5\eta_t^2 .                                             \tag{3}
$$
There are at most $x(x+1)$ ordered pairs of distinct original
positions outside $R_{it}$ sharing a new bucket. Indeed if a bucket
has $r+1$ such positions it contributes $r(r+1)$, and the $r$ sum
to at most $x$. Thus $\|z\|_2^2\le 1+x(x+1)M_S^2\le2$, also using
that old buckets refine new ones. By (2), $\|z+y\|_2^2\le2$, so
$\|y\|_2\le4$.

The energy change is the sum over distinct ordered old buckets
$C,C'$ in the same new bucket of
$$
   \epsilon_C\epsilon_{C'}(z_C+y_C)(z_{C'}+y_{C'}).
$$
The entire $z_C z_{C'}$ part costs at most $x(x+1)M_S^2$ in absolute
value by the same pair count. Let $E_{iaS}(\epsilon)$ denote the
remaining sum. With independent uniform signs,
$$
       \|E_{iaS}\|_{L^2(\epsilon)}\le 100 x^3\eta_t .               \tag{4}
$$
Indeed distinct unordered pairs give orthogonal characters. The
squared norm is at most twice the sum of squared ordered coefficients.
Bounding the square of the three terms by three times their sum of
squares gives at most $6(2\|z\|_2^2+\|y\|_2^2)$ times the maximum
in (3).

Take the even integer $q_t=2\lceil256x/\ln n_t\rceil$. For a
multilinear polynomial $P$ of degree at most two on fair signs,
$\|P\|_{q_t}\le(q_t-1)\|P\|_2$. For completeness at even $q=2r$
the one-sign inequality
$$
  \mathbb E_\epsilon (a+\epsilon b)^{2r}
      \le (a^2+(2r-1)b^2)^r
$$
follows by comparing coefficients, since
$\binom{2r}{2j}/\binom rj=\prod_{k=0}^{j-1}(2r-2k-1)/(2j-2k-1)$.
Write $P=A+\epsilon B$ and use the triangle inequality in $L^r$
to obtain $\|P\|_q^2\le\|A\|_q^2+(q-1)\|B\|_q^2$. Induction on
the number of signs gives the claimed bound, with factor
$(q-1)^{k/2}$ at degree $k$.

By (4), $\|E_{iaS}\|_{q_t}\le\eta_t^{3/4}$ for large $x$, since
$n_t>x^K$. Consequently
$$
   \mathbb E_\epsilon \sum_{i,a,S}
          (E_{iaS}(\epsilon)/\eta_t^{1/2})^{q_t}
       \le md(1+dh)\,n_t^{-q_t/64}<1/10 .                          \tag{5}
$$
Use $2q_t$-wise independent signs on the old buckets. They preserve
the expectation exactly. The [binary tags](seed.md#one-bit-about-many-correlations)
need $O(q_t\log n_{t-1})=O(x)$ bits. At each bit compare the means
of the sum in (5) on the two children and take the smaller. These
are permitted comparisons of degree at most $2q_t$. Each $E_{iaS}$
is quadratic in one row, and the coefficients are the same across
rows. Summing and cancelling squares gives even averages. In
particular $q_t=o(x)$ uniformly in the reduction rounds.

At the selected signs every $|E_{iaS}|\le\eta_t^{1/2}$. Adding
the bound on the discarded part and using $\eta_{t-1}\le\eta_t$
proves (2). This closes the induction. Each level has only
$\exp(O(x))$ sign assignments in its seed family, so after the public
permutation is fixed the comparisons of that level can even be
evaluated by polynomial work in $md$ on an explicit table.

## The last signs

Only the signs on $\mathcal B_h$ remain. For each input omit from
its test the positions of $L_i$ in buckets meeting $H_i$. Their
total contribution in **any** row and under **any** final signs is
at most $2x^{-7}$. Indeed the positions outside $R_{ih}$ among
those omitted number at most $x$ by (1), and cost at most $x\beta$.
For each bucket the remaining omitted sum has modulus at most
$$
     \big(4x\eta_h^2+h x^4(\eta_h^2+\eta_h^{1/2})\big)^{1/2}
$$
by (1) and (2) on $R_{ih}\cap B$. There are at most $x^{16}$ such
buckets and $\eta_h\le x^{-256}$.

Let $Z_{ia}$ be the response on the retained positions including
the final signs. First imagine independent signs on each retained
heavy position and each bucket disjoint from $H_i$. The sum of
squared coefficients is at most
$$
  \sum_{j\in H_i}u_{ij}^2+\|v_{L_i}\|_2^2
         \le 1+h x^4(\beta^2+\eta_h^{1/2})\le1+2x^{-11}.
$$
Condition on equal heavy signs within each bucket. The probability
is $2^{-D_h(H_i)}$, and this gives precisely the law of $Z_{ia}$
under independent bucket signs. Thus each nonnegative moment costs
at most the factor $2^{D_h(H_i)}$. The [paired moment estimate](seed.md#one-bit-about-many-correlations)
and (1) give
$$
 \mathbb E\sum_{i,a}\left(\frac{Z_{ia}}{T-2x^{-7}}\right)^{2p}
 \le 0.6(1+1/x)(1+2x^{-11})^p
                  \left(\frac T{T-2x^{-7}}\right)^{2p}<0.8
$$
for large $x$. Use $2p$-wise independent bucket signs and the same
comparison rule on this polynomial. This takes
$O(p\log n_h)=O(x\log(2x))$ further bits at degree $2p$. The final
sum is below one. Restoring the omitted positions proves the required
bound $T$ for all normalized inputs.

## Example and limits

For a flat vector of length 16 grouped into four buckets of four,
the energy after a merge is $\sum_{b=1}^4 S_b^2/16$, where $S_b$
is a sum of four independent signs. Its mean is one and its variance
is $4\cdot 24/16^2=3/8$. In general the variance for $n$ equal
buckets of a flat vector of length $d$ is $2(1/n-1/d)$ by the
ordered-pair expansion. By contrast two coefficients $1/\sqrt2$
in one bucket give energy zero or two with equal probability.
There one loses one independent sign and the final conditioning
costs a factor of two.

The depth leaves a factor $\log\log d$ above logarithmic depth
for one flat input. The search for the public permutation is free
here, and the final seed can still take $\exp(O(x\log(2x)))$ work
to enumerate. The construction does not give near-linear raw access
or remove the [intermediate identification issue](seed.md#what-the-intermediate-guarantees-imply).
An open direction is to select the signs across several levels with
a common short seed while still certifying the energy bounds.

## Polynomial work on an explicit table

Both expensive searches above can be replaced. The depth and degree
bounds persist, and the total work is polynomial in $md$ in exact
real arithmetic. The polynomial has large exponents. This is a
computability improvement and gives no near-linear time guarantee.

### Finding the public permutation

Put $g_t=\sqrt{n_t}$ and $w_{ijt}=u_{ij}^2/\eta_t^2$ on $R_{it}$,
zero elsewhere. Use the nonnegative score
$$
 \sum_{i,t}\frac{g_t^{D_t([d]\setminus R_{it})}}{g_t^{\lfloor x\rfloor}}
 +\sum_{i,t,B\in\mathcal B_t}
          \frac{\prod_{j\in B}(1+w_{ijt})}{2^{4\lfloor x\rfloor}}
 +\frac xm\sum_i(2^{D_h(H_i)}-1).
$$
A score below one implies (1), using $1+w\ge 2^w$ for $0\le w\le1$.
The expectation is $o(1)$. For the first term the exposure argument
with $g\le n_t^{1/8}$ positions gives
$\mathbb E\, g_t^{D_t}\le\exp(2g^2g_t/n_t)\le\exp(2n_t^{-1/4})$.
The second numerator has expectation at most
$\exp(1/(n_t\eta_t^2))$ by the subset expansion. There are at most
$mdh$ terms of either type. The last expectation is bounded by
$x(\exp(2x^{32}/n_h)-1)$.

Fill positions in order, choosing a remaining coordinate that
minimizes the conditional expected score under uniform completion.
All these expectations can be computed by polynomial multiplication.
Suppose $r$ positions are free, with $r_B$ of them in bucket $B$.
For $c^{D_t(G)}$ let $f_B$ count elements of $G$ already placed
there and $s$ count all unplaced elements of $G$. Their free
positions form a uniform $s$-subset, so the conditional expectation is
$$
 \frac{[z^s]\prod_{B\in\mathcal B_t}
       \sum_{\ell=0}^{r_B}\binom{r_B}{\ell}
                c^{\max(0,f_B+\ell-1)}z^\ell}{\binom rs}.
$$
For a light product multiply its already assigned factors by
$$
    \frac{[z^{r_B}]\prod_{j\ {\rm unplaced}}(1+z(1+w_{ijt}))}
         {\binom r{r_B}} .
$$
This suffices for all terms, without any observations of $A$.

### Choosing orientations of pairs

Let $N=n_h$ and take the retained coefficients from the last
signs argument, one coefficient per bucket for each input and row.
If $h=0$, use $N=d$ with all original coefficients and no omissions.
In both cases $N\le x^{4K}$. First take
$G(y)=(y/(T-2x^{-7}))^{2p}$. The following procedure works for
**any** nonnegative even polynomial $G$ of degree $l=O(x)$
nondecreasing on $[0,\infty)$. For one vector of coefficients $v$
the potential is
$$
           F(v)=\mathbb E_s G\Big(\sum_j s_j v_j\Big)
$$
with independent fair signs. We track its sum over inputs and rows.

Pair the current coefficients, writing them as $(a_j,b_j)$. Choose
one orientation $\epsilon_j$ per pair and replace each pair by
$a_j+\epsilon_j b_j$. The resulting potential $f(\epsilon)$ has
mean $F(v)$ under independent orientations, since $s_j,s_j\epsilon_j$
are then independent. We claim that the sum of the absolute Fourier
coefficients of $f$ is at most $(4e)^l F(v)$.

Write $G(y)=\sum_k c_k y^k$ and $G_*(y)=\sum_k|c_k|y^k$. For $y\ge0$,
$$
                      G_*(y)\le(2e)^l G(y).                       \tag{6}
$$
Indeed interpolate $G(yt)$ at $t_j=-1+2j/l$, $0\le j\le l$.
Each value is bounded in modulus by $G(y)$. The $j$th Lagrange
polynomial has coefficient absolute sum at most
$2^l/((2/l)^l j!(l-j)!)$, by multiplying its linear factors. Sum
over $j$ and use $l!\ge(l/e)^l$. The constant case is immediate.

Expand $f$ first in the independent residual signs $s$, then in
$\epsilon$. Only terms with even powers of each $s_j$ survive.
Taking absolute values before collecting terms bounds the Fourier
absolute sum by
$$
        \sum_{k\ {\rm even}}|c_k|\,
             \mathbb E_s\left(\sum_j s_j(|a_j|+|b_j|)\right)^k .
$$
For positive even $k$, the $L^k$ norm of this linear form is at
most twice that of $\sum_j(s_j a_j+s'_j b_j)$ with independent
$s,s'$. Apply the triangle inequality and then conditional Jensen
to bound each subsum by the full norm. Thus the displayed bound is
at most $2^l\mathbb E_s G_*(|\sum_j s_j v_j|)$, proving the claim
by (6).

It suffices to choose orientations with each nonempty parity
having absolute expectation at most $\delta=(4e)^{-l}x^{-2}$.
The potential then increases in expectation by at most the factor
$1+x^{-2}$. For an explicit law on $b$ pairs take a binary field
of size $2^r\ge b/\delta$, rounding up to the next power of two.
Take independent uniform field elements $U,V$ and put
$$
       \epsilon_j=(-1)^{L(VU^j)},\qquad 0\le j<b,
$$
where $L$ is any nonzero binary linear functional. A nonempty
parity has mean zero over $V$ except at roots of the corresponding
nonzero polynomial in $U$, of degree at most $b-1$. This gives
the stated bias. The field can be built by enumerating monic
binary polynomials of degree $r$ and testing irreducibility by
trial division in $2^{O(r)}$ work.

Choose the $2r=O(x)$ seed bits by comparing the two conditional
averages of the total potential. Each average is computable by
enumerating $\exp(O(x))$ assignments. Each $F$ uses only moments
through order $l$, obtained by multiplying the truncated series
$\prod_j\cosh(v_j z)$ through degree $l$ and multiplying each
coefficient by the corresponding factorial. These are polynomial
operations on the entries. The observations still use only even
averages through degree $l$, as the signs and pairings are common
across all rows.

After $\log_2 N=O(\log(2x))$ rounds the final common sign is
irrelevant by evenness. The total factor is at most
$(1+x^{-2})^{\log_2 N}=1+o(1)$, so the initial bound below $0.8$
still gives a sum below one. In particular the degree-$2p$ version
has polynomial work including the permutation search.

## Lowering the leading degree

In fact the same depth and polynomial work suffice at degree
$$
                    x+O(\sqrt{x\ln x}).
$$
Only the last potential $G$ changes. The reduction rounds have
degree $o(x)$. The idea is to approximate the **square root** of
an exponential by a short polynomial in Gaussian $L^2$. Integrating
its square four times lets us move from Gaussian to sign inputs.

Put $\sigma=\sqrt{1+2x^{-11}}$, $\tau=(T-2x^{-7})/\sigma$,
$\lambda=\tau/2$ and $\mu=\lambda^2=x/2-o(1)$. We construct a
nonnegative even polynomial $Q$, increasing on the positive axis,
such that $Q^{(4)}\ge0$ and for a standard Gaussian $Y$,
$$
              \frac{\mathbb E Q(Y)}{Q(\tau)}
                         \le(2+o(1))e^{-x}.                       \tag{7}
$$
Then use $G(y)=Q(y/\sigma)/Q(\tau)$ in the pairing procedure.

To see why (7) suffices, for any fixed $z$ the function
$h(t)=(Q(z+\sqrt t)+Q(z-\sqrt t))/2$ is convex for $t\ge0$.
Indeed
$$
         h'(t)=\tfrac14\int_{-1}^1 Q''(z+u\sqrt t)\,du
$$
is nondecreasing by pairing $u$ with $-u$ and using convexity of
$Q''$. Jensen's inequality at $t=c^2Y^2$ shows that replacing a
fair sign times $c$ by an independent Gaussian times $c$ can only
increase the expected $Q$. Replace one sign at a time. For a sum
with coefficient norm at most one the result is at most
$\mathbb E Q(Y)$ by monotonicity in absolute value. In the last
signs argument the independent coefficients divided by $\sigma$
meet this norm bound. Conditioning on equal signs in heavy buckets
again costs at most $2^{D_h(H_i)}$ by nonnegativity. Thus by (1)
the starting total potential is at most
$md(1+1/x)(2+o(1))e^{-x}=1/2+o(1)$. For $h=0$ no conditioning is
needed. A final total below one rules out retained responses of
modulus at least $T-2x^{-7}$, as required.

### The polynomial and its error

Use the polynomials $H_j(y)$ defined by
$$
            \exp(ty-t^2/2)=\sum_{j\ge0}H_j(y)t^j/j!.
$$
Write $f(y)=\exp(\lambda y-\mu/2)$, take
$k=\lceil\mu+20\sqrt{x\ln x}\rceil$ and put
$P(y)=\sum_{j=0}^k H_j(y)\lambda^j/j!$. In Gaussian $L^2$,
$$
  \|f-P\|_2^2=e^\mu-\sum_{j=0}^k\mu^j/j!
             =e^\mu\Pr\{\mathrm{Poisson}(\mu)>k\}.
$$
Indeed the expected product of two generating functions at $t,u$
is $e^{tu}$, giving orthogonality with squared norms $j!$ and
$\mathbb E f(Y)H_j(Y)=\lambda^j$. For $s=k-\mu$ the Poisson tail
is at most $\exp(-s^2/(2(\mu+s)))$, by exponential Markov at
$\ln(1+s/\mu)$ and integrating $\ln(1+t/\mu)\ge t/(\mu+s)$ on
$[0,s]$. In particular $\|f-P\|_2\le x^{-20}e^{\mu/2}$ for large
$x$. Cauchy–Schwarz gives
$$
    \mathbb E|P(Y)^2-f(Y)^2|\le2x^{-20}e^\mu .                     \tag{8}
$$

Let $R(y)=(P(y)^2+P(-y)^2)/2$. Set
$$
           Q(y)=\frac{\tau^4}{6}\int_0^y (y-a)^3 R(a)\,da .
$$
This is an even polynomial of degree at most $2k+4$ with the
required shape, since $R\ge0$ and $Q^{(4)}=\tau^4 R$. The same
construction using $f$ gives $R_\infty(a)=e^{-\mu}\cosh(\tau a)$
and
$$
          Q_\infty(y)=e^{-\mu}
                     \big(\cosh(\tau y)-1-\tau^2 y^2/2\big).
$$
In particular $\mathbb E Q_\infty(Y)=(1+o(1))e^\mu$ and
$Q_\infty(\tau)=(1/2+o(1))e^{3\mu}$.

For the error in the expectation, let $\varphi$ be the Gaussian
density. For $a\ge0$,
$$
 \int_a^\infty (y-a)^3\varphi(y)\,dy
   \le\varphi(a)\int_0^\infty v^3 e^{-v^2/2}\,dv=2\varphi(a).
$$
Use evenness, interchange the integrals and apply (8) to the
symmetrized error $R-R_\infty$. This bounds the expected absolute
error by $O(\tau^4 x^{-20}e^\mu)=o(e^\mu)$. For the point value
at $\tau$, bound $(\tau-a)^3\le\tau^3$ and
$1/\varphi(a)\le\sqrt{2\pi}e^{\tau^2/2}$ on $[0,\tau]$. The
error is $O(\tau^7 x^{-20}e^{3\mu})=o(e^{3\mu})$. Taking the ratio
proves (7) since $2\mu=x-o(1)$. All polynomial coefficients can
be formed using the truncated generating series and termwise
integration. This proves the improved degree bound without a claim
that its leading constant is optimal.
