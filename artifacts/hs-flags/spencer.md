# A shared mask throughout a ball around a fast sign predictor

Let $B$ be an order-$n$ **sign matrix** with a supplied linear circuit.
Charge $\widetilde O(n)$ for obtaining it, including all reads, constants,
wires and outputs. Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement)
and [transposed circuit evaluation](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes)
on packed inputs. Let $m,K\ge1$ be integers at most polylogarithmic in
$2n$. For a bank of $m$ unit vectors $u_i$, put $M_i=\sqrt n\|u_i\|_\infty$.
Normalize nonzero inputs and omit zero inputs in the usual way.

**Result.** In deterministic $\widetilde O(mn)$ charged work choose one
$s\in\{-1,1\}^n$ such that for **every** raw sign Hadamard $A$ at Hamming
distance at most $nK$ from $B$,
$$
             \|A\operatorname{diag}(s)u_i\|_\infty
                  \le 2^{19}K M_i\sqrt{\ln(2m)}.                    \tag{1}
$$
The mask uses only the predictor, the bank and the bounds. There are
**no additional probes of $A$**. The predictor can be nonorthogonal.
The constants serve to state an explicit sufficient condition.

For flat inputs ($M_i=1$), this gives the [sharp HS guarantee](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
through radius $c n\sqrt{\ln(4mn)/\ln(2m)}$ for an absolute $c>0$ at
sufficiently large orders. Take $K$ to be a positive integer upper bound
on the radius divided by $n$, rounded up. For $m=1$ the order of this
radius is best possible uniformly in the predictor, by the
[Walsh upper bound](../kh-sprint-2026-12-19/h1/cube.md). The earlier
[Spencer argument](../kh-sprint-2026-12-19/h1/majority.md#a-sufficient-condition-using-a-single-candidate)
already gives existence for a Hadamard center on one flat input. Here
the mask is constructed, and the same proof handles the additional
quadratic error of the predictor.

## Why a quadratic estimate belongs in a signing problem

Put $R=(B^\top B-nI)/2$. If any such $A$ exists, writing $D=(B-A)/2$
gives
$$
 \|D\|_F^2\le nK,\qquad \|B\|_{\rm op}\le3\sqrt{nK},\qquad
 \|R\|_F\le4nK .
$$
Use $R=A^\top D+D^\top A+2D^\top D$. As in the
[scalar correction](orthogonal.md#a-sampled-action-on-all-sufficiently-accurate-rows),
each absolute row sum of $AB^\top/n=I+2AD^\top/n$ is at most $1+2K$.
From $A=(AB^\top/n)B-2AR/n$ it follows that
$$
 \frac{\|Az\|_\infty}{\sqrt n}
    \le (1+2K)\frac{\|Bz\|_\infty}{\sqrt n}+\frac2n\|Rz\|_2 .        \tag{2}
$$
For instance, take Walsh of order four and reverse the first two entries
of its all-positive row to make $B$. For $z=\mathbf1$ we have $Bz=0$,
$Rz=-2z$, and both sides of (2) equal two.

Round $u_i/\|u_i\|_\infty$ toward zero on the grid of spacing $1/n$,
and form diagonal matrices $D_i$ from these rounded vectors. Set
$$
 H_i=BD_i/\sqrt n,\qquad E_i=RD_i/(4nK),\qquad
 H=\begin{bmatrix}H_1\\ \vdots\\ H_m\end{bmatrix},\qquad \Lambda=9mK .
$$
Here is the **signing lemma** we prove below. It uses just these bounds
on $H$ and the $n$-by-$n$ matrices $E_i$,
$$
 |H_{rj}|\le1/\sqrt n,\qquad \|H\|_{\rm op}^2\le\Lambda,\qquad
                    \|E_i\|_F\le1 .                                \tag{3}
$$
Assume $\Lambda\ge1$ is a polylogarithmic integer, $\sqrt n H,E_i$ have
known common denominators of polylogarithmic bit length and all the
matrices have charged near-linear circuits as above. Then in deterministic
$\widetilde O(mn)$ work one can attain
$$
        \|Hs\|_\infty\le 2^{15}\sqrt{\ln(2m)},\qquad
        \|E_i s\|_2\le 2^{15}\sqrt{\ln(2m)}\quad(1\le i\le m).       \tag{4}
$$
In particular for flat inputs the second estimate gives
$\|R\operatorname{diag}(s)u_i\|_2^2=O(nK^2\ln(2m))$ simultaneously.
If only the Spencer bound for a fast Hadamard is needed one may set
all $E_i=0$.

One can check $\|R\|_F\le4nK$ by the packed squared norms below.
If it fails, the ball contains no Hadamard and any mask suffices.
Otherwise $\|B\|_{\rm op}^2\le n+2\|R\|_F\le9nK$.
Our matrices satisfy (3) and the representation assumptions. Apply
(2) to $z=D_i s$, add at most $1/\sqrt n$ for the rounding in the
left side and multiply by $M_i$. This proves (1) using (4). The argument
requires no choice of a nearest $A$.

## Directions with one signed quadratic score

Write $L=\lceil\ln(1024mn)\rceil$ and $D_*=10^6 L^5$. We use the
[capped merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
with two observations about its interface.

Let $P$ be a real $n$-by-$n$ matrix. Given a stack of at most
$(3m+5)n$ rows $a$ of length $n$, we can find signs $\xi$ with
$$
 |a\xi|\le D_*\|a\|_2\quad\text{for all rows},\qquad
      Q(P\xi)\le \mathbb E Q(P\varepsilon)                         \tag{5}
$$
for one quadratic form $Q$ provided $Q(P\xi)$ is a linear combination
of the squares $(a\xi)^2$ in the stack. Here $\varepsilon$ denotes
independent fair signs, used only for the comparison. Coefficients of
the combination can have **either sign**. Each matrix of rows in the
stack must have a near-linear circuit and, after removing a known
common real scale, rational entries with common denominator and
numerators of polylogarithmic bit length. We use polylogarithmically
many such matrices. All costs in (5) are $\widetilde O(mn)$.

Here are details of the operation and its cost.

* Find all squared row norms after removing scales. Round the nonzero
  norms up to powers of two within a factor two, divide each row by
  its rounded norm and absorb the scales into the quadratic weights.
  In these coordinates each row has norm at most one. Zero rows may
  be dropped.
* The required arithmetic operation, including the initial norm
  calculation, returns for each row the sum over a common list of
  disjoint blocks of a polynomial of its signed block sums. Clear
  denominators, pack one [Chinese remainder idempotent](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding)
  per row, and multiply the stack transpose by this vector. For each
  required power, take the signed block sums of the resulting vector,
  raise each to the power and sum before decoding **one integer**.
  For integer entries of magnitude at most $J$ and degree $d$, prime
  powers exceeding $2n(nJ)^d$ suffice, increasing $J$ to at least one.
  The inputs to the powers have $\widetilde O(mn)$ bits, and so does
  the final sum when $d,\log(2J)$ are polylogarithmic. The product
  and remainder trees in the cited construction charge the setup,
  root division and all decodings. Divide by the appropriate power of
  the common denominator and combine the resulting powers rowwise.
  Dyadic row rescaling preserves the bit bounds. The computation
  requires no rounding or digit access inside the circuit.
* For clarity, in the merge take $\eta_0=1/(10^4 L^4)$,
  $D_0=16L/\eta_0$, $C_0=4D_0^2$ and
  $f(y)=\eta_0[1-(1-y^2/C_0)^{C_0/\eta_0}]$.
  In a balanced tree from singletons keep $\sum f(y)\le2$ in each
  row over the current block sums. For siblings $x,y$, the mean
  of $f(x\pm y)$ is at most $f(x)+f(y)$ by concavity in the square
  and subadditivity. The half-differences form rows of $\ell_1$ norm
  at most two and squared $\ell_2$ norm at most $\eta_0$. The
  [rough-signing lemma](../kh-sprint-2026-12-19/h1/walk_all.md#2-rough-signing-from-subset-sums)
  gives relative signs making their signed sums at most $1/(2L)$
  in absolute value. It needs polylogarithmically many common subset
  sums of these half-differences, each given by the two polynomial
  queries for the two choices of sibling signs. The cited lemma uses
  the number of rows only in the logarithm and linear work, both
  covered by our $L$ and stack size.
* The initial capped sum is at most one and the height at most $2L$.
  To check the polynomial range, the total excess
  $\sum (|y|-1)_+$ starts at zero. Either merge increases it by at
  most $4/\eta_0$ per level. Indeed a pair increases it by at most one,
  and only when a child has magnitude greater than $1/2$, costing at
  least $\eta_0/2$ in the previous capped sum. Thus both proposals
  have magnitude at most $1+8L/\eta_0\le D_0$. All concavity and cap
  statements apply on this range.
* Globally reversing all relative signs preserves the half-difference
  bounds. The average of the two resulting **uncapped** quadratic
  scores over the new blocks is exactly the old score, since the
  cross terms cancel. Keep the smaller one using the degree-two
  queries. This is the only use of the weights. Initially the score
  is $\mathbb E Q(P\varepsilon)$ by the singleton expansion. The root
  proves (5) since $2D_0\le D_*$. One can still reverse $\xi$ globally
  to make any one additional linear functional nonpositive.

Here is the rough-signing argument for the stack sizes used above.
Let $c$ be the half-difference array. Take a prime $q$ between
$P_0=\lceil\log_2(8n+1)\rceil/\eta_0$ and $2P_0$ by trial division.
For each column label write its bits as polynomial coefficients over
$\mathbb F_q$. Use evaluations at the $q$ field elements as $q$ maps
to $q$ bins. Two distinct labels collide in at most an $\eta_0$
fraction of the maps by the polynomial root bound.

Start the relative signs at $z=0$ and cycle through the maps for
$12Lq^2$ steps. At one step add a common $\pm1/q$ within each bin
to coordinates still strictly between $-1$ and $1$. Freeze endpoints.
For row $r$ accumulate $V_r$ by adding the sum of squares of its
live bin sums divided by $q^2$. With $\omega=4L^2$ take the potential
$$
 \sum_{r,\pm}\exp\big(\pm\omega(cz)_r-\omega^2V_r/2\big)
             +(1-q^{-2})^{-s}\sum_j(1-z_j^2)
$$
after $s$ steps. Independent fair bin signs do not increase the
conditional mean, by the cosh bound and the expected decrease of
$1/q^2$ at a live coordinate. Choose the signs successively by
conditional expectations using the computed bin sums, remaining
cosh factors and the separable last sum. The number of steps, bins
and subset queries is polylogarithmic. All other work is linear in
the stack dimensions up to log powers. Initially the potential is
at most $e^L$. A final live coordinate would contribute at least
$e^{12L}/q>e^L$. Even with freezing, absolute cross terms in the
bin squares give
$V_r\le12L(\|c_r\|_2^2+\eta_0\|c_r\|_1^2)\le60L\eta_0$.
The exponentials now give
$|(cz)_r|\le L/\omega+\omega V_r/2<1/(2L)$, as required.

## Two costs of motion

We prove (4) by moving a vector $x$ from zero through the cube. One
cost controls the increments of $Hx$ separately in each phase. A
second cost, kept throughout all phases, controls $E_i x$. We give
the latter first because a column of $E_i$ can carry almost all its
squared norm.

Put
$$
 w_{ij}=\|E_i e_j\|_2^2,\quad q_i(x)=\sum_j w_{ij}x_j^2,\quad
 \tau=\sqrt{\ln(2m)},\quad b=16\tau^2,\quad
 F_i(x)=e^{-bq_i(x)}\cosh(\tau\|E_i x\|_2),\quad
 F(x)=m^{-1}\sum_i F_i(x).
$$
The discount charges the actual movement of coordinates carrying
the energy. Each $\sum_j w_{ij}\le1$. We will keep $F\le5$.

Let $\eta=1/(2^{16}(m+1)D_*^2)$ and take $h$ to be the largest dyadic
power at most $\eta/(128bD_*L)$. A step adds $h g$, with
$\|g\|_\infty,\|E_i g\|_2\le D_*$. For one $i$ abbreviate
$$
 d=\sum_j w_{ij}x_jg_j,\qquad t=\sum_j w_{ij}g_j^2,\qquad
 v=\|E_i g\|_2 .
$$
We have the upper estimate
$$
 F_i(x+hg)\le F_i(x)+h\,D_g F_i(x)+h^2 F_i(x) Q_i(g),\qquad
 Q_i(g)=4\tau^2 v^2-(b/2)t+12b^2d^2.                              \tag{6}
$$
Indeed $\rho(z)=\cosh(\tau\|z\|_2)$ has gradient norm at most
$\tau\rho$ and Hessian at most $\tau^2\rho I$, including at zero.
For the tangential eigenvalue use $\sinh u\le u\cosh u$ for $u\ge0$.
Thus $\rho(E_i(x+hg))/\rho(E_i x)\le1+h\psi+h^2\tau^2 v^2$,
where $\psi$ is the relative directional derivative and
$|\psi|\le\tau v$. The other ratio is $e^u$ with
$u=-2bh d-bh^2t$. Here $h\tau v,bh|d|,bh^2t\le1/32$.
Use $e^u\le1+u+u^2$, $|e^u-1|\le2|u|$ and $e^u\le2$.
In the product, $u^2/h^2\le8b^2d^2+2b^2h^2t^2$ and the cross
term costs at most $4b|\psi d|+2bh|\psi|t$ after division by $h^2$.
Use $4b|\psi d|\le2\tau^2v^2+2b^2d^2$ to obtain (6).

## A phase and its filtered direction

Freeze a coordinate when $|x_j|\ge1-\eta$ until final rounding.
Start phase $\ell=0,1,\ldots$ with $k$ live coordinates $S$. End
when at most $k/2$ are live, so $k\le n2^{-\ell}$. If at phase start
$k\le\lceil 2^{14}m b\rceil$, skip to final rounding. Take
$$
 p=(1+\ell)^{-2},\qquad \sigma=\sqrt{k/n},\qquad
 \lambda=\ln(2mn/k),\qquad \theta=\sqrt{p\lambda}/\sigma .
$$
In this phase temporarily set aside all $j$ with
$\sum_i w_{ij}>8m/k$. They number less than $k/8$. Let $U$ consist
of the other still live coordinates, updated each step. While moving,
$$
  |U|>3k/8,\qquad w_{ij}\le w_*:=8m/k\le 1/(96 b)\quad(j\in U).
$$
Coordinates set aside can participate in subsequent phases.

Let $x^0$ be the phase start, $y=H(x-x^0)$ and $s$ the number
of steps so far in this phase. Use
$$
 \Phi(y)=\frac1{mn}\sum_r\cosh(\theta y_r),\qquad
 \alpha=e^{-h^2p\lambda},\qquad
 V_s=F(x)+p\left(\alpha^s\Phi(y)+1-\frac1k\sum_{j\in S}x_j^2\right).
                                                                    \tag{7}
$$
Mark a row hot when $|y_r|\ge T=200\sigma\sqrt{\lambda/p}$.
For a **small phase**, meaning $\sigma\le h/(1024D_*L^4)$, use
$\Phi=0$ and no hot rows instead. We can afford all the increments
then, and this cutoff bounds the degree of the following filter.

Write $J$ for the hot rows and $P_U$ for the coordinate projector.
Set $P=P_U$ if $J$ is empty. Otherwise put
$$
 N=\left\lceil\Lambda(64D_* /(ph\sigma))^2\right\rceil,\qquad
 M=P_U H_J^\top H_J P_U/\Lambda,\qquad P=P_U(I-M)^N .
$$
This symmetric contraction is the identity on the kernel of $H_J$
inside $U$. In particular,
$$
  \operatorname{tr} P^2\ge |U|-|J|,\qquad
  \|H_J P\|_{\rm op}\le\sqrt{\Lambda/(2N+1)}
                      \le ph\sigma/(64D_*)                           \tag{8}
$$
when the second estimate is needed. Use (3) and
$z(1-z)^{2N}\le1/(2N+1)$ on $[0,1]$. As a small example, take
$H$ normalized Walsh of order four, $\Lambda=1$, $J$ just its
constant row and $U$ two columns. On $U$ the nonzero eigenvalue of
$M$ is $1/2$. At degree three the squared trace
$\operatorname{tr}P^2$ is $1+1/64$ and the marked row norm is
$1/(8\sqrt2)$. Thus suppressing that row leaves one full direction.

Write $z_i$ for the column vector with entries $w_{ij}x_j$.
Use (5) with $g=P\xi$ and the rows of
$$
          P,\quad HP,\quad E_i P,\quad z_i^\top P\quad(1\le i\le m),
$$
where the last expression is a single row per $i$. This gives
$$
 \|g\|_\infty,\ \|E_i g\|_2\le D_*,\quad
 \|Hg\|_\infty\le D_*\sigma,\quad
 \|(Hg)_J\|_\infty\le ph\sigma/64 .                                  \tag{9}
$$
For $E_i$ square and sum the row bounds, using $\|E_i P\|_F\le1$.
Every row of $HP$ has norm at most $\sigma$ because $P$ is a
contraction supported on $U$. The step stays in the cube since
$hD_*\le\eta$.

## Paying for the phase

The step will decrease $V_s$ by at least $p h^2/8$. Verify inductively
that before a step $V_s\le5$ and $s\le40/(ph^2)$. The initial $F$ is
one, and a new phase adds at most $2p$ to the current $F$. The sum
of these additions is less than four. Under these bounds the number
of hot rows satisfies
$$
       |J|\le 10mn\, e^{-120\lambda}/p
             \le pk/(4096 b m)\le k/8 .                            \tag{10}
$$
Indeed a hot term in $\Phi$ costs at least $e^{200\lambda}/(2mn)$,
and the discount is at least $e^{-40\lambda}$. For the second
inequality use $1+\ell\le 2^\ell\le n/k\le e^\lambda$,
$m\le e^\lambda$, $b\le16e^\lambda$ and $e^\lambda\ge2$.

In (6), evaluate the quadratic at $g=P\varepsilon$ and take its
mean over fair signs. The three terms satisfy
$$
 \mathbb E v^2\le\sum_{j\in U}w_{ij},\qquad
 \mathbb E t=\sum_{j\in U}w_{ij}(P^2)_{jj}
               \ge \sum_{j\in U}w_{ij}-w_*|J|,\qquad
 \mathbb E d^2\le w_*\sum_{j\in U}w_{ij}.
$$
The middle estimate uses (8) and nonnegativity of $P_U-P^2$.
Since $4\tau^2-b/2+12b^2w_*\le0$,
$$
             \mathbb E Q_i(P\varepsilon)\le (b/2)w_* |J|
                                            \le p/1024 .            \tag{11}
$$
Thus even if all energy of one $E_i$ is concentrated on a few
columns, the error from suppressing the hot rows is affordable.

For the $\Phi$ part of (7) use the same Taylor bound for cosh as
in (6). The relative quadratic coefficient for row $r$ is
$\theta^2(Hg)_r^2$, since $h\theta D_*\sigma\le1/32$. Its mean
is at most $\theta^2\sigma^2=p\lambda$. Multiplication by the new
discount pays for this because $\alpha(1+h^2p\lambda)\le1$.
For the last part of (7) the quadratic coefficient is
$-p\|g\|_2^2/k$, with mean at most $-p/4$ by (8) and (10).

Use as the **single** score in (5) the sum of these quadratic
coefficients with their current weights, including the updated
discount. Then choose the global orientation making the sum of the
linear terms nonpositive. The bounds (9) hold for this choice.
We used the fair signs only to evaluate quadratic means. They need
not satisfy (9) or the Taylor bounds. It follows that
$$
            V_{s+1}-V_s\le h^2(5p/1024-p/4)\le -p h^2/8 .
$$
Nonnegativity now gives the asserted step bound and completes the
induction. In particular the phase ends with at most half as many
live coordinates.

In a phase using $\Phi$, the step crossing the threshold costs
at most $hD_*\sigma$ in that coordinate. After the last such
crossing the total further drift is at most $40\sigma/64$ by (9).
Hence the phase costs at most $T+2\sigma$ in peak. A small phase
costs at most $40D_*\sigma/(ph)\le40/(1024pL^4)$. Since
$1+\ell\le 2L$, the sum of the latter bounds is below one.

For the other phases put $t=k/n\le2^{-\ell}$. From
$t\ln(1/t)\le\sqrt t$,
$$
 \sigma\sqrt{\lambda/p}\le
       (1+\ell)\left(2^{-\ell/2}\sqrt{\ln(2m)}+2^{-\ell/4}\right).
$$
Summing the two geometric series gives total peak below
$2^{14}\sqrt{\ln(2m)}$ before final rounding. Also $F\le5$ implies
$\|E_i x\|_2\le(b+\ln(10m))/\tau\le 21\sqrt{\ln(2m)}$.

## Finishing the signs

First assign signs to the $k\le\lceil2^{14}mb\rceil$ still live
coordinates. Skip this step if $k=0$. Let $\Delta$ be the change
from these assignments so far. For a vector-valued test $C=E_i$
give it weight $1/m$ and parameter $\gamma=\tau$. For each scalar
row $C$ of $H$ use weight $1/(mn)$ and parameter
$\gamma=\sqrt{(n/k)\ln(2mn)}$. Keep the weighted sum of
$$
 \cosh(\gamma\|C\Delta\|_2)
     \exp\left(-2\gamma^2\sum_{j\ {\rm assigned}}\|Ce_j\|_2^2\right)
$$
at most two. At the next coordinate take the better sign. To see
the guarantee, average with probabilities giving the old value
$x_j$ as the mean sign and use convexity to replace the centered
increment by a difference of two independent such signs. This is
a symmetric mixture of zero and $\pm2$. For any $z,v$ the mean
of $\cosh(\gamma\|z\pm v\|)$ is at most
$\cosh(\gamma\|z\|)\cosh(\gamma\|v\|)$. Indeed the mean increases
with $|\langle z,v\rangle|$ by convexity of cosh in the squared
norm, so take parallel vectors. Now use $\cosh a\le e^{a^2/2}$.
The extra peaks are at most $4\sqrt{\ln(2m)}$ for the $E_i$ norms
and $4\sqrt{(k/n)\ln(2mn)}$ for the scalar tests. The latter is at
most $20\sqrt{\ln(2m)}$ since $k\le 2^{19}m\ln(2m)$ and
$(k/n)\ln(n/k)\le1/e$. Individual columns are available by circuit
evaluation, with only polylogarithmically many such calls.

On the coordinates frozen earlier, write $x_j=s_j(1-2a_j)$ using
the nearer sign $s_j$, so $0\le a_j\le\eta/2$. Use the
[dyadic rounding idea](../hs-transcripts/clip.md#fast-rounding-from-a-loose-selector).
Round $a_j$ down on a dyadic mesh at most $1/(2n)$ and greater than
$1/(4n)$. This changes the vector by at most one in Euclidean norm,
hence all scalar tests and all $E_i$ norms by at most one. Double
the mesh from its first value through one. At current mesh $a$
let $J$ contain the odd multiples. Change $a_j$ on $J$ by either
sign of $a$ to reach the next mesh, staying inside $[0,1]$.

Choose the signs by (5) restricted to $J$, with just the rows of
$H$ and the $E_i$, absorbing $s_j$ into the choices. Choose the
global orientation so
$$
               W=\sum_{j\ {\rm frozen}}
                   (1/n+\textstyle\sum_i w_{ij})a_j
$$
does not increase. Initially $W\le(m+1)\eta/2$. Every scalar row
restricted to $J$ has squared norm at most $W/a$, and every $E_i$
restricted there has squared Frobenius norm at most $W/a$. Thus
the charge in each peak or norm is at most $2D_*\sqrt{a W}$.
Summing through $a=1/2$ costs less than one. This proves (4).

## Work and scope

The column weights $w_{ij}$ require only the packed squared norms
on the transposed matrices. The phase count, reciprocal step size
and step count are polylogarithmic. So is $N$ whenever used, by the
small-phase cutoff. Each product by $P$ takes $O(1+N)$ products
by the given circuits or their transposes, with coordinate masks.
The matrix $M$ is rational with a common denominator of polylogarithmic
bit length because the two factors of $\sqrt n$ cancel. Raising to
degree $N$ retains this property. The coordinates of $x$ through all
the phases likewise have a common denominator of polylogarithmic
bit length, by taking the product over all steps and including $h$.
Thus all stacks for (5), including the last rows in (6), satisfy the
stated bit bounds after removing the common $1/\sqrt n$ from $HP$.
The stack for final dyadic rounding has the original denominators.
Exact real weights and discounts are used **after** unpacking, and
never have to be encoded in a residue. This accounts for all setup,
selector calls, decisions and output in the claimed operation model.
There is no bit-complexity or practical speed claim.

The [sparse Walsh bank](../kh-sprint-2026-12-19/h1/majority.md#sparse-input-minimum-distance-changes-can-destroy-every-common-mask)
shows why (1) depends on the input magnitudes. Even at distance $n$
one sparse input can leave no common mask at the HS threshold.
Nor does this procedure acquire a predictor, find changed entries,
or return exact sums. For a flat bank it can bypass all three tasks
once the predictor is available. For a general bank it remains open
whether one can pay only for the discrepancies that obstruct a mask.
