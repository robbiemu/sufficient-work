# A fixed-order obstruction with the skew reflection

Assume the [all-circle premise of Eriksson v1, Theorem 1](phase.md#what-is-conditional).
Then the fixed-order peak obstruction at the
[Fourier endpoints](phase.md#put-two-endpoints-on-each-fourier-circle)
can retain the skew reflection and the all-circle rate. It works in
**every sufficiently large dimension**, including powers of two.

Precisely, let $N=d$ for odd $d$ and $N=d-1$ for even $d$, and
$n=(N-1)/2$. Write $\eta=\exp(-c\sqrt{\ln\ln d})$ with a fixed
$c>0$ small enough that the premise gives error at most $\eta$ after
padding. There is a sign word $a$ on $-n,\ldots,n$ with
$a_{-j}=(-1)^j a_j$, padded at $d/2$ by an extra sign for even $d$.
It has normalized all-circle radial error $O(\eta)$, including after
removing the padding and normalizing by $\sqrt N$. Its sampled error
$\epsilon$ satisfies $18\eta\le\epsilon\le22\eta$. There is a
zero-one vector $x$ with $\lceil(\ln d)^2\rceil$ ones such that for
every $\epsilon\le e\le2\epsilon$, some endpoint signs of constant
discrepancy give a real orthogonal circulant $Q$ with
$$
 \max_j|\sqrt d\,Q_{j0}-a_j|=O(\sqrt\eta),\qquad
 \min_{s\in\{\pm1\}^d}\|Q\operatorname{diag}(s)x\|_\infty
 \ge (1+2\sqrt\eta)\sqrt{2\ln(4d)}\,\|x\|_2/\sqrt d .
$$
The $O(\eta)$ bound fits the original form with a smaller positive
rate constant. This is an existence statement about possible endpoint
choices on **modified** words satisfying the premise. It gives no
counterexample to a specific deterministic procedure for choosing words
or balancing signs. The [unconditional result](endpoints.md) needs
only sampled flatness and gives a sharper entry scale along a subsequence.
Neither result concerns an exact sign Hadamard as required by
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Separate the DC mode

Use the unitary DFT $F_{\ell j}=d^{-1/2}\omega^{\ell j}$ with
$\omega=\exp(-2\pi i/d)$. Call DC and, for even $d$, the Nyquist
mode real. Write $L=\ln d$. For every fixed $b>0$ we have
$L^{-b}=o(\eta)$.

Start with an asserted skew word, augmented at $d/2$ if needed.
The extra sign changes normalized moduli by $O(d^{-1/2})$ including
the change of normalization. Let $\sigma$ be the sign of its DC sum.
Among nonzero even positions of the centered word there are
$M=d/4+O(\sqrt d)$ entries of sign $-\sigma$, since the odd pairs
cancel in the sum. Flip these eligible entries in reflected pairs,
independently across pairs with probability $10\eta\sqrt d/M$.
The expected increase in the normalized DC magnitude is $20\eta$.

At any nonreal mode the expected perturbation has magnitude at most
$(2/\pi+o(1))20\eta$. Indeed the character sum over eligible positions
is half the difference of the sum over nonzero even positions and
$\sigma$ times the sign-weighted sum there. The former has magnitude
at most $1+1/\sin(\pi/d)$ by the geometric sum with ratio
$\omega^{2\ell}\ne1$. The latter is $O(\sqrt d)$ by taking the even
part of the original all-circle polynomial at $z=\omega^\ell$ and
removing its center. Divide by $M$ to obtain the ratio.

All sampled perturbations differ from their means by $o(\eta)$
simultaneously with probability $1-o(1)$. Bernstein's inequality on
real and imaginary parts gives this using summands bounded by
$4/\sqrt d$, variance sum $O(\eta/\sqrt d)$ and a union bound.
The absolute change at DC bounds the change everywhere on the circle
because all flips have the same direction. Fix an outcome with these
properties, writing $a^0$ for the new word and $\Lambda^0=Fa^0$.
Its DC deviation is between $(19-o(1))\eta$ and $(21+o(1))\eta$,
all-circle deviation at most $(21+o(1))\eta$, and nonreal sampled
deviations below $14\eta$ for large $d$.

## Where to change the signs

Define the real vector
$$
 B=\frac1{\sqrt d}F^*(\Lambda^0/\overline{\Lambda^0}).
$$
Frequency products and quotients are pointwise. This is the first
column of the squared polar circulant for $a^0$. It has norm one and
$$
 B_0=\frac1d\sum_\ell(\Lambda^0_\ell)^2+O(\eta)
     =\frac1d\sum_j a^0_j a^0_{-j}+O(\eta)=O(\eta).
$$
The last sum before division is bounded by two using the reflection
and the possible extra position. We will plant translated patterns
where the large coefficients of $B$ cannot interfere.

Put $k=\lceil L^2\rceil$,
$R=\{r:|B_r|>L^{-5}\}\cup\{0\}$ and $\mathcal D=R-R$ in
$\mathbb Z/d$. Then $|R|\le1+L^{10}$ and $|\mathcal D|=O(L^{20})$.
Choose $k$ distinct offsets $P\subset[0,\lfloor L^{24}\rfloor]$
whose nonzero pairwise differences avoid $\mathcal D$. At each
greedy step at most $k|\mathcal D|$ offsets are forbidden.

Consider starts $u=1,\ldots,n-\max P$ and blocks $u+P$. Exclude a
start if two positions of its block, possibly equal, have sum in
$\mathcal D$. Each equation $2u+p+p'=r$ modulo $d$ excludes at most
two starts, so $O(L^{24})$ are excluded. Join two remaining starts
if a difference or sum across their blocks belongs to $\mathcal D$.
The maximum degree $D$ is at most $2k^2|\mathcal D|=O(L^{24})$.
For any independent set of starts, the blocks are disjoint. In their
union $S$ the larger set $S^\pm=S\cup(-S)$ has all differences
between distinct positions outside $\mathcal D$. In particular, for
each output $p$ at most one $j\in S^\pm$ satisfies $p+j\in R$.
For $p\in S$ that one is $j=-p$.

### Choose many blocks without spoiling the polynomial

Write $\rho=\exp(-\eta L)$, smaller than any inverse power of $L$
and equal to $d^{-o(1)}$. Propose each remaining start independently
with probability $\rho$. Accept a proposed start if none of its
neighbors was proposed and an independent coin of success probability
$(1-\rho)^{D-\deg u}$ succeeds. Every start has the same acceptance
probability $\pi=\rho(1-\rho)^D\sim\rho$. The accepted starts are
independent in the graph. Their indicators use disjoint random
variables for starts at graph distance greater than two.

There is a choice with all three properties below. Throughout, a
bound written $o(L^{-b})$ for every fixed $b>0$ follows from a
fixed polynomial in $L$ times $\sqrt\rho+d^{-1/2}$.

1. There are $\Theta(\rho d)$ accepted starts and
   $|S|=O(k\rho d)$.
2. The polynomial deleted on $S^\pm$ satisfies
   $$
    \sup_{|z|=1}\frac1{\sqrt d}
         \left|\sum_{j\in S^\pm}a^0_j z^j\right|=o(L^{-b})
         \quad\text{for every fixed } b>0. \tag{1}
   $$
3. Set $B'_r=B_r$ off $R$ and zero on $R$. Then
   $$
    \max_p\sum_{j\in S^\pm}|B'_{p+j}|^2=O(L^{-7}). \tag{2}
   $$

For the first two properties, color the graph in which starts at
distance one or two are joined. Greedy coloring uses
$O((1+D)^2)$ colors. Indicators within each color are mutually
independent. For any fixed weights of magnitude at most one the
weighted sum of indicators differs from its mean by
$O((1+D)^2(\sqrt{d\rho L}+L))$ with failure probability $O(d^{-6})$,
by Bernstein's inequality within each color and addition, with a
sufficiently large absolute constant. This proves the count.
For the polynomial use a block and its reflection divided by $2k$
as a weight, then restore $2k/\sqrt d$. Each positive position
would be counted $k$ times over all starts except for $O(L^{24})$
positions near the ends and the missing contributions of $O(L^{24})$
excluded starts. Thus the normalized expected polynomial is $\pi k$
times the normalized polynomial of $a^0$ up to
$O(\pi k L^{24}/\sqrt d)$, allowing also for position zero and
the extra sign. This proves (1) on a grid of $d^3$ equally spaced
angles by a union bound. The derivative of a normalized polynomial
with coefficients bounded by one before normalization is
$O(d^{3/2})$ in angle, so the grid suffices.

For (2) bound the sum by using all proposals. For fixed $p$ each
start contributes a nonnegative weight at most $2kL^{-10}$, and the
weights sum to at most $2k$ over all starts by $\|B'\|_2\le1$.
Bernstein's inequality gives a simultaneous bound
$O(k\rho+kL^{-10}L)$ by a union bound, proving (2). Fix such a
choice of blocks.

## The covering signs and their opposite reflection

For $j\in S$ put $r_j=(-1)^j$ and draw independent fair signs $b_j$.
Replace $a^0_j,a^0_{-j}$ by $b_j,r_jb_j$ to obtain $a$. With
probability $1-o(1)$ every assignment $s'\in\{\pm1\}^{P}$ has
some accepted start $u$ with
$$
 \sum_{p\in P} b_{u+p}s'_p\ge
       (1-\sqrt\eta)\sqrt{2k\ln(4d)}. \tag{3}
$$
The [single binomial term estimate](endpoints.md#a-supply-of-blocks-covering-the-masks)
gives probability at least
$c_0 L^{-1}d^{-1}\exp((2\sqrt\eta-\eta)L)$ on each block for one
assignment. Blocks are disjoint and their count is $\Theta(\rho d)$.
The expected number of successes grows faster than $L^2$, so the
union of failure events over $2^k$ assignments has probability $o(1)$.

Let $\Phi=F(\mathbf1_{S^\pm}a^0)$ and $\Psi=F(\mathbf1_{S^\pm}a)$,
so $\Lambda=Fa=\Lambda^0-\Phi+\Psi$. Define a real vector $h$ on
$S^\pm$, zero elsewhere, by
$$
 c_j=(1+r_j B_0)^{-1},\qquad
 h_j=c_j b_j,\quad h_{-j}=-r_j c_j b_j\qquad(j\in S),
 \qquad W=Fh.
$$
The opposite reflection in $h$ will cancel the repeated-index terms
below. The $c_j$ are bounded by two. With probability $1-o(1)$ the
normalized polynomials for both $\Psi$ and $W$ are $o(L^{-b})$ on
the entire circle for every fixed $b>0$. Use Hoeffding's inequality
on the same grid, with the sum of squared coefficients of independent
signs $O(|S|/d)$, and interpolate as in (1). Together with (1) this
gives the claimed all-circle and sampled errors for $a$, with nonreal
deviations at most $15\eta$.

## An allowable direction at each frequency

Use the frequency vector
$$
 G=\Lambda\left(W/\Lambda^0-\overline W/\overline{\Lambda^0}\right).
$$
This is an imaginary multiple of $\Lambda$ in each coordinate and
zero at the real modes. The denominator uses the word **before**
planting. We claim that with probability $1-o(1)$,
$$
 \|F^*G\|_\infty=O(1),\qquad
 (F^*G)_j=b_j+O(L^{-3})\quad (j\in S). \tag{4}
$$

Expand the leading $\Lambda$. The term with $\Lambda^0$ gives
$$
 h_p-\sum_{j\in S^\pm} B_{p+j}h_j
$$
at output $p$. The part with $B'$ in the sum is $O(L^{-3})$
simultaneously by (2), Hoeffding's inequality and a union bound,
pairing the coefficients for $j,-j$ first. The remaining sum uses
at most one position. On $S$ we obtain exactly
$h_p-B_0 h_{-p}=b_p$ before the $B'$ error. The term with $-\Phi$
is linear in the independent signs with row norms
$O(\|\Phi\|_\infty)$ by unitarity, the bounded $c_j$ and
$|\Lambda^0_\ell|\ge1/2$. Its maximum magnitude is $o(L^{-3})$
by (1) and Hoeffding's inequality.

For the term with $\Psi$, consider either
$F^*(\Psi W/\Lambda^0)$ or
$F^*(\Psi\overline W/\overline{\Lambda^0})$. Write $V$ for the
reciprocal frequency vector in that expression and $v=F^*V/\sqrt d$,
so $\|v\|_2\le2$. At output $p$ the expression is
$\sum_{i,j\in S} C_{ij} b_i b_j$. Indeed it is $1/\sqrt d$ times
the circular convolution of $v$, the planted sign vector supported
on $S^\pm$, and $h$ or its reversal. Each $C_{ij}$ is a sum of
four terms $v_{p\pm i\pm j}/\sqrt d$ with factors bounded by two.
Thus $\|C\|_F^2=O(|S|/d)$ by summing first over $j$.

On the diagonal $i=j$ the terms involving $v_p$ cancel. With $h$
their combined factor is $c_j(-r_j+r_j)$ and with its reversal
it is $c_j(1-r_j^2)$. The remaining terms involve $v_{p\pm2j}$.
Since doubling is injective on $1,\ldots,n$, Cauchy–Schwarz gives
$|\operatorname{tr} C|=O(\sqrt{|S|/d})$.

For clarity, the off-diagonal sum has $L^q$ norm at most
$C_1 q\|C\|_F$ for $q\ge2$. Independently partition the indices
into two sets $I,J$ by fair coins. The sum is four times the
partition average of the sum over $i\in I,j\in J$. For a fixed
partition condition on the $J$ signs and use the scalar sign moment
bound $C_2\sqrt q$ times the coefficient norm, obtained by
integrating the sign tail. Take the $L^q$ norm over the $J$ signs,
using the triangle inequality in $L^{q/2}$ on the sum of squares
and the scalar bound again on each row. Averaging over partitions
proves the estimate. Taking $q=\lceil 4L\rceil$ and applying
Markov's inequality at $\exp(1)$ times that bound gives
$O(L\sqrt{|S|/d})=o(L^{-3})$ simultaneously by a union bound.
This proves (4). Fix signs satisfying (3), (4) and the polynomial
estimates.

## Return to endpoints

For any allowed $e$, let $w_\ell=\sqrt{1-|\Lambda_\ell|^2/(1+e)^2}$.
The nonreal modes all have $w_\ell=\Theta(\sqrt\eta)$ by the gap
above. Set $\delta=4\sqrt\eta$. In the
[endpoint formula](phase.md#put-two-endpoints-on-each-fourier-circle)
use temporary fractional signs
$$
 t_\ell=\frac{2\delta|\Lambda_\ell|}{w_\ell}
              \operatorname{Im}(W_\ell/\Lambda^0_\ell)
$$
on one representative of each nonreal pair. These are $o(1)$ in
magnitude. With conjugate mates they add exactly $\delta G$ to
$\Lambda/(1+e)$ at the nonreal modes. The two possible real-mode
adjustments cost $O(d^{-1/2})$ in the first column scaled by $\sqrt d$.
Hence the scaled column equals $a/(1+e)+\delta F^*G+O(d^{-1/2})$
entrywise.

Apply the [rounding lemma](endpoints.md#round-much-more-accurately-on-the-selected-blocks)
to the phase matrix $A$ with $S$ marked. Here $|S|\le2d L^{-12}$,
so the discrepancy change is $O(1)$ everywhere and $O(L^{-5})$ on
$S$. The starting discrepancy is bounded by (4) since the correction
is $4\sqrt e\,At/(1+e)=\delta F^*G$. This gives unit multipliers,
exact orthogonality and the stated relative entry bound. On $S$ the
scaled column is
$$
 \sqrt d\,Q_{j0}=\big((1+e)^{-1}+\delta\big)b_j+
                    O(\sqrt\eta\,L^{-3}+d^{-1/2}).
$$
Set $x_{-p}=1$ for $p\in P$ and use zero elsewhere. In (3)
take $s'_p=s_{-p}$. The resulting output $u$ sums precisely the
indicated block. The peak divided by $\sqrt{2k\ln(4d)/d}$ is at least
$$
 \big((1+e)^{-1}+4\sqrt\eta\big)(1-\sqrt\eta)
 -O\left(\sqrt L\,(\sqrt\eta\,L^{-3}+d^{-1/2})\right)
 =1+(3+o(1))\sqrt\eta.
$$
The input order matters. A permutation can move this support away
from the pattern used in (3).
