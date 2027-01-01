# A flat kernel vector from diagonal measurements

Consider the [square-submatrix problem](dense.md#a-sufficient-problem)
with all three additional promises. Write $K=\dim\ker C$ and assume
known polylogarithmic upper bounds $R,G\ge1$. Some subspace $V\subseteq
\ker C$ of dimension $p\ge K/R>0$ has maximum squared coordinate
projection at most $p/s$, and the corresponding bound on the full
kernel is $GK/n$. We need neither dimension as input.

**Result.** There is a deterministic algorithm giving
$$
       \|x\|_\infty\le1,\qquad \|x\|^2\ge \frac{s}{100\ln(4n)},
           \qquad \|Cx\|\le n^{-a} .                               \tag{1}
$$
It uses $\widetilde O(n)$ [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
and polylogarithmically many calls for **the diagonal of the
orthogonal projector onto a kernel**, to additive inverse-polynomial
accuracy per entry. Each call is on a half-by-half submatrix of a
normalized sign Hadamard of order $2N$, $N=\widetilde O(n)$, with the
same types of promises. Each simulated entry costs at most one original
read and polylogarithmic work. All these costs must be paid in the
diagonal routine. We give the precision below.

In particular a deterministic charged near-linear algorithm for those leverage scores
to the requested $N^{-10b}$ accuracy
would suffice for [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
at dyadic widths by [the reduction](dense.md). Finding such an algorithm on raw signs
remains open. We place no polynomial approximation requirement on the
nonzero spectrum, even locally, and no bound on the denominators of
projector entries. The leverage calls use different kernels. Even
knowing every leverage of the original kernel can leave the signs of
the answer undetermined.

The two algorithmic steps are independent. We first give a signing
algorithm for general real arrays with only sums of **squares** on
disjoint signed blocks. We then construct a suitable array implicitly
without knowing the promised $V$. The second step matters when the
allowed losses in (1) are smaller than $R$ or $G$.

## Signing from quadratic measurements

Let $A$ have $n$ rows of norm at most one and $d\le n^2$ columns.
Write $L=\lceil\ln(64n)\rceil$, $\xi=L^{-100}$. In a query specify
a matrix $H$ of disjoint nonempty signed indicator columns on $[d]$.
The answer, to additive error $\xi$ in each coordinate, is
$$
                    \mathcal E(H)=\operatorname{diag}(AHH^\top A^\top).
                                                                    \tag{2}
$$
Each answer is a vector of $n$ scalars. There are no mixed products
between blocks. All errors may be adaptive. We use polylogarithmically
many queries and $\widetilde O(n+d)$ additional work throughout this
section. Statements are for sufficiently large $n$.

For any real weights $w_i$, find signs $z$ with
$$
      \|Az\|_\infty\le D,\qquad
      \sum_i w_i\big((Az)_i^2-\|A_{i,:}\|^2\big)
                         \le 6L\xi\sum_i |w_i|,                    \tag{3}
$$
where $D=1+12L/\eta$, $\eta=1/(10^7 L^4)$. With exact answers the
right side of the second bound can be zero. The point is to replace
the [polynomial in the capped merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
by a piecewise quadratic cap and locate the few places requiring
correction, separately for each row.

### One level of the tree

Pad with zero columns to a power of two, ignoring empty blocks in
queries. Merge siblings of a balanced tree from singletons upwards.
There are at most $3L$ levels. In one row let $x_B$ be the signed
sum in block $B$. Maintain
$$
        \sum_B f(x_B)\le2,\qquad f(x)=\min(x^2,\eta).
$$
The sum starts at most one. For each pair of children $x_j,y_j$
let $p_j=(x_j+y_j)^2$, $m_j=(x_j-y_j)^2$, and
$$
         c_j=\tfrac12\big(\min(p_j,\eta)-\min(m_j,\eta)\big).
$$
At relative sign $\tau_j$ the capped parent value is the average
of the two proposals plus $\tau_jc_j$. The average is at most
$f(x_j)+f(y_j)$ by concavity and subadditivity of the cap on
squares. In particular $\sum |c_j|\le2$, $\max|c_j|\le\eta/2$ and
$\sum c_j^2\le\eta$. We will choose common signs so
$|\sum c_j\tau_j|\le1/(4L)$ in every row. This suffices for the
invariant, even if all relative signs are reversed together.

To control uncapped energy use $e(x)=(|x|-1)_+$. For either sign
$$
 e(x\pm y)\le e(x)+e(y)+(f(x)+f(y))/\eta .
$$
If both magnitudes are at most $1/2$ the left side vanishes.
Otherwise the extra term is at least one and the triangle inequality
suffices. The sum of excesses thus starts at zero and increases by
at most $2/\eta$ per level. Every block has magnitude at most $D$.
At level entry the raw sum of squares is at most $2+2D^2/\eta$,
since at most $2/\eta$ children reach the cap. Hence each proposed
array $p,m$ has sum at most $L^{16}$ eventually.

### Locating the corrections

For either nonnegative array $b=p,m$, (2) gives its sum on any
common subset of sibling indices. We recover all $(b_j-\eta)_+$
up to total absolute error at most $L^{-38}$ **per row**, as sparse
lists. The lists can have different supports.

Use binary indices of one fixed length. At each prefix length, group
the prefixes by residue modulo each of the first $\lceil L^{80}\rceil$
primes. Query the total in every class, adding $\xi$ to each answer.
For any prefix the minimum over its classes upper bounds its mass.
It exceeds that mass by at most
$$
     2\xi + L^{16}\frac{\lceil\log_2(2d)\rceil}{\lceil L^{80}\rceil}
         \le L^{-60}.
$$
Indeed a nonzero prefix difference has at most
$\lceil\log_2(2d)\rceil$ distinct prime factors, so the bound holds
on average for contamination. Starting at the root, inspect only
children of retained prefixes and retain estimates at least $\eta$.
No positive correction is missed. At most $2L^{16}/\eta$ prefixes
per depth survive in any row. At the leaves subtract $\eta$ from
the retained estimates. This gives the claimed error and work by
the [elementary prime bound and sieve](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding).
We never scan all sibling indices separately for each row.

Consequently any common subset sum of the $c_j$ is available to
error at most $L^{-36}$ per row. Take half the difference of the
two raw subset sums and subtract half the difference of the stored
corrections on that subset. For example $x=y=3\sqrt\eta/4$ gives
$p=9\eta/4,m=0$. The correction lowers the raw $9\eta/8$ coefficient
to $\eta/2$. Correcting just the children already at the cap would
miss this pair.

### Signing with noisy subset sums

Here are the details of the [rough signing step](../kh-sprint-2026-12-19/h1/walk_all.md#2-rough-signing-from-subset-sums)
with the preceding errors. Take a prime $q$ at least
$\lceil\log_2(2d)\rceil/\eta$, of size $O(L^5\ln(2L))$ by the same
sieve. Use the $q$ evaluations modulo $q$ of a binary index read
as polynomial coefficients. Each gives $q$ bins, with collision
fraction at most $\eta$ for distinct indices by the root bound.

Move from zero in the cube of sibling signs, freezing endpoints.
Take $T=12Lq^2$ steps cycling through the evaluations. Each live
position moves by $1/q$ times a sign common to its bin. For row $i$
let $z_{ih}$ be the true sum of its live $c_j$ in bin $h$ this step.
Obtain estimates $\widehat z_{ih}$ as above **before** choosing
the bin signs $\epsilon_h$. Accumulate
$$
    u_i\ \gets\ u_i+\sum_h\epsilon_h\widehat z_{ih}/q,\qquad
    V_i\ \gets\ V_i+\sum_h\widehat z_{ih}^2/q^2
$$
from zero. With $y$ denoting the position in the cube, keep
$$
 \sum_{i,\sigma=\pm1}
       \exp(\sigma\theta u_i-\theta^2 V_i/2)
        +(1-q^{-2})^{-t}\sum_j(1-y_j^2),
            \qquad\theta=32L^2
$$
nonincreasing through step $t$. Fair independent bin signs suffice
in expectation by $\cosh v\le e^{v^2/2}$ and the drop $q^{-2}$ per
live coordinate in expected remaining square slack. Choose bin signs
one by one by conditional expectations, using the remaining cosh
factors and the explicit slack terms. Even recomputing them each
time has the stated work bound.

The initial potential is at most $e^{3L}$. A surviving live position
would contribute at least $e^{12L}/q$ by the grid. For the true bin
sums, count each diagonal term at most $T$ times and each absolute
cross term at most $\eta T$ times, regardless of freezing. Thus
$$
 V_i\le 2(T/q^2)(\eta+4\eta)+2T L^{-72}/q .
$$
The accumulated signed error is at most $T L^{-36}$. The resulting
true absolute signed sum is at most
$3L/\theta+\theta V_i/2+T L^{-36}\le 1/(4L)$, as required.

Finally compare the two global reversals by (2) on the proposed
parent blocks. Their true weighted raw energies average to the old
one, also for signed weights. Taking the lower estimate loses at
most $2\xi\sum |w_i|$ per level. This proves (3).

### A short sign list with second moments

For later use, construct $g=\mathrm{polylog}(2n)$ sign words
$z_1,\ldots,z_g$ with
$$
 \left|g^{-1}\sum_t (Az_t)_i^2-\|A_{i,:}\|^2\right|\le 1/100
                                                     \quad\text{for all }i .
                                                                    \tag{4}
$$
This gives a sign-only version of the [second-moment list](../kh-sprint-2026-12-19/h1/contrast.md#a-finite-list-of-directions-with-preserved-second-moments).
Take $B=D^2+2$, $\theta=10^{-4}/B^2$, $g=\lceil10^4 L/\theta\rceil$.
Keep $u_i$ equal to the cumulative **measured** differences of
squares from row norms squared, using the root and singleton
queries. At each step use (3) with weights
$e^{\theta u_i}-e^{-\theta u_i}$. Each measured increment has
magnitude at most $B$ and error at most $2\xi$. By
$e^x\le1+x+x^2$ on $[-1,1]$, the sum of the two exponentials over
all rows grows by a factor at most
$1+\theta(6L+2)\xi+\theta^2 B^2$ each step. Hence the true mean
errors are at most
$$
         \ln(2n)/(g\theta)+(6L+4)\xi+\theta B^2 <1/100 .
$$

### A direct application to raw tables

There is an alternative use of (3) in which the unknown statistic
has no weights or auxiliary subspace. Given a raw sign Hadamard
$P$ of dyadic order $D_0$ and a power of two $k\mid D_0$, return
$$
          \sum_{b=0}^{D_0/k-1}
                \left(\sum_{j=bk}^{bk+k-1}P_{ij}\right)^2
                         \qquad\text{for every row }i .
$$
An additive error below $1/2$ suffices by integer rounding. A
deterministic $\widetilde O(D_0)$ implementation including all reads
would already give sharp HS at dyadic widths. Here is the full access argument.

Let the original raw table be $A_0$ of order $d$. For each dyadic
partition into consecutive intervals of length $l$, we can evaluate
the statistic with arbitrary polynomially bounded integer column
coefficients. First take coefficients $v_j\in\{-2,-1,0,1,2\}$.
Use $P=A_0\otimes W_4$ with raw Walsh $W_4$ and column signs chosen
so each group of four signs has sum $2v_j$. At $k=4l$ on rows with
last index zero divide by four. Polarize sums of two signed bit
planes to get all cross terms for the general integer coefficients
in polylogarithmically many calls. Zero coefficients omit any
unwanted blocks. With $l=d$, polarizing against $e_1$ and reading
column one also gives every bounded integer product by $A_0$.

Apply (3) to the rounded affine rows
$(U_j+V_j A_{0,ij})/S$ of the [scan walk](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions),
with $U,V,S$ integral and polynomially bounded. All query blocks
there are selected dyadic intervals at one depth in (3). Write
$h_j$ for their signs, zero off the selection. For each bank label
and orientation compute $u_B=\sum_{j\in B}h_j U_j$ explicitly.
Before division by $S^2$, (2) is the sum of the known $\sum_B u_B^2$,
the statistic with coefficients $h_j V_j$, and twice the product
by $A_0$ on $(u_{B(j)}h_j V_j)_j$. Thus (3) holds with zero energy
loss. The final signed projections use ordinary integer products
and the squared row norms use singleton blocks. These are all the
direction guarantees in that walk. Use its parameters with the
larger $D=1+12L/\eta$ from (3), setting $L=\lceil\ln(64\cdot2md)\rceil$.
The inequalities $hB\le0.1$ and $\ln K\le32L$ in its notation still
hold for large widths since $D=O(L^5)$. All calls cost one original
sign per simulated entry and $\widetilde O(md)$ work together under
the assumption. This route still includes the exact product problem
already for $k=D_0$.

## Finding the array without the witnessing subspace

Write $U$ for any orthonormal basis matrix of $\ker C$. It appears
only in identities. We build an implicit $Y$ with columns in this
kernel, row norms squared at most $0.7$ and
$\|Y\|_F^2\ge s/26$. For now use measurements (2) and signed images
for the arrays specified below with entrywise error $n^{-a-30}$.
The implementation uses only leverage calls.

### Weighting the coordinates

For a probability vector $w$ on the $n$ coordinates, let
$$
   M=s U^\top\operatorname{diag}(w) U,\quad
   r=\lceil\log_2(64R)\rceil,\quad \alpha_j=1+j/r
                                  \quad (1\le j\le r),
$$
$$
   f(\lambda)=\prod_{j=1}^r\frac4{\alpha_j+\lambda},
            \qquad Y_w=U f(M)U^\top,\qquad \tau_w=\|Y_w\|_F^2 .
$$
The trace of $M$ restricted to the preimage of $V$ is at most $p$
by the promise. At least $p/2$ eigenvalues of $M$ are at most two
by the min-max principle. On those, $f\ge1$, so $\tau_w\ge p/2$.
For $\lambda>8$ we have $\lambda f(\lambda)^2\le8\cdot4^{-r}$
by bounding each factor by $4/\lambda$. The losses
$$
       \ell_i(w)=s (Y_w^2)_{ii}/\tau_w
$$
therefore satisfy
$$
 \sum_i w_i\ell_i(w)
       =\frac{\operatorname{tr}(M f(M)^2)}{\tau_w}
       \le8+16 R\,4^{-r}\le9,\qquad
 0\le\ell_i(w)\le B_0=2GR\,16^r .
$$
The last bound uses $s\le n$, $f\le4^r$ and the full-kernel
coordinate bound. Both $B_0$ and the number of factors are
polylogarithmic. A single inverse shift would leave the tail
estimate dependent on $R$.

Initialize $b_i=1$. For $T=\lceil10B_0\ln(2n)\rceil$ rounds take
$w=b/\sum_i b_i$, measure the squared row norms of $Y_w$ by a
singleton-block query and sum them for $\widehat\tau_w$. Estimate
$\ell_i$ by substitution, clipping to $[0,B_0]$. Both the trace
and the clipped losses have absolute errors below $n^{-8}$ since
$\tau_w\ge1/2$. Replace $b_i$ by $b_i(1+\widehat\ell_i/B_0)$.
The sum of the $b_i$ grows per step by at most $1+10/B_0$.
Since $\ln(1+x)\ge 2x/3$ for $0\le x\le1$, for every $i$
$$
       \frac1T\sum_t \ell_i(w_t)
        \le \frac32\left(10+\frac{B_0\ln n}T\right)+n^{-8}<16 .
$$
Take the horizontal concatenation
$$
             Y=\frac{\sqrt s}5
                 \left[\frac{Y_{w_t}}{\sqrt{T\widehat\tau_{w_t}}}
                                  \right]_{t=1}^T .                 \tag{5}
$$
Its squared Frobenius norm is $(1+o(1))s/25$ and its squared row
norms are at most $(16+o(1))/25$ since all normalization errors are
$o(1)$ relative. It has $nT\le n^2$ columns eventually. Using
$UU^\top$ alone, the full-kernel bound would only guarantee the
ratio $n/G$ of squared Frobenius norm to largest squared row norm.

### Getting one vector with only a logarithm of loss

Measure $d_i=\|Y_{i,:}\|^2$ and set
$\rho_i^2=\max(n^{-9},\widehat d_i+n^{-10})$. Then
$d_i\le\rho_i^2\le d_i+2n^{-9}$. Use (4) on $Y$ divided rowwise
by $\rho_i$. Dividing (2) by $\rho_i^2$ leaves error below $\xi$.
This scaling is important because the average $d_i$ can be small.

Obtain the $g$ signed images to form an approximation $\widehat Z$
to $Z=[Yz_1,\ldots,Yz_g]/\sqrt g$. By (4) its true squared row norms
differ from $d_i$ by at most $\rho_i^2/100$. The measured matrix
has row norms at most one and $\|\widehat Z\|_F^2\ge s/27$, using
$\|\widehat Z-Z\|_F\le\sqrt n\, n^{-a-30}$.

For signs $\epsilon$ on these $g$ columns let $h=\sqrt{3\ln(4n)}$.
Use conditional expectations to attain at least the fair mean of
the score
$$
 \|\widehat Z\epsilon\|^2-
    2g\|\widehat Z\|_F^2
     \sum_{i,\sigma=\pm1}\exp\big(h(\sigma(\widehat Z\epsilon)_i-h)\big).
$$
The mean is at least $(1-4gn e^{-h^2/2})\|\widehat Z\|_F^2$ by the
row norm bound. The conditional means use the current sums and
remaining squares for the energy and cosh factors for the penalty.
A peak at least $h$ would make the score negative, since the energy
is at most $g\|\widehat Z\|_F^2$. Thus $x=\widehat Z\epsilon/h$
is in the box and has squared length at least $s/(28h^2)$ eventually.
Its residual is at most $\sqrt g\,\|\widehat Z-Z\|_F/h$ because $C$
is a contraction and $CZ=0$. This proves (1) subject to the
measurements.

## Measuring the array by kernel leverage scores

Use a copy of $\ker C$ for each $(t,j)$ in (5), or just the $r$
copies needed when querying one $Y_w$ during weighting. Call their
orthogonal direct sum $\mathcal U$ and let $W$ be an orthonormal
basis matrix for it. For any positive definite $D$ on the ambient
coordinates put
$$
                 X(D)=W(W^\top D W)^{-1}W^\top .
$$
Take $D$ block diagonal with blocks $\alpha_j I+s\operatorname{diag}(w_t)$.
The array to be measured has the form
$$
                             Y=J X(D) B .                           \tag{6}
$$
Indeed partial fractions give
$$
 f(\lambda)=\sum_{j=1}^r\frac{\beta_j}{\lambda+\alpha_j},
         \qquad \beta_j=\frac{4^r}{\prod_{l\ne j}(\alpha_l-\alpha_j)}.
$$
Here $J$ adds all copies. $B$ sends source block $t$ to copy $(t,j)$
with multiplier $\beta_j$ times the corresponding scalar in (5),
or just $\beta_j$ for one $Y_w$. All $\beta_j$ are polynomially
bounded, since $|\beta_j|\le4^r r^{r-1}$ and $r=O(\ln\ln n)$.
No basis, matrix inverse or polynomial in $C^\top C$ is computed.

### A small change of the metric

Set $b=\lceil a\rceil+80$, $\delta=n^{-b}$, $\gamma=\delta^2$.
For (2) let $F=H^\top B^\top$. We obtain
$$
       \operatorname{diag}\big(J X(D') J^\top\big)
       \qquad\text{for } D'=D,\ D+\delta^2 F^\top F .
$$
Subtract the second from the first and divide by $\delta^2$.
Writing $X=X(D)$, the inverse update identity gives the diagonal of
$$
                J X F^\top(I+\delta^2 F X F^\top)^{-1}F X J^\top .
$$
The error from (2) is at most $\delta^2\|J\|^2\|F\|^4$ per entry
since $\|X\|\le1$. For a signed image $Yz$, instead measure the
same diagonal at $D$ with
$$
                   J_\pm=J\pm\mathbf1 z^\top B^\top .
$$
The difference divided by four gives $Yz$. These are measurements
of linear functions of vectors in $\mathcal U$ with the indicated
metric. We next realize them by ordinary unweighted leverages.

### Building the graph

Use the [equation compiler](dense.md#compiling-linear-constraints)
at a dyadic register length $\widetilde O(n)$, large enough for the
copies and temporary arrays. Use only active coordinates and zero
padding, with all other variables uniquely determined. With $v$
denoting the tuple in $\mathcal U$, the main registers are the
following.

* Store $v$ itself. Enforce membership by zero extension, parallel
  applications of the full raw order-$2n$ table and requiring zero
  on the selected outputs. Compute the unused outputs too, with no
  independent variable left free.
* Add the componentwise products $\sqrt{\alpha_j-1}\,v_{tj}$.
  For each $t,j,i$ take $h_{ti}=\lceil s w_{ti}\rceil$ copies of
  $\sqrt{s w_{ti}/h_{ti}}\,v_{tj,i}$, omitting zeros.
  The total count per $(t,j)$ is at most $s+n$. This splitting keeps
  every coefficient at most one even for a very concentrated weight.
* For the perturbed metric add $\delta F v$. In both cases record
  $\gamma J' v$, with $J'=J$ or $J_\pm$ as appropriate.

Before rounding, the Gram matrix of this map is precisely
$D'+\gamma^2 J'^\top J'$. All maps besides the original equations
use a constant number of stages of diagonal scaling, signed
summation on disjoint groups and repetition. Sums use a binary
tree after a public permutation. Repetitions reverse this tree,
with disjoint destinations. For multiple uses make separate
copies by doubling. Thus all maps fit the [vector gates](../hs-cube/equations.md#arithmetic-on-the-vectors)
in depth $O(\log n)$ with a polylogarithmic number of registers.
The indices, coefficients, supports, and the choice of copies are
formed in $\widetilde O(n)$ work by comparisons and arithmetic.

For clarity, round the auxiliary real coefficients to dyadics
before compiling, using sufficiently many $O_b(\log n)$ bits.
This changes the main map and its Gram in operator norm by at most
$n^{-12b}$ each. For instance each unrounded stage has polynomial
norm, a diagonal change costs at most its mesh, and there are
constantly many such stages. Telescoping the product and then
the Gram gives the stated choice with polynomially small mesh.
Keep the membership test exact. As in the compiler, compute all
equations on identically scaled copies of every main register.
Use the same chain of $l=O_b(\log n)$ halvings for each, long
enough that on unit $v$ the total squared norm of the post-chain
internal registers is at most $n^{-12b}$. The unscaled values have
a polynomial bound by depth, binary fan-in and the bounded number
of raw transforms on any path. These choices are available before
reading the table.

Give every variable a second tied copy, whether needed for repeated
terms or not. Counting that copy, the two slots and the two halves,
the main registers together with their chains have common squared
norm multiplier
$$
                         c=8\sum_{i=0}^l 4^{-i}.
$$
The [half-support construction](../hs-cube/equations.md#imposing-the-half-supports)
makes the exact input kernel the graph just described, including
its ties and chains. Up to a perturbation of norm at most $n^{-10b}$,
its Gram divided by $c$ is $D'+\gamma^2 J'^\top J'$ and the designated
recording rows are those of $\gamma J'$.

If $E$ denotes this full graph map, the orthogonal projector on its
range over $\mathcal U$ is $E X(E^\top E) E^\top$. Read its diagonal
at the recording rows, multiplying by $c/\gamma^2$. Require leverage
error at most $N^{-10b}$ per entry. This gives the desired
$\operatorname{diag}(J' X(D') J'^\top)$ with the following errors.

* The extra recording norm changes the result by at most
  $\gamma^2\|J'\|^4$, by subtracting the two inverses on $\mathcal U$.
* Rounding, internal registers and measurement cost at most
  $O(n^{-10b+16}/\gamma^2)$ after rescaling. Indeed all compressed
  inverses after removing the multiplier have norm at most two,
  their change under the $n^{-10b}$ perturbation is at most
  $2n^{-10b}$, and the recording rows change by at most $n^{-10b}$.

Here $\|J'\|,\|F\|\le n^4$ eventually, directly from (6), the
polynomial bounds there with $r=O(\ln\ln n)$, the word lengths and
disjointness. Including the difference quotient and inverse-update
error, the total is $O(n^{-2b+24})<n^{-a-30}$ as required.

### Checking the promises and the charges

With $q$ copies the new kernel has dimension $qK$. The image of
$V^{\oplus q}$ has dimension $qp$. The graph norm dominates the
norm of $v$. On unit $v$ in the witnessing space, any coordinate
from the main copies or their chains has magnitude at most
$\sqrt{p/s}$ by the splitting above, rounding the bounded factors
toward zero. Tiny recording, perturbation and internal coordinates
also satisfy this bound. Thus the same $s$ works, since $p/s\le qp/s$
and $N/s$ is polylogarithmic. On the full kernel the corresponding
squared bound is $GK/n$, at most $(qK/N)\,\mathrm{polylog}(2N)$.
The number $q$ of kernel copies and the register overhead are
polylogarithmic. Individual coordinate multiplicities need not be.
For each copy their sum is at most $s+n$.

The inverse-polynomial gap is preserved. In the selected block
equations first correct ties and recompute each gate from the
actual main variables, with polynomial amplification of their
residuals as in the [compiler](dense.md#compiling-linear-constraints).
Undo the common scaling. This bounds every original $Cv_{tj}$
and every main graph discrepancy by a polynomial times the
block residual norm. Project each $v_{tj}$ to $\ker C$ using
the original gap for this estimate only, then recompute the graph.
This bounds distance to the exact block kernel by a polynomial
times residual. The [compression in the doubling](../hs-cube/slack.md#conditioning-of-the-exact-kernels)
squares the positive singular values of the selected block map
and determines the other input half isometrically up to residual.
This costs only another polynomial.

Each measurement uses two calls at size $\widetilde O(n)$.
The [outer Walsh factors](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations)
and doubling preserve one-entry simulation. If one diagonal call
costs $T(N)$ including setup and reads, the total work is
$\widetilde O(n+\max_N T(N))$ over the sizes used. In particular
there is no need to apply a projector to a packed register or
use a large-denominator projector as a circuit.

## Small example and boundary

Take $C$ to be rows $0,2$ and columns $0,1$ of normalized order-four
Walsh. The kernel is the difference line. Reversing the second
column gives the sum line. Both leverage diagonals are
$(1/2,1/2)$. Take $D=J=B=I$ and the single block $H=(1,1)^\top$.
For the difference line adding $\delta^2HH^\top$ does nothing.
On the sum line it divides both leverages in the original
coordinates by $1+2\delta^2$. The two diagonal difference quotients
are zero on the first instance and $1/(1+2\delta^2)$ on each
coordinate of the second. The limiting measurements distinguish
energies zero and one. The tiny recording term is omitted in this
calculation.

The algorithm also applies to the [long-filter examples](../hs-cube/kernel-filters.md)
under the diagonal access assumption. Their kernels have dimension
at least $n/4$, so contraction already gives the witness with
$s=n/4$. No hidden change of basis is required by the signing
procedure. How cheaply can the diagonal changes in (6) be measured
from scalar signs, even just for disjoint signed sums?
