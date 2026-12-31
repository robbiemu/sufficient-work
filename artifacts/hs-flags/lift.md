# One common vector with a power-saving error budget

## What would suffice

Use the [earlier flag contract](../hs-actions/flags.md#request). For a square half-block of a supplied normalized sign Hadamard of order $2N$, some exact null vector has peak at most one and squared length at least $S$ with $N/S$ polylogarithmic. Give a dyadic $\tau>0$ with $1/\tau$ polylogarithmic. Fix $c\ge1$ and write $W_N=(100\ln(4N))^c$. Each output bit is clear at magnitude at most $\tau$, set at magnitude at least $2\tau$, and free in between, on **one common** exact boxed null vector with squared length at least $S/W_N$.

**Result of the supplied assessment.** For any one fixed $0<\epsilon<1$ allow $\lfloor N^{1-\epsilon}\rfloor$ additional arbitrary flag errors on **each** call. Neither the vector nor the errors need persist. A deterministic $\widetilde O(N)$ charged solver would still give [unrestricted dyadic HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). We can give the solver the exact kernel dimension, which is at least $N/\operatorname{polylog}(N)$, and require an inverse-polynomial lower bound on every positive singular value. This includes $\epsilon=1/4$, giving $N^{3/4}$ errors. It does not include a fixed positive fraction.

ChatGPT 6.3 Pro supplied the reduction, signed subtotal, packing and sparse correction argument in [the assessment](../../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md). We detail the audit with a fixed dyadic schedule. It is an implication. Constructing the requested flags in full generality remains open.

### Interface to the prior proof

Start at the [dense request](../hs-actions/dense.md#a-sufficient-problem), with block $C$ of side $n$, dimension $K$ and density parameter $s$. Its promise gives some exact boxed $x_*$ with squared length at least $s_0=s/(2\ln(4n))$. Use
$$
 \ell=\lceil\ln(4n)\rceil,\quad W_*=(300\ell)^c,\quad
 R=\operatorname{pow2ceil}(10^7\ell W_*n/s_0),\quad
 T=\operatorname{pow2ceil}(16\sqrt{W_*}),\quad \tau=R^{-6}.
$$
All sides $N$ below are $n$ times at most fixed log powers, hence eventually $W_N\le W_*$. One can round $c$ up for the loss estimates. Fix an integer $H\ge10/\epsilon$ and put
$$
 q=2^{\lfloor(\log_2 n)/H\rfloor},\qquad e=n/q^8,\qquad p=H-2.
$$
For all sufficiently large $n$, the allowed errors on any new call number at most $e$. This absorbs all fixed log powers from enlargement.

Use the [compiler and scaling convention](../hs-actions/flags.md#parameters-and-the-common-construction). Main registers have capacity $2n$ with data in the first $n$ positions, duplicated by a tie, paired slots and doubling. Use a free extra vector of length $n$ in each call. Given a boxed assignment to the main registers, the halving chains and these copies together have squared norm at most 12 times the main squared norm. Subsequent internal registers fit in the box and have total squared norm at most one. This makes internal computations homogeneous linear equations, with no unintended box on the intermediate results. In particular a magnitude measurement below is a register of linear forms whose **reported flags** are read. No threshold operation is embedded in a linear circuit.

## One signed subtotal despite bad edge information

Use the [first call](../hs-actions/flags.md#first-call-fix-a-signed-subtotal) with $Cx=0$. Let the normalized undirected shift adjacency $M$ there have
$\|M-\mathbf1\mathbf1^\top/n\|\le\xi=1/(1000R^4)$ in operator norm, by taking field size at least $(\log_2 n)/\xi$. Use the scale measurements $(\tau/a)x$ for dyadic powers $a$ from $1/R$ to one and the two cancellation measurements $(x_i\pm\lambda x_j)/2$ in both orders for each edge, with $\lambda$ from zero to one in steps of $\tau$. If $D_0$ counts these registers, take $P=\lceil1+D_0+256W_* n/s_0\rceil$ copies of $x$ including the original, $S=Ps_0$. The assignment $x_*$ meets the promise. Each measurement has operator norm at most one. Therefore the unknown witness satisfies
$$
 P s_0/W_*\le\|X\|^2\le24P\|x\|^2+12n+1,\qquad
                    \|x\|^2\ge s_0/(32W_*).
$$

Call every position incident to an erroneous scale or edge flag bad, at most $2e$ positions. For each scale take the observed set bits $J_a$ and maximize $a^2|J_a|$. Write $J$ for that set and $d=|J|$. The discarded bad positions and entries smaller than $2/R$ cost at most $2e+4n/R^2$ in squared norm. Each remaining entry appears at a scale between a quarter and half its magnitude. There are at most $\ell$ scales eventually, so
$$
                  a^2 d\ge s_0/(4096\ell W_*),\qquad d\ge n/R.
$$
On an edge within $J$ a clear cancellation flag identifies the relative sign for good endpoints. Rounding the ratio of smaller to larger gives one clear choice. The adding sign has magnitude at least $a/2>2\tau$. Choose one sign per undirected edge by this rule with a fixed fallback on inconsistent answers.

Let $B$ be this signed adjacency with the original normalization, zero outside $J$. Let $z$ be the true signs on good members of $J$, any signs on bad members and zero elsewhere. For the bad set $F$,
$\|P_F M\|\le\xi+\sqrt{2e/n}$.
Compared with $\operatorname{diag}(z)M\operatorname{diag}(z)$ the errors have entrywise magnitude bounded by $2(P_FM+MP_F)$. Apply this nonnegative majorant to absolute coordinate values and include the mixing error to get
$$
          \|B-zz^\top/n\|\le5\xi+4\sqrt{2e/n}=:\nu .
$$
By the variational principle the top eigenvalue is at least $d/n-\nu$, with all other eigenvalues at most $\nu$ in magnitude. Projecting the top eigenvector equation perpendicular to $z$ bounds the sine of the angle with $z$ by $\rho=\nu/(d/n-\nu)=O(R^{-3})$.

### A deterministic starting coordinate

Clear the denominator to get symmetric integer $B_0$ with absolute row sums bounded by a polylogarithmic integer $D$. Set $b=\lceil4\log_2 n\rceil$. Find an index $i$ with $\|B_0^b e_i\|^2$ at least its average. Bisect the coordinates, retaining a half with at least half of the current diagonal sum in $B_0^{2b}$.

Here is the charge for the partial traces. Take $Z$ a power of two just above $8nD^{2b}$. Compute $B_0^{2b}(Z^j)_{0\le j<n}$ by sparse products. For a desired set sum the corresponding entries with weights $Z^{n-1-i}$. The coefficient of $Z^{n-1}$ is the requested partial trace. Each coefficient has absolute value below $Z/8$, so after division by $Z^{n-1}$ take the nearest integer, then the residue modulo $Z$. This recovers the nonnegative trace without a carry from the lower powers, also with negative coefficients. Comparisons find the nearest integer and the Euclidean quotient by binary search on signed ranges of $O(n\log Z)$ bits. This takes $\widetilde O(n)$ [charged operations](../kh-sprint-2026-12-19/h1/scan.md#statement) in all. The long registers are used only on the known sparse graph.

The selected column has norm at least $\|B_0\|^b/\sqrt n$. Its proportion perpendicular to the top eigenvector is at most $\sqrt n\,\rho^b$. Take its signs on $J$ to get $z'$ supported there. Up to reversal, the normalized column is at squared distance $O(\rho^2+n\rho^{2b})$ from $z/\sqrt d$. Thus only $O(d(\rho^2+n\rho^{2b}))=o(ad)$ signs disagree. Also $2e=o(ad)$. As each good active entry exceeds $a$ in magnitude, the inner product after possible reversal is at least $ad/2$. Scaling down proves that the slice
$$
       \mathcal F=\{v:Cv=0,\ (z')^\top v=ad/2\}
$$
meets the unit box. All its points have squared norm at least $a^2 d/4$ by Cauchy–Schwarz.

## The sparse correction lemma

Let $B$ average the right neighbors at each left vertex of a degree-$D$ bipartite graph. Assume that every left set of size at most $2h$ has at least $(1-\delta)D$ times its size in distinct neighbors. Then
$$
 \|b\|_0\le h,\quad\|b\|_\infty\le A
 \quad\Longrightarrow\quad b=Bw+f,\quad
 \|w\|_\infty\le A,\quad \|f\|_\infty\le4\delta A.                 \tag{1}
$$
Indeed for a dual vector $y$ let $I$ contain its $h$ largest absolute entries. In decreasing order of magnitude, each prefix of $j$ vertices has at most $\delta Dj$ repeated edges. Summation by parts bounds the sum of absolute weights on repeats by $\delta D\|y_I\|_1$. Cancellation loses at most twice this. Partition the remaining ordered vertices into batches of $h$, allowing a short last batch. Each has at most $2\delta Dh$ edges into the neighborhood of $I$ by expansion of its union with $I$. Each magnitude there is at most the preceding batch's average. Summing the contamination and dividing by $D$ gives
$\|B^\top y\|_1\ge\|y_I\|_1-4\delta\|y\|_1$.
Hence $b^\top y\le A\|B^\top y\|_1+4\delta A\|y\|_1$ for every $y$. This is the support function of the claimed sum of two compact convex sets, proving (1) by separation.

Put $n_j=n/q^j$ for $0\le j\le p$, $h_j=\lceil2n_j/q^8\rceil$ and $\delta=1/(128T)$. For $j<p$ use [Guruswami, Umans and Vadhan, Theorem 3.5](https://salil.seas.harvard.edu/sites/g/files/omnuum4266/files/salil/files/acm2009.pdf#page=11) with exponent $1/H$, left size $n_j$, expansion loss $\delta$ and $K_{\max}$ the next power of two at least $2h_j$. Its bound on the exponent holds eventually since $(\log n_j)(\log K_{\max})/\delta$ tends to infinity. Degree and right size are powers of two. The degree $D$ is polylogarithmic, and the right size is at most
$$
 D^2 K_{\max}^{1+1/H}\le
 \operatorname{polylog}(n)\,O_H(1+n_j/q^7)=o(n_j/q).
$$
Here $n_j\le n<2^H q^H$ and $n_j\ge q^3$ before the final level. Pad on the right by isolated positions to size $n_{j+1}$, giving an averaging map $B_j$. The explicit neighbors suffice, with polylogarithmic work per edge. The fixed integer $H$ makes the parameter powers and field choices implementable by integer comparisons.

### Why a new shape for the error matters

Put $L=16T$, $\Phi_0=I$, $\Phi_j=B_0\cdots B_{j-1}$ using only these averaging maps, and
$$
 \Psi(u)=\sum_{j=0}^p L^j\Phi_j u_j,\quad
 \mathcal B=\{\Psi(u):\|u_j\|_\infty\le1\},\quad G=\sum_{j=0}^p L^j .
$$
This set contains the unit box and has peak at most $G$. The dimension of the coefficient space is larger than $n$. There is no need for a canonical representation.

## A changing witness at a shrinking radius

Maintain $\mathcal F\cap(b+r\mathcal B)\ne\varnothing$, starting at $b=0,r=1$. Use the linear equations
$$
       y=tb+r\Psi(u),\qquad Cy=0,\qquad (z')^\top y=(ad/2)t .
$$
Main registers are the boxed $u_j$, the new free register, a constant $t\mathbf1_n$ with copies and the grid observations
$$
                  (u_{j,i}-\lambda t)/(2T),\qquad
              -T\le\lambda\le T,\quad \lambda\in\tau\mathbb Z .
$$
For each level and grid value use **one** length-$n$ data block containing $n/n_j$ repetitions per coordinate. If $D_1$ counts all non-anchor main registers including the free one, take $P=\lceil128 W_*(1+D_1)\rceil$ copies of the constant register and $S=Pn$. The invariant supplies a boxed main assignment at $t=1$. Conversely
$$
            Pn/W_*\le\|X\|^2\le12(Pnt^2+D_1 n)+1
$$
forces $|t|\ge1/T$. Thus $y/t=b+r\Psi(u/t)$ belongs to the slice. It need not be boxed.

Take majorities at each grid value, breaking ties arbitrarily. A position with a wrong forced majority costs at least $n/(2n_j)$ corruptions. At most $h_j$ positions at level $j$ can be unreliable. At the final level there are none, since $q^2\le n_p<2^H q^2$ gives $2e n_p/n<1$. Choose any clear grid point $\lambda_{j,i}$, or zero if none exists. Off unreliable positions a nearest point is forced clear and every clear choice has error at most $4T^2\tau<1/4$ in $u_{j,i}/t$.

Write $u_j/t-\lambda_j=d_j+e_j$ by separating good from unreliable positions. Then $\|d_j\|_\infty\le1/4$, $\|e_j\|_\infty\le2T$, $e_p=0$. By (1) write $e_j=B_j w_j+f_j$ for $j<p$, with peaks at most $2T,8T\delta$ on $w_j,f_j$. Set $w_{-1}=0$ and $f_p=0$. Exactly
$$
 \Psi(u/t-\lambda)=\sum_{j=0}^p L^j\Phi_j(d_j+f_j+w_{j-1}/L).
$$
The coefficient peaks are at most $1/4+1/16+1/8=7/16<1/2$. Therefore $b\leftarrow b+r\Psi(\lambda)$ and $r\leftarrow r/2$ preserve the invariant. No error set or latent correction is computed. A different vector can certify every step.

The center has peak at most $2TG$, and is within Euclidean distance $rG\sqrt n$ of a slice point. After $O(\log n)$ stages, stopping at $r\le n^{-a_{\rm out}-2}$ for the fixed desired residual exponent, return $b/(2TG)$. Contraction gives residual below $n^{-a_{\rm out}}$. Its squared norm is at least
$$
         \frac{a^2d}{64T^2 G^2}\ge
         \frac{s_0}{2^{18}\ell W_*T^2G^2}.
$$
Since $G\le (p+1)(16T)^p$, an admissible loss exponent in the [dense reduction](../hs-actions/dense.md) is $3+\lceil c\rceil H$, **independent of the density exponent** in $n/s$. This fixes the loss before the scored construction chooses its density.

## Accounting and a replay

For each neighbor index sort requests by source. Repeatedly double copies into disjoint slots up to each source's demand, then permute. This handles unbounded right degrees. Do all neighbor indices in parallel and average by dyadic scaling. Pack the repeated measurements in the same way. Thus each level costs $\widetilde O(n)$, with $O(\log n)$ depth, and only constantly many levels occur. Centers have $O(\log n)$ bits per coordinate by dyadic grids and averages and successive halvings. Impose the original $Cy=0$ by zero-padding and one original raw gate with specified output restrictions. The other equations use the public operations of the compiler. Only a bounded number of dense transforms occur per path. Each simulated entry needs at most one original sign. Order, setup and work apart from the solver are all $\widetilde O(n)$ including all calls.

The first dimension is $K+n$. At refinement choose freely $y\in\ker C$, the $u_j$ for $j>0$ and the extra length-$n$ register. Then $t=2(z')^\top y/(ad)$ and $u_0$ is determined because its coefficient is $rI$. Thus the dimension is $K+n+\sum_{j=1}^p n_j$. In both phases this implies the full leverage bound in the [flag contract](../hs-actions/flags.md#request) since leverages are at most one. To check the gap, restore ties and recompute the internal equations as in the [previous correction argument](../hs-actions/flags.md#costs-and-promises). In the first phase project $x$ to the original kernel for the estimate. In refinement project $y$, keeping $u_1,\ldots,u_p$ and the free register, then recompute $t,u_0$ and all measured copies. Operator gains are polynomial, as are $1/r,1/a$ and the inverse original gap. Undoing the common scaling costs a polynomial factor. The distance to the graph is therefore polynomial times the equation residual, and the doubling estimate preserves an inverse-polynomial gap. No unknown projection is executed.

Run `python3 -B artifacts/hs-flags/lift_check.py`. The exact reduced-constant replay tests signed trace extraction, the dual estimate and a two-step lift with lengths $512,256,64$. A corrupted update gives center entries $-2,-1$ on a Walsh column pair whose kernel entries must sum to zero. Even the nearest kernel point is at ordinary peak distance at least $3/2$. In the lifted representation the three coefficient peaks for the residual are $1/8,1/4,1/16$. The new radius $1/2$ works and a different common vector can witness the next step. The small graphs in this test do not implement the asymptotic expander construction or the raw solver.
