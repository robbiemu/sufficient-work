# Changing witnesses with an inverse-log error fraction

In the [affine refinement](lift.md) the number of extra flag errors can have any fixed power saving. With only an inverse-log **fraction** of errors, [fixed actions](fixed.md) still work, but on a moving slice the normalized answer can grow to polynomial peak. Here we keep a long direction with **any preassigned fixed moment** under control, including on the actual scored instances. The distinction from controlling the maximum has a cost.

Let $p\ge4$ be a fixed even integer and $b\ge1$ any fixed integer. Assume the [same flag solver](fixed.md#result) in charged near-linear time on all promised instances, including the subtotal and moving refinements below. Its fixed powers for the inverse-log error fraction and minimum threshold may be sufficiently large depending on $p,b$, its length-loss exponent $c$ and the fixed powers in the density and gap promises. Write $\ell=\operatorname{pow2ceil}(\log_2 n)$. Norms here are **unnormalized**.

On any [dense kernel request](../hs-actions/dense.md#a-sufficient-problem) at side $n$, with exact kernel dimension known, a fixed inverse-polynomial lower bound on the positive singular values and any fixed desired residual exponent $a_0$, we can return in $\widetilde O(n)$ work a vector $x$ with
$$
   \|x\|^2\ge s/(100\ln(4n))^{c_0},\quad
   \|Cx\|_2\le n^{-a_0},\quad
   \big\|(|x|-\tfrac12)_+\big\|_p\le n^{1/p}/\ell^b .              \tag{1}
$$
Here $c_0$ depends only on $c$. The kernel dimension can be small before the compiler adds its free coordinates. In particular if $n/s$ is at most a fixed log power then by taking $b$ large the total squared excess can be made arbitrarily small relative to the guaranteed squared length, by any fixed log factor. No post hoc clipping of $x$ is assumed.

For $1\le m\le d$, the same hypothesis gives the sharp [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary supplied dyadic tables in deterministic
$$
                          \widetilde O(md (md)^{4/p})                \tag{2}
$$
work, with $b$ sufficiently large. Thus for each fixed $\zeta>0$ a suitable inverse-log error assumption gives $\widetilde O(md^{1+\zeta})$ work. This falls short of the near-linear settlement criterion. The error and threshold powers are fixed **after** choosing $\zeta$. A single hypothesis with fixed powers does not give this proof for unbounded $p$.

## A signed compression step

Keep the [graph step](fixed.md#a-graph-step-with-polylogarithmic-ratio-and-loss) with global $n$, writing $a=\lceil c\rceil+3$, $T=\ell^a$, $L=16T$, $\delta=1/(128T)$ and $k=8/\delta$. We seek a left averaging matrix $B_j$ from $m/\ell$ coefficients to $m$ entries for every dyadic level size $m$ above the stopping size. Sign the individual edges. Preserve the expansion required for sparse correction and require in addition
$$
          \|B_j\|_{\infty\to\infty}\le1,\qquad
          L\|B_j\|_{p\to p}\le\ell^{-b-3}.                          \tag{3}
$$
The sign changes preserve the [support-function proof](lift.md#the-sparse-correction-lemma) in absolute values. A first visit to a right position still has its full magnitude. Only subsequent visits can cancel it. This freedom in the signs is the main change.

Take
$$
 z=10p(a+b+10),\quad \delta'=\ell^{-z},\quad Q=\ell^{200(z+1)},
 \quad B=Q^2,\quad K=Q^{3/2}.
$$
For $m\ge B$ use the same $k$ parts and the same field shifts, and the same [inner graph theorem](https://salil.seas.harvard.edu/sites/g/files/omnuum4266/files/salil/files/acm2009.pdf#page=11) with exponent $1/8$ and improved loss $\delta'$. Its left degree $D$ satisfies
$$
          1/(2\delta')\le D\le O_z(\ell^{9z}(\log\ell)^{18}).
$$
Indeed the right size $D^2 Q^{27/16}$ as an upper bound is $o(B/(k\ell))$, so two distinct left vertices share a neighbor. Expansion on that pair gives the lower bound. Split the occurrences at each right vertex into groups of size at most $2k\ell D$, using a different right vertex for each group. The number used is at most the old count plus $B/(2k\ell)$. Pad to exactly $B/(k\ell)$. Splitting can only improve expansion. The heavy-visit proof uses $k$ and $Q$ and still gives at most $2s'$ heavy visits on every left set of size $s'\le m/(4B)$. The total loss is at most $2/k+\delta'<\delta$.

### Signing just the inner graph

Greedily color the edges of the split inner graph using at most $4k\ell D$ colors so each color is a matching. Fewer than $4k\ell D$ colors are forbidden at the two endpoints. Write $H$ for the symmetric adjacency matrix of one color on the two sides together. Then $\|H\|_{\rm op}\le1$. Let $D_0$ be the total number of vertices and $h=\lceil\log_2 D_0\rceil$.

Starting at $S=0$, add one color at a time, choosing the sign to minimize $\operatorname{tr}(S\pm H)^{2h}$. This deterministic choice increases $(\operatorname{tr}(S^{2h})/D_0)^{1/h}$ by at most $2h-1$ per color. Here are details. For $Y=S+tH$ put $F=\operatorname{tr}(Y^{2h})/D_0$. Then
$$
 F''=\frac{2h}{D_0}\sum_{r=0}^{2h-2}\operatorname{tr}(H Y^r H Y^{2h-2-r})
      \le 2h(2h-1) F^{1-1/h}.
$$
In the eigenbasis of $Y$ bound the absolute product of powers of the two eigenvalues by the corresponding weighted arithmetic mean of their $(2h-2)$th powers. Each row and column of $H$ has squared norm at most one. Apply the power mean inequality. For $h=1$ use $\operatorname{tr} H^2\le D_0$. For $u>0$ the second derivative of $(F+u)^{1/h}$ is thus at most $2(2h-1)$. Average at $t=\pm1$ and let $u$ decrease to zero. This gives the claimed increment.

The signed inner matrix after division by $D$ has operator norm $O(\sqrt{hk\ell/D})$, using $D_0^{1/(2h)}\le\sqrt2$. All sign decisions use traces of small integer matrices of polylogarithmic side and cost polylogarithmic work by direct multiplication. Use the same signs in every bucket. A fixed part consists of disjoint copies of that map followed by a permutation on the left. Summing over the $k$ parts with weight $1/k$ preserves the upper bound. Thus $\eta=\|B_j\|_{\rm op}\le O(\sqrt{hk\ell/D})$, and the absolute row sums are at most one.

For $t>0$ discard entries of an input $u$ of magnitude at most $t/2$. Their contribution to the output peak is at most $t/2$. Thus
$$
   \#\{i:|(B_j u)_i|>t\}\le 4\eta^2 t^{-2}
                            \sum_{|u_i|>t/2}|u_i|^2 .
$$
Integrate against $pt^{p-1}$ to get
$\|B_j u\|_p^p\le 2^p p\eta^2\|u\|_p^p/(p-2)$.
The choice of $z$ now gives (3) for sufficiently large $n$. Without the signs, applying an averaging map to the constant word precludes (3).

## Refining the slice

First use the [signed subtotal](lift.md#one-signed-subtotal-despite-bad-edge-information) with the parameters there, including $s_0=s/(2\ln(4n))$. Choose the flag error exponent large enough that the total errors in that compiled instance are at most $n/R^{12}$ for the extraction parameter $R$ there. This is possible since the register counts and $R$ have fixed log powers. As in [the subtotal verification](equality.md#reading-and-verifying-a-subtotal) this keeps the discarded mass and adjacency perturbation within the estimates. The result is a slice $\mathcal F$ inside $\ker C$ meeting the unit box, whose every member has squared norm at least
$$
                       s_0/(2^{14}\lceil\ln(4n)\rceil W_*),
             \qquad W_*=(300\lceil\ln(4n)\rceil)^c .
$$
Here a dyadic round-up of the power is also possible with a factor two change.

Use the varying-slice equations of [the power-saving refinement](lift.md#a-changing-witness-at-a-shrinking-radius) with the **longer** hierarchy of [the fixed-action construction](fixed.md#an-adaptive-row-sum-experiment). Namely let $n_0=n$, $n_{j+1}=n_j/\ell$ until $n_f<B$, and form
$$
          \Psi(u)=\sum_{j=0}^f L^j \Phi_j u_j,\quad
          \Phi_0=I,\quad\Phi_j=B_0\cdots B_{j-1}.
$$
Each $u_j$ has length $n_j$. Begin at center $v=0$ and radius $r=1$. Require $y=tv+r\Psi(u)$ to satisfy the kernel equation and the subtotal with right hand side scaled by $t$. Thus $y/t\in\mathcal F$ whenever $t\ne0$. Do not impose a box on $y$.

Take the same anchor copies, free register, threshold $T^{-6}$ and repeated grids as in the fixed-action experiment. Increase the error exponent once so the total errors are at most $n/(32B)$ on each such call. This requires a fixed power since all graph, measurement and register counts are independent of the error exponent. Given a boxed representation at $t=1$, the flags are promised and their common witness has $1/T\le |t|\le1$. The decoded grid centers $\lambda_j$ are boxed by $T$. Off at most $\lfloor n_j/(16B)\rfloor$ positions at level $j$, the peak error in $u_j/t$ is at most $1/4$. The last level has no errors. The sparse correction identity gives
$$
             \Psi(u/t-\lambda)=\tfrac12\Psi(w)
                    \quad\text{for some boxed }w.
$$
Indeed the sparse error has magnitude at most $2T$. Move it to the next level at coefficient cost $2T/L$, with remainder at most $8\delta T$ at the present level. The sum with $1/4$ is less than $1/2$. This is why the signs need only preserve the sparse correction property. Updating $v\gets v+r\Psi(\lambda)$ and $r\gets r/2$ preserves feasibility at anchor one. It works for every eligible witness even if it changes at each call.

Set $x=v/(4T)$ at termination. The contribution of all level-zero increments to $x$ has peak at most $1/2$. For the other levels (3) gives
$$
    \left\|x-\sum_{\rm calls}r\lambda_0/(4T)\right\|_p
        \le\frac12 \sum_{j\ge1}\ell^{-(b+3)j} n_j^{1/p}
        \le n^{1/p}/\ell^b,                                        \tag{4}
$$
using the pre-update radii. Here the sum on $j$ stops at $f$. We still have the polynomial bound $G=\sum L^j\le n^{a+5}$ on the peak of the synthesis of boxed coefficients. Stop as soon as $rG\sqrt n<n^{-a_0-2}$. Then $v$ lies this close in Euclidean norm to a slice point. This proves (1) by contraction and the subtotal, for example with $c_0=2a+\lceil c\rceil+8$.

The exact dimension at refinement is $\dim\ker C+n+\sum_{j>0}n_j$. Keep $y$, the extra free vector and all $u_j$ with $j>0$ free subject only to $Cy=0$, then obtain $t$ from the subtotal and $u_0$ from the equation for $y$. This parametrization also gives the gap. Correct $y$ first by the known positive gap and correct $t,u_0$ in order, using the polynomial bounds on the subtotal inverse, $1/r$, $G$ and the centers. Restore copies and grids as in the original compiler. Each graph layer has polylogarithmic degree and fanout even counting repeated edges. Grid copies use a separate parallel packing stage of depth $O(\log n)$, since a single value may need $n/n_j$ copies. The implementation depth per graph layer is $O(\log\ell)$ for all sufficiently large $n$, so total depth is $O(\log n)$ before the single dense gate. The packing costs and dyadic center bounds of [the fixed experiment](fixed.md#costs-and-converse) are unchanged. Each step has charged cost $\widetilde O(n)$ and there are $O(\log n)$ steps. Neither oracle parallelism nor persistence of a stored representation is required.

## Keeping the score

Use the [scored trials](../hs-actions/dense.md#scored-motion-with-no-wide-output-test) with length exponent $c_0$. We reuse **their** symbols in this paragraph. The trial uses $k$ live positions, width $M=\Theta(md)$ and repetition count $h=\lfloor M/k\rfloor$. Write $n$ for the full kernel side after taking the direct sum over trials. The trial parameters and $n/M$ have fixed polylogarithmic bounds determined before choosing $b$. This ordering is important. First apply [fixed-action recovery](fixed.md) to pay for integer products and form the trial. We choose $a_0$ large enough to be within $M^{-10}$ in Euclidean norm of an exact tuple by the gap. Take $b$ sufficiently large that $\sqrt n/\ell^b+M^{-10}\le\sqrt M/10$. This choice can be made uniformly since $c_0$ depends only on the length loss of the solver.

On the nearest exact tuple the excess beyond $1/2$ in Euclidean norm is at most $\sqrt M/10$ by (1) and Hölder. Thus **every** packet of at most $M$ entries has norm at most $0.6\sqrt M$, including all $h$ repetitions of the residual vector $q$ of a trial. As $hk\ge M/2$, this gives $\|q\|^2\le k$. It applies to the largest trial even though nothing in the flag guarantee specifies which one that is.

In particular the [extraction proof](../hs-actions/dense.md#extracting-a-move) retains its squared-length and Rayleigh quotient estimates. The $v$ packets still supply the length and the packet for $q$ still costs at most $4hk$ before copies. In the score equation $(L-\lambda'I)v=\omega q$ only $\|q\|$ is used. The stored tests $z$ cost at most $3h\|v\|^2$ by the operator bound there. The Euclidean readout error is unchanged. The only loss is that individual input and test coordinates can now reach $1+n^{1/p}$, by (1). On the list of actual affine tests use the sum of the two stored components and the same rounding margins. Thus dividing the earlier readout by a further $1+n^{1/p}$ gives a legal [motion](../hs-transcripts/motion.md#paying-for-a-list) with squared length fraction at least
$$
                         1/\big((md)^{2/p}\operatorname{polylog}(4md)\big).
$$
One may replace the additional divisor by an upper dyadic approximation. The rounded test and score data have the same inverse-polynomial accuracy as in the extraction proof. Indeed the new Euclidean bounds on $v$ from its packet are no larger, and the additional division leaves the Rayleigh quotient unchanged.

## Charging the larger list

At each state of the [relative walk](../hs-transcripts/converse.md#spending-the-products), accumulate these motions as in the motion proof. Let $R$ be a uniform upper bound of order $\widetilde O((md)^{2/p})$ on the length of that list. The sum of the remaining deficits drops by the same guaranteed fraction at each request up to an absolute factor. The harmonic sum bound on the **total** quadratic excess uses the unit cap of each increment and applies unchanged. Pad with zero motions to length $R$ and multiply each motion by $\sqrt R$. At every coordinate the mean square is between one and two, since a coordinate stops moving once it reaches one. This also holds for the padded list.

Here the order of the walk's step size matters. Denote its coefficient bound by $C_1$, the logarithmic parameter by $L_1$, the test weights by their normalized values, and the motion excess tolerance by $\epsilon=10^{-16}/L_*^2$ as in the motion proof. For a test coefficient vector $c'$ of norm at most $C_1$ and a rescaled motion $w$, write
$$
         Z=(c')^\top w,\qquad V=\sum_j (c'_j)^2 w_j^2,\qquad
         D=2C_1\sqrt R.
$$

Both $Z^2$ and $V$ are at most $D^2$ since the rescaled motions obey both caps. Average jointly over tests and the list. The accumulated score and coordinate bounds give
$$
 \mathbb E(Z^2-V)\le C_1^2\epsilon,\quad
 \mathbb E V\le2C_1^2,\quad \mathbb E Z^2\le3C_1^2.
$$
Individual test means need no upper bound of this last order. Take step $\gamma=(10^9 L_1 C_1^2 D)^{-1}$. Averaging over both orientations bounds the test multiplier by $1+t+t^2$, where
$$
 t=\gamma^2(Z^2-V)/2+\gamma^3 D V,\quad
 |t|\le \gamma^2 D^2<1/2,\qquad
 t^2\le\gamma^4 D^2(Z^2+V).
$$
Therefore the mean multiplier is at most
$$
  1+\gamma^2 C_1^2(\epsilon/2+2\gamma D+5\gamma^2D^2)
             \le 1+4\cdot10^{-8}\gamma^2/L_1 .
$$
The coordinate lower bound gives the usual survival estimate. Use $\lceil128L_1/\gamma^2\rceil$ steps. The proposal comparison denominator $\lceil10^7 L_1d/\gamma^2\rceil$ is polynomial, so exact products pay for the comparisons and the same final bounds hold. Each of the $\widetilde O(R)$ steps uses $\widetilde O(Rmd)$ work, proving (2). For $m>d$ use the [full scan](../kh-sprint-2026-12-19/h1/scan.md) directly.

## Boundary

In a Walsh half-block with kernel $(u,-u)$, take $u$ constant $1/4$ on $n/2-1$ positions and equal to $n^{1/p}/(4\ell^b)$ on the last. This vector has zero residual, linear squared length and obeys the excess bound in (1). Scaling it as a whole into the box can cost a factor of order $n^{2/p}/\ell^{2b}$ in squared length. This is an example for the estimates, not a forced answer of the algorithm. In this kernel one could clip the two copies together directly. Clipping one coordinate in a general kernel can destroy the equations. The [adaptive obstruction](carry.md) is a more serious limitation on uniform peak control. A next question is whether the known exceptional coordinates of a calculated direction can be corrected using new observations of the same subspace.
