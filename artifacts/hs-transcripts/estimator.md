# A flat bank can have its optimal mask before the first rotation is known

The [HS question](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for signs. The [quadratic reduction](../kh-sprint-2026-12-19/h1/contrast.md) obtains them by repeatedly compressing pairs of blocks, choosing a rotation by minimizing a cosh average. Here a hard quadratic average occurs **at the first comparison on an actual input**, and choosing a good rotation can itself cost extra probes even when one already has a common optimal mask. There is also a cost for meeting just the first compression's energy guarantee by any sequence of rotations.

This note considers deterministic scalar probes, charging setup, with unrestricted computation in lower bounds. Work on the identity run of the known-row-label family
$$
 A[p,i]=\chi_p(\pi(i)),\qquad \chi_p(y)=(-1)^{p\cdot y},
 \qquad i,p\in\mathbb F_2^K,\qquad d=2^K.
$$
The column permutation is arbitrary. Correctness is required on every permutation, including every one compatible with that run. Take one all-ones input and, for the first rotation analysis, large even $K$. The lower bounds also apply to a procedure correct on arbitrary raw Hadamards. The upper bounds, including the common-mask statements, use the permutation promise.

## Result and decision

Write $\tau_*$ for the transcript below, which already achieves $D_X(\tau_*)=1$ in the [transcript objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md). In this table the entries are the leading coefficients of $dK$ in identity-run probe costs, up to $o(dK)$.

| Task | From scratch | Additional probes after $\tau_*$ |
|---|---:|---:|
| Estimate the first score for a fixed nonzero modulation to the comparison accuracy | $1/2$ | $1/4$ |
| Return a first rotation within twice that accuracy of the minimum, or an exact minimizer | $1/2$ | $1/4$ |
| Meet the first stage's endpoint energy bounds with one common compression on all block pairs | $1/4$ | $1/8$ |

The last line permits skipping minimization. Its upper bound uses the actual rotation alphabet and number of steps, keeping every intermediate score bounded. The first line concerns one comparison. The second line allows arbitrary ways to find a near minimizer, without returning any score. It does not require implementing all the estimates.

There is a way around all three costs after $\tau_*$. Construct the **final directions directly**, and the whole outer walk can use exactly minimizing proposals with zero additional probes. The inner stages can therefore demand information the final directions do not need.

Near the HS threshold there is a different obstruction. A [second transcript](#a-common-hs-mask-can-precede-every-bounded-final-score) already certifies one shared mask, yet **every mask** has a compatible completion making the final product score large. Certifying even one mask with bounded final score costs $\Theta(d)$ additional probes in that family. All costs displayed are near-linear. There is no super-near-linear obstruction here and no solution to unrestricted HS.

## The transcript with a common mask

Write $i=(a,b)$, with $h=K/2$ bits each. Probe the high basis bits **zero in $a$**, then the parity $a\cdot b'$ of the low bits $b'$ of the label at $i$. This costs at most $dh/2+d$ probes. On identity replies every image high word is a subset of the original high word. Bijection preserves the total number of ones, so every high word stays fixed. The parity probe now ensures $s_{\pi(i)}=s_i$ for $s_i=(-1)^{a\cdot b}$. Summing over $b$ first gives every Walsh coefficient of $s$ magnitude $2^h$. For the input normalized by $\sqrt d$ the peak is one, optimal by orthogonality. This proves the claim for $\tau_*$.

This is the [identity certificate](../kh-sprint-2026-12-19/h1/identity.md) specialized to a flat bank at the balanced split. The [flat-input typical cost](../kh-sprint-2026-12-19/h1/flat.md) concerns random permutations, a different cost measure. The [adaptive scalar lower bound](../kh-sprint-2026-12-19/h1/scalar-adaptive.md) and [batch score obstruction](../kh-sprint-2026-12-19/h1/score.md) use a linear half-indicator exponent in a promise problem. We use neither its large score gap nor an assumption that a later walk reaches that exponent.

For both columns of the table let $h=0$ from scratch, $h=K/2$ after $\tau_*$, and $k=K-h$. We may assume the high $h$ bits fixed throughout. The existing parity checks cost at most one equation per site. Count these equations in lower bounds on the new work, then subtract at most $d$ after $\tau_*$. All the low-bit coordinates used below fit in $k$ bits for sufficiently large $K$.

## A transcript bound from allowed cycles

Partition the physical sites into affine cells of dimension $l$, each within one fixed high word. In a cell draw an arc $i\to j$ when all probes at $i$ allow label $j$. On the identity run these conditions are binary linear equations on $j\oplus i$. Ignore loops. Reassigning labels around any union of vertex-disjoint directed cycles gives an actual Hadamard following every adaptive reply.

Take any maximal vertex-disjoint collection of cycles and let $V$ be the vertices it leaves in a cell of size $n=2^l$. They induce an acyclic graph. If $q_i$ equations were used at site $i$, its allowed-label indicator is the product over probed rows $p$ of $1+p\cdot(j\oplus i)$ in $\mathbb F_2$. It has degree at most $q_i$ in $l$ affine coordinates. Restricted to $V$ the indicators are rows of a triangular matrix with diagonal one in topological order. Hence at most $\sum_{b\le t}\binom lb$ such rows have degree bound $q_i\le t$. Two consequences are
$$
 \sum_{i\in V}q_i\ \ge\ l(|V|-n/2),
 \qquad
 \sum_{i\in V}q_i\ \ge\ (l/2)|V|-n\sqrt l/2.                 \tag{1}
$$
Indeed the sum of the $q_i$ is at least the sum of the $|V|$ smallest entries of the binomial multiset with $\binom lb$ copies of $b$. For the first inequality discard at most $l$ per omitted entry. For the second bound the total absolute deviation from $l/2$ by $n$ times the standard deviation. This uses the [cycle and triangular rank argument](../kh-sprint-2026-12-19/h1/identity.md) without a short-cycle truncation.

## Which quadratic is reached?

Use the parameters of [contrast.md](../kh-sprint-2026-12-19/h1/contrast.md) with $m=1$. Thus
$$
 L=\lceil\ln(128d)\rceil,\quad \lambda=\sqrt{2\ln(4d)},\quad
 C=\lceil\lambda e^4\rceil,\quad
 \beta=(10^8LC^2)^{-1},\quad \Theta=4L^2/\beta.
$$
Take $g$ the least power of two at least $10^5\Theta^2$, $q=1/(16\Theta)$, $r_0=\sqrt{1-q^2}$, $\theta_n=.01\,r_0^{-n}$ and $T$ the first index with $\theta_T\ge\Theta$. We are in the branch $d>2g$, with no padding. Write the column address as $(r,e,j)$ for block pair, side $e\in\{0,1\}$ and slot $j\in\mathbb F_2^{\log_2g}$. There are $N=d/2$ paired terms.

At outer state zero the original two orientations of a row have direction inputs $\pm\gamma A_p/\sqrt d$ with
$$
 \gamma=\sqrt d\,\tanh(\lambda/\sqrt d)/C\ \longrightarrow\ e^{-4}.
$$
No entry is discarded. The initial contrast is zero. For shift $s$, modulation $t$, and either rotation sign, the first proposed score on either original label is exactly
$$
 \begin{aligned}
 Y_{s,t}(p)&=\frac{1}{N}\sum_{r,j}(-1)^{t\cdot j}
       A[p,(r,0,j+s)]A[p,(r,1,j)],\\
 H_{s,t}&=\frac1d\sum_p\cosh(\kappa Y_{s,t}(p)),
      \qquad \kappa=\theta_1 q\gamma^2,\\
 F_{s,t}&=\frac{2d H_{s,t}+d\cosh(.01)+2}{3d+2}.
 \end{aligned}                                                   \tag{2}
$$
The last line includes the coordinate vectors and two zero auxiliary inputs. This follows by substituting $P_{s,t}e_j=(-1)^{t\cdot j}e_{j+s}$ into the rotation rule. Thus the score is reached before any ties or previous choices. Its terms are tiny perturbations of one. In the one-label scaling procedure the unscaled call is reached since every half-scale or smaller mean is at most $\cosh(\kappa)/2$ before estimation.

The prescribed comparison accuracy is $1/(10^4T)$ for $F$. In units of $H$, either this accuracy or twice it has size $\epsilon$ with
$$
 \frac{\epsilon}{\kappa^2}\asymp \frac{1}{\ln\Theta}
    \asymp \frac{1}{\ln K}.
$$
Indeed $T\sim512\Theta^2\ln(100\Theta)$, and $\Theta$ grows as $K^4$ up to constant factors. These are asymptotic statements. The small constant $\gamma^4$ in $\kappa^2$ matters greatly at finite sizes. Any smaller requested error inherits the lower bound, and the exact upper bounds below still apply.

### One proposed score and the rotation actually chosen

On the identity, every paired XOR is the same nonzero label $v=(0,1,s)$. Thus $Y_{s,0}=\chi_v$ and $Y_{s,t}=0$ whenever $t\ne0$. The latter are exact minima. A sufficiently accurate near minimizer must also have $t\ne0$ since $\cosh\kappa-1\ge\kappa^2/2$.

Fix the proposed nonzero modulation, or take the shift and modulation returned on this transcript. At each fixed high word, partition sites by **side and modulation sign of their pair**. The cells are affine of dimension $k-2$. Use (1). Move the selected cycles on only one of the four side and sign classes, across all high words. If $fN$ sites move, exactly $fN$ pairs change. Each changed pair has XOR different from $v$, as its partner was fixed. All its original terms had the same sign. Therefore the Walsh coefficient of the new $Y_{s,t}$ at $v$ has magnitude $f$. It follows that
$$
 H_{s,t}\ \ge\ 1+\tfrac12\kappa^2 f^2.                        \tag{3}
$$

For a fixed score returned within $\epsilon$ on both completions this implies $f\le2\sqrt\epsilon/\kappa$. In particular exact evaluation forces no such cycles. For the **chosen** rotation compare to a competing move. At any table and fixed shift, averaging $Y_{s,t'}(p)^2$ over all modulations gives at most $1/g$, by character orthogonality applied to the $g$ slot means in $[-1,1]$. Since $\cosh(\kappa y)\le1+(\cosh\kappa-1)y^2$ for $|y|\le1$, the minimum $H$ is at most $1+(\cosh\kappa-1)/g$. An $\epsilon$-minimizing move thus requires
$$
 f\ \le\ R=\sqrt{2\big(\epsilon+(\cosh\kappa-1)/g\big)}/\kappa.
$$
This bound is $o(1)$, also for the walk's tolerance. It holds separately for every one of the four classes. At most $4NR=2dR$ sites can have been removed in total in the minimizer argument. Using the first bound of (1) gives
$$
 (k-2)d(1/2-2R)-d\,\mathbf 1_{h>0}
$$
as a lower bound for new probes. The fixed-score result uses the same expression with $R=2\sqrt\epsilon/\kappa$.

For the matching upper choose $s=0$ and let $t$ test one slot bit. Probe every zero bit of each site in the remaining $k-2$ dimensions other than this bit and the side. The count argument for $\tau_*$ fixes all of them. In each remaining four-site plane the four labels XOR to zero, so the two pair products agree at every row. Opposite signs cancel. The label mean $H_{s,t}$ is exactly one. The full score $F_{s,t}=1+d(\cosh(.01)-1)/(3d+2)$ includes the coordinate terms. The rotation minimizes on every such completion. For a prescribed shift and nonzero modulation use the affine planes spanned by the pair displacement $v$ and a slot displacement on which the modulation is negative. Use a basis of $k-2$ linear forms vanishing on those two directions, probing their zero values instead. The same count applies. This costs $d(k-2)/2$ new probes. In particular the exact cost of the single proposed score from scratch is $d(K-2)/2$. For exact minimization from scratch the lower bound differs by $O(dK/\sqrt g)=o(d)$.

If a probe in a certificate disagrees, read the basis rows, recover the permutation and compute the scores. All upper bounds here and below allow this branch. Under the promise all the sums of paired characters can be computed by collecting XOR coefficients and taking Walsh transforms. More generally, during the first stage there are only $O(dg)$ within-pair-of-blocks quadratic terms, so expanding their coefficients and transforming them also costs $d\,\mathrm{polylog}(d)$ per proposal. The number of proposals is polylogarithmic.

### A small exact failure of the proposed choice

Use the algebra of (2) at $d=16,g=4$ with bits $(r,e,j_1,j_2)$ and $a=(r,e)$. Here $g$ illustrates the rotation family at small size, outside the production parameter rule. The transcript $\tau_*$ admits swapping $0000$ and $0001$. Both have $a=0$. For $s=0$ and modulation $j_1$, two of eight pairs change. Their signs agree, giving
$$
 Y=\tfrac14(\chi_{0101}-\chi_{0100}),\qquad
 H=\tfrac12(1+\cosh(\kappa/2)).
$$
Modulation $j_2$ cancels exactly before and after the swap. Hence a previously minimizing move has become strictly worse while the same mask $(-1)^{rj_1+ej_2}$ still has optimal peak on every compatible table. Swapping opposite modulation colors instead would cancel the changes. This is why the unilateral cycles were restricted to one color.

## Skipping minimization still costs probes

Consider just the first full stage of the direction construction. Require one common $g\times 2g$ linear map $B$ on every block pair with $BB^\top=2I_g$. Put
$$
 Q=B^\top B-I_{2g},\qquad \delta=\beta/(4L)=L/\Theta.
$$
The matrix $Q$ is a symmetric orthogonal involution. Every sequence of the prescribed common rotations followed by retaining and rescaling has this form. The endpoint requirements on the coordinate vectors and flat input are precisely
$$
 |Q_{jj}|\le\delta,\qquad
 \left|\sum_r A_{p,r}^{\top}Q A_{p,r}\right|
       \le d\delta/\gamma^2\quad\text{for every }p,              \tag{4}
$$
where $A_{p,r}$ is the $2g$-vector on pair $r$. The additional two zero rows impose nothing. We allow **any** such common $B$, with no prescribed minimization path.

### Lower bound by correlated choices of compatible permutations

Here $j$ denotes a full slot including side, with $2g$ possibilities. Fix the high word and slot and allow cycles on the remaining $l=k-\log_2(2g)$ bits of $r$. Select cycles as in (1), and call their joint permutation at slot $j$ the map $\rho_j:r\mapsto\rho_j(r)$. Let $M_r$ be the set of slots moved at block $r$, and $U$ the total number of unmoved sites. At each slot choose either identity ($\xi_j=+1$) or all its cycles ($\xi_j=-1$). Every choice is a permutation satisfying the transcript.

Evaluate a row $(u,0)$ with all slot-frequency bits zero. On block $r$ the common factor $\chi_u(r)$ disappears from the quadratic. The remaining sign at slot $j$ is
$$
 Z_j=\frac{1+\chi_u(\Delta_j)}2+
      \xi_j\frac{1-\chi_u(\Delta_j)}2,\qquad
 \Delta_j=r\oplus\rho_j(r).
$$
Compare two laws for $\xi$, using the same law across all blocks. The first has independent uniform signs. The second uses signs of centered jointly Gaussian variables with covariance
$$
 I+(Q-\operatorname{diag}Q)/2.
$$
This matrix has diagonal one and is positive semidefinite by the operator norm bound $\|Q-\operatorname{diag}Q\|\le2$. Both sign laws have zero means. For $i\ne j$ the second has correlation $c_{ij}=(2/\pi)\arcsin(Q_{ij}/2)$, since the probability of opposite signs of two projections is their angle divided by $\pi$ by planar rotation symmetry. Thus $Q_{ij}c_{ij}\ge Q_{ij}^2/\pi$.

Subtract the independent expectation of the quadratic from the correlated one and average over uniform $u$. The coefficient of $Q_{ij}c_{ij}$ is the probability that both $\chi_u(\Delta_i)$ and $\chi_u(\Delta_j)$ are negative. It is at least $1/4$ when both displacements are nonzero, even when equal. All diagonal contributions cancel. By (4) the difference of the two expectations is at most $2d\delta/\gamma^2$. Consequently
$$
 \sum_r\sum_{\substack{i,j\in M_r\\i\ne j}} Q_{ij}^2
       \le 8\pi d\delta/\gamma^2.                              \tag{5}
$$
This use of random variables only proves existence of a conflicting completion if the inequality fails. No randomized estimator is assumed.

The sum including the diagonal is at least $d-2U$, since every row and column of $Q$ has squared norm one and removing a slot costs at most two. Reinserting the diagonal costs at most $d\delta^2$. Therefore $U\ge d(1/2-4\pi\delta/\gamma^2-\delta^2/2)$. The unmoved vertices in each cell are acyclic. Summing the second bound of (1) gives at least
$$
 (l/2)U-d\sqrt l/2-d\,\mathbf 1_{h>0}
       \ \ge\ dk/4-o(dK)
$$
new probes. Commonality across blocks matters in (5). Independent maps per block would need a different argument.

### Matching construction and its place in the rotation walk

Probe the zero side bit at every left site. On the left half probe all zero bits of the other $k-1$ unfixed coordinates. The count argument first fixes the halves, then fixes the entire left half pointwise. This costs $d/2+d(k-1)/4$ probes. Let $P$ be the normalized order-$g$ Walsh transform with arbitrary column signs. Use $B=[I\ P]$. On each block the known left signs are a Walsh character times an overall sign. Applying $P^\top$ to them gives a single nonzero entry of magnitude $\sqrt g$. The right signs are arbitrary. Thus the diagonal contrast is zero and the normalized input contrast has magnitude at most $\gamma^2/\sqrt g<\delta$. This proves the matching endpoint bound for arbitrary common maps.

Even the actual finite rotation alphabet can achieve this cost if individual comparisons are skipped. Here are details to distinguish that claim from reachability by minimizing moves. Define
$$
 R(P,x)=\begin{pmatrix}\cos x\,I&\sin x\,P\\-\sin x\,P^\top&\cos x\,I\end{pmatrix},
 \qquad \alpha=\tfrac12\arcsin q .
$$
One permitted step is $R(P,\pm\alpha)$ for a signed permutation $P_{s,t}$. Let $J_b$ flip slot bit $b$ and multiply by its original sign $(-1)^{j_b}$. These commuting skew-symmetric permutations act by $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ on their own bit. Conjugating $R(J_b,x)$ by $R(I,\pi/4)$ gives $\operatorname{diag}(e^{xJ_b},e^{-xJ_b})$ by block multiplication.

Choose integers $a,b_0$ nearest to $\pi/(4\alpha),\pi/(8\alpha)$ respectively and $c$ nearest to $\pi/(4\alpha)$ with the parity of $T$. Form
$$
 D_0=R(I,a\alpha)\left(\prod_b R(J_b,b_0\alpha)\right)R(I,-a\alpha),
 \qquad R_0=D_0R(I,c\alpha)D_0^{-1}.
$$
Execute the factors from right to left, expanding integer angles by repetition. Nearest multiples can be chosen by iterating the given two-dimensional rotation and comparing dot products with the target unit vectors, whose coordinates use square roots only. Stop at the first decrease, stepping by two for the parity restriction. The construction uses $O(\Theta\log g)=o(T)$ steps and has the parity of $T$. Fill the remainder by adjacent inverse pairs.

Replace just the two conjugating angles in $D_0$ by $\pm\pi/4$ to obtain $D=\operatorname{diag}(U,U^{-1})$, $U=\prod_b e^{b_0\alpha J_b}$. The operator error is at most $\alpha$. Hence $R_0$ differs by at most $3\alpha$ from $D R(I,\pi/4)D^{-1}=R(U^2,\pi/4)$. During padding the error is at most $4\alpha$. The transform $U^2$ is a tensor product of two-dimensional rotations at angle within $\alpha$ of $\pi/4$. On a signed two-entry character, the transpose of each has output $\ell_1$ norm at most $\sqrt 2(1+\alpha)$ by the sine and cosine addition formulas. The previous Walsh bound thus becomes $\gamma^2(1+\alpha)^{\log_2 g}/\sqrt g$.

Every input vector here has norm at most one. A rotation error $4\alpha$ changes the contrast by at most $8\alpha$, by expanding the two quadratic forms with middle matrix $\operatorname{diag}(I,-I)$. During padding and at termination, all scaled contrasts have magnitude at most
$$
 \theta_T\left(8\alpha+(1+\alpha)^{\log_2g}/\sqrt g\right)
 \le 1/4+1/\sqrt{10^5}+o(1)<.3 .
$$
Indeed $\theta_T/\Theta\to1$ and $\alpha\sim1/(32\Theta)$. During the initial synthesis $\theta_n=.01+o(1)$ since the step count times $q^2$ tends to zero, so orthogonality already bounds every scaled contrast by $.02$. The endpoint follows since $.3/\Theta<\delta$. All chosen means stay below $\cosh(.3)<1.1$. This path respects the energy and score bounds. It need not obey the minimizer rule.

## How the transcript objective controls an exponential average

This comparison works for **any nonempty family of raw Hadamard completions** and any bank of $m$ nonzero normalized real inputs $u_i$. Zero inputs can be omitted. For fixed signs $s$ put $z_{ip}=\sum_j A_{pj}u_{ij}s_j$. For $b>0$ set
$$
 \phi(x)=\cosh(b\sqrt x),\qquad
 E_b(\tau)=\min_s\max_{A\in\mathcal C_\tau}
       \frac1{md}\sum_{i,p}\cosh(b z_{ip}).
$$
Each input has $\sum_p z_{ip}^2=d$. For $D=D_X(\tau)$ and $d>1$,
$$
 \phi(1)+\frac{\phi(D^2)+(d-1)\phi((d-D^2)/(d-1))-d\phi(1)}{md}
 \ \le\ E_b(\tau)\ \le\ 1+\frac{\phi(D^2)-1}{D^2}.           \tag{6}
$$
For every mask some completion has a peak at least $D$. The function $\phi$ is strictly convex by its power series. At a fixed peak apply Jensen to the remaining $d-1$ outputs of that input and separately to each other input. The resulting bound increases with the squared peak above one, by monotonicity of $\phi'$. For the upper bound take a mask achieving $D$ and use the secant of $\phi$ on $[0,D^2]$. This proof uses one actual completion at a time. It does not sum unrelated worst rows from different completions.

In particular $E_b=\cosh b$ exactly when $D=1$. The gap on the left is at least $b^4(D^2-1)^2/(24m(d-1))$ by retaining the quadratic term of the power series and using convexity on the remaining terms. The exponential average here has no per-coordinate cutoff. Its precise relation to the actual outer estimator in the flat case follows below.

### The outer minimum over a whole cube

For one flat bank with $d>1$ put $t=\tanh(\lambda/\sqrt d)$, and let $y\in[-\rho,\rho]^d$, $0<\rho\le1$. In this regime every entry is retained. Write $\ell_j=\operatorname{atanh}(t y_j)$, $\eta=\operatorname{atanh}(t\rho)$. Pairing orientations in the [outer product potential](../kh-sprint-2026-12-19/h1/contrast.md#rounding-with-relative-steps) gives
$$
 F_A(y)=\frac{\frac1d\sum_p\cosh((A\ell)_p)}
                  {\prod_j\cosh(\ell_j)}
  \ \ge\ \frac{\cosh\|\ell\|_2}{\cosh(\|\ell\|_2/\sqrt d)^d}
  \ \ge\ \frac{\cosh(\sqrt d\,\eta)}{\cosh(\eta)^d}.           \tag{7}
$$
The numerator uses Jensen and $A^\top A=dI$. The denominator uses concavity of $\log\cosh\sqrt x$, since $\tanh v/v$ decreases for $v>0$ by strict concavity of $\tanh$ there. The same monotonicity gives the last inequality, strictly when $\|\ell\|_2<\sqrt d\,\eta$. Equality throughout is equivalent to $y=\rho s$ with $s$ a sign mask and $|(As)_p|=\sqrt d$ for every $p$. Thus one point attains the lower bound simultaneously on all completions exactly when $D_X(\tau)=1$. At the vertices the minimax score is exactly $E_{\sqrt d\,\eta}(\tau)/\cosh(\eta)^d$.

### Zero more probes for all outer direction choices after $\tau_*$

Use the common mask $s$ already found. Choose $g$ distinct high-word characters, including the constant, and set $v_z(i)=s_i\chi_z(a)$ for $i=(a,b)$. They are orthogonal sign vectors. On every compatible completion each has all transformed magnitudes $\sqrt d$ by the same calculation as for $s$. The argument below also works for any family with $g$ known mutually orthogonal masks having this simultaneous property.

At every outer state $y=\rho s$, $0\le\rho<1$, the direction input for row $p$ and orientation $\sigma$ is
$$
 w=\sigma V A_p+U s,\qquad
 V=\frac{t(1-\rho^2)}{C(1-t^2\rho^2)},\qquad U=-\rho t V.
$$
Here $|V|\le1/\sqrt d$, $|U|\le\lambda/d$. The directions satisfy condition (1) of [the reduction](../kh-sprint-2026-12-19/h1/contrast.md) directly, including its auxiliary rows. Indeed the $V$-square contributes $dV^2$ both to the true norm and to the average squared projections. Only the constant character pairs nontrivially with $s$. Consequently
$$
 \left|\frac1g\sum_z(v_z\cdot w)^2-\|w\|_2^2\right|
   = (d/g-1)\left|dU^2+2\sigma VU(A_p\cdot s)\right|
   \le\frac{\lambda^2+2\lambda}{g}<\beta.
$$
For $Us$ alone drop the cross term. Coordinate vectors are exact.

With step size $h_*$ of the outer walk, continue in direction $+s$ to $\rho' s$ where $\rho'=\rho+h_*(1-\rho^2)$. Every sign-direction proposal belongs to $[-\rho',\rho']^d$. Equation (7) shows that this continuation minimizes $F_A$ there for every completion. It simultaneously minimizes the survival score since every coordinate has maximum allowed absolute value. Starting at zero and continuing this way gives a path of exact outer minimizers, ending with the common mask upon rounding. Generating the directions costs $O(dg)$ work. They can be reused for the polylogarithmically many steps. In this example the mask itself was available immediately.

This bypass replaces the inner procedure. It does not assert that minimizing rotations produce these directions. In fact (5) precludes certifying even their first required intermediate stage with the same transcript.

## A common HS mask can precede every bounded final score

Take $d=n^2 B$ with $n=2^h$ and $B=2^r$. Split each address as $(a,b,c)$ with $h,h,r$ bits. Run the same certificate as for $\tau_*$, fixing $a$ by its zero bits and reading $a\cdot b$, leaving $c$ free. Call the identity transcript $\tau_r$. Its compatible permutations are exactly independent permutations within the nonempty cells of fixed $a$ and $a\cdot b$. There are at most $2n$ cells. The common mask $s_0=(-1)^{a\cdot b}$ is invariant. Its normalized Walsh magnitudes equal $\sqrt B$ on the $d/B$ frequencies with zero $c$-frequency and vanish elsewhere. Hence $D_X(\tau_r)\le\sqrt B$.

Suppose $Q$ more scalar probes have been made on identity replies. For **any** proposed mask $s$ we can concentrate at least a fraction
$$
 \omega=\max(0,\,1-2/n-4Q/d)
$$
of its transformed squared norm on these same $d/B$ frequencies in one compatible completion. To see this, fix pointwise all columns touched by the extra probes. Within each cell arrange the remaining signs in sorted order on the free labels, in an order keeping the $c$-fibers (fixed $a,b$) consecutive. This is an allowed permutation. Apart from the fixed columns, at most one fiber per cell can be mixed.

In label coordinates the orthogonal projection onto these frequencies is averaging each $c$-fiber. Each mixed fiber of the free positions loses at most $B$ squared norm. On every other fiber, approximating by the common free sign costs at most four per fixed column, including by choosing either sign if none are free. Averaging minimizes this loss. The total loss is therefore at most $2nB+4Q$. Orthogonality transfers the same relative bound to the normalized transform. In particular $D_X(\tau_r)\ge\sqrt{B(1-2/n)}$ for $n\ge2$ by taking $Q=0$.

For the final flat-bank estimator, Jensen on these $d/B$ frequencies and the trivial lower bound one elsewhere give, on that completion,
$$
 F_A(s)\ \ge\
 \frac{1+B^{-1}(\cosh(\lambda\sqrt{B\omega})-1)}
      {\cosh(\lambda/\sqrt d)^d}.                               \tag{8}
$$
Without extra probes the upper bound from $s_0$ is the same expression with $\omega=1$. Thus the secant bound in (6) can be nearly attained by the optimum over all masks against actual completions. The completion may depend on the proposed mask.

**At width 1024**, take $n=8,B=16$. The common peak is at most $4<\lambda=\sqrt{24\ln 2}$. With $Q=0$, (8) is greater than four. Indeed $\lambda\sqrt{12}>19\ln 2$, and the denominator is at most $4d$. This example concerns the exact formula for the outer score. The reduction's large-constant implementation would take its small-order scan branch here.

**Additional cost.** For each growing $r$ take the smallest $h\ge0$ with $\lambda^2=2\ln(4n^2B)\ge B$. Then $\lambda^2=B+O(1)$ and $n$ tends to infinity. At $Q=0$ the lower bound (8) grows as $\Theta(d/B)$, even though $s_0$ meets HS. More generally, to have $F_A(s)\le4$ on all completions, (8) and $\cosh(\lambda/\sqrt d)^d\le e^{\lambda^2/2}$ require
$$
 \lambda\sqrt{B\omega}\le\lambda^2/2+\ln(8B),\qquad
 Q\ge (3/16-o(1))d .
$$
Any fixed positive upper cap gives the same asymptotic lower bound.

Conversely for $r\ge2$, at each site with $c_1=c_2=0$ probe these two bits. This costs $d/2$ probes. Identity replies keep this quarter invariant by bijection. Reverse $s_0$ on that quarter. On the two bits the pattern with one negative has all Walsh magnitudes two, so the new mask is invariant and has normalized peak $\sqrt B/2$ on exactly $4d/B$ frequencies. Its score tends to zero since the numerator in (7) is at most $1+(4/B)\cosh(\lambda^2/2)$ and the denominator is $e^{\lambda^2/2+o(1)}$ by Taylor expansion. This proves the matching order of extra probes. Recover the permutation on a mismatch as before. The quarter flip is a certificate under this family, and (8) concerns any deterministic output on the fixed transcript. It imposes no requirement on an HS selector to produce a bounded score.

## What to test next

The cheapest discriminating test is the two-label swap at 16 above. Recompute all 16 row contributions for both modulations before and after the swap. A changed reply, a changed common peak, or a nonzero contrast for the competing modulation would falsify that example. For the endpoint proof, the sensitive test is that each pair of moved slots contributes with the same sign in (5), including equal displacements. For the construction, independently check the conjugation with a skew bit flip and the parity of the step count. These finite tests can check identities. The parameter thresholds are asymptotic.

For (8) the cheapest test is to sort arbitrary signs in the $n=8,B=16$ cells after deleting a specified set of probed columns, then check the squared energy at zero $c$-frequency and preservation of every reply. The [unrestricted transcript example](score-gap.md) gives a related separation on another bank. Its certificate uses only four columns. Neither this promised mask nor [the marked Paley results](../../records/f075e6ee-fa09-419b-8feb-cfa1fcc7cc8c.md) supplies a certificate on all raw completions.
