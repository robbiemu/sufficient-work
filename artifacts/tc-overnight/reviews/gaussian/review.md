# Independent review of two Gaussian products with one shared message

**Verdict.** I support the [Gaussian region](../../shared/theory/shared-gaussian.md), the [ordinary product schedules](../../shared/theory/gaussian-reuse.md) and the [two-direction formulas](../../shared/theory/gaussian-angles.md) at the [pinned revisions](inputs.sha256). I found no remaining proof gap. The two qualifications about ties and the positive off-diagonal case were made explicit during review. I checked the revised argument and retained boundary tests below.

This is a partial answer to [the finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It gives a matching converse and construction for independent Gaussian blocks with separate fixed-length messages, one for the shared source, known maps and free fixed codebooks. All seeds together must be independent of the source blocks. Loss is expected squared error in the long-block limit. The argument allows the construction to choose its overload rule. It leaves prescribed clipping, prescribed rounding couplings, fixed directional books, nested lattices and reuse of one persistent realization outside its scope. I did not assess novelty.

## Region and achievability

**What a fixed-length message can reveal.** At fixed seeds each positive-probability message cell has a restricted Gaussian density divided by the cell probability. The conditional entropy identity follows by integrating over these disjoint cells. All terms are finite since the Gaussian log density is integrable and there are finitely many labels. A zero residual variance in a nonzero direction would make that projection finite valued. Thus $K_i=I-A_i$ is positive definite. Comparing with a product normal centered at the message means works even when a cell couples sites. Averaging its quadratic cost over messages gives $\operatorname{tr}(K_i^{-1}K_i)=p$ at site $i$. Hence $\sum_i\rho(A_i)\le H(J)$, also for each private input with its own dimension.

Conditioning on all messages at fixed seeds gives a product **across sources**. Squaring the conditional product mean and integrating over the independent messages gives exactly the trace gain. Revealing seeds favors the estimator, so averaging these bounds remains valid for hidden or correlated seeds. Averaging the two covariances separately over seeds before taking their product would generally fail.

**Closure.** At block budget $L$ bits each residual eigenvalue is at least the residual determinant, hence at least $2^{-2L}$. The fixed-length five-coordinate image can therefore be restricted to a compact set. Affine dependence reduces every finite average to six points and compactness handles arbitrary seed mixtures. In a sequence of six-point representations with bounded mean rates, every weight bounded away from zero forces its own rates bounded above. The gains satisfy $0\le g_t\le V_t$ even when $0\preceq C\preceq I$. Atoms with weights tending to zero can therefore lose cost but cannot carry limiting gain. This justifies discarding them and gives simultaneous closed loss inequalities for both limsups. The same argument works for convergent budgets in the price proof.

**Construction.** For the Gaussian shell write $T=\|X\|^2/m$. Its outside probability is at most $2/\sqrt m$ since the event implies $|T-1|\ge m^{-1/4}$. The discarded second moment is at most $\sqrt{(1+2/m)2/\sqrt m}$. On the shell the lower cap bound times the number of nonzero labels grows exponentially for fixed $\beta<\sqrt c$, even after flooring and reserving the zero label. A nearest direction costs at most $1+c-2\alpha\sqrt c+o(1)$ per coordinate on a hit. The misses cost uniformly bounded error there. The chosen deterministic book and its posterior decoder consequently have $\liminf \bar c\ge c$. Jensen and the bit bound give $\bar c\le c$. Strong convexity supplies the essential control
$$
\overline{(c_i-c)^2}\le 4\ln(2)f'(c)(c-\bar c).
$$
This holds for each fixed finite rate, with the zero-rate case immediate. The overload cell is radial and its posterior mean is zero.

Independent scalar fields in each eigenbasis give diagonal posterior second moments. The displayed estimate summed over finitely many components controls mean squared Frobenius error. Cauchy–Schwarz and boundedness then control both trace products with the very same left field. For a mode of size $m_j=\lfloor n\theta_j\rfloor$ the sum of component lengths is at most $m_j\rho(C_j)$. Summing and using integrality stays within the floored block budget. Fewer than six unused sites have negligible cost in the average loss.

**Matrix check.** Each output entry selects one diagonal row block and one diagonal column block. Summing the bilinear traces over all entries gives the trace at the two block averages. In a common basis diagonalizing the left average, Hadamard followed by the scalar arithmetic-geometric mean bound gives $\det(I-C_G)\le\det(I-A)^m$. The private factors satisfy their own bounds. Block repetition attains equality. The independent check uses nonzero cross-block covariances and different private dimensions. The two normalized gains are $169/3750$ and $981/5000$.

**Finite-length boundary.** For an ordinary scalar product with one bit per field at length one, each nonconstant message restricts the Gaussian to proper cells. Its conditional density cannot equal a full-support comparison Gaussian, so the entropy inequality is strict. A constant message has zero capture. At every fixed seed each capture is therefore strictly below $3/4$, and the gain stays below $9/16$ after averaging. The latter value is attainable in the limit. This also explains why a finite-block converse alone would be insufficient.

## Ordinary multiplication and the dual certificate

After diagonalizing $A$, choosing one common coordinate reproduces both traces divided by $p$. Hadamard can only lower the charged private rates in passing to those diagonal entries. Isotropic repetition reverses the construction. The result uses bits per input entry and loss divided by $mk_tp$.

Let $V$ be the weighted optimum, $d$ the positive budget vector in natural coordinates and $\pi$ a supporting price. A vertical support is excluded by the interior of the budget domain. Monotonicity forces nonnegative prices. Every mode of cost $z$ and weighted gain $g$ satisfies
$$
g-\pi\cdot z\le V(d)-\pi\cdot d .
$$
Averaging over an optimum forces equality on its support and exhaustion of each priced budget. A positive-gain atom exists since the three budgets and both weights are positive. If any price vanished, increasing that atom's corresponding rate would strictly improve its priced objective. This proves strict positivity of all prices.

At fixed $x$ the private optima are unique. The order $S_1\ge S_2$ forces $a_1\le a_2$ by averaging the threshold formulas. On each nonempty active interval, writing $b=1-e^{-x}$, a stationary point solves
$$
Wb^2-(W+Q-p_0)b+Q=0 .
$$
The derivative of the objective has sign opposite to this quadratic. Only the larger root can give a maximum, including a possible right endpoint. A double root has negative derivative of the objective immediately to its left and cannot maximize there. The derivative is continuous at activation. When neither task is active, the priced objective decreases strictly so only idle can maximize it. This independently gives at most one solo mode and one joint mode. The difference between their first private rates is $L$. The second activation threshold gives $S_2/v\le L$ and the first private budget gives $vL<S_1$.

For a one-coordinate supporting weight, perturb by a small positive secondary weight. The perturbed secondary gain is at least the best secondary gain at maximal primary gain. Compactness and bounded gains give the lexicographic limit. Every Pareto schedule spends all budgets since slack improves a gain at some site with positive complementary rate. Consequently a disappearing joint mass cannot take the whole second private budget with it. If both masses survive, shared spending keeps $r_2>0$ and the bounds on $L$ keep $0<r_1<r_2$. A positive shared rate with both private rates zero could be moved to the joint mode to improve the gains. This excludes the degenerate solo endpoint. Equal private rates preclude the solo mode. With only one positive private budget the one-task calculation applies.

**Necessity example.** At $b=3/4$ and $9/10$ the stationary prices both equal $1/4-a/3$ by substitution. At these two points $Wb^2>Q$ for the respective active sets. The height difference is affine because the terms involving $a\ln a$ cancel. I bounded each height separately using $-\ln(1-t)=\sum_{k=1}^{64}t^k/k+\epsilon$ with $0\le\epsilon\le t^{65}/(65(1-t))$, scaling by powers of two to get $0\le t\le1/2$. The signs confirm the stated bounds at $0.14,0.15$ and locate the crossing in $(0.1478892165,0.1478892175)$. Throughout that interval the solo height exceeds $0.75-0.15-0.15(1.8)-(1/4-0.14/3)1.4>0$. Thus idle cannot tie. Averaging natural rates gives half the logs of $40,27/(40a^2),9/8$ and averaging gains gives $(33/40-a,1/20)$. Positive prices require full shared spending, which fixes equal masses. Necessity concerns the scalar schedule. For even $p$ the same split can also be placed across coordinates of a single anisotropic matrix mode.

**Unequal budgets.** At $R=S_1=1$ the single-task optimum uses all sites uniquely, forcing constant shared rate. Jensen then gives the cap $3/8$ at $S_2=1/2$. Writing $q=2^{-1/\tau}$, the isolated second task has stationary equation $1-q^2=(q+3q^2)\ln(1/q)$. Rational bisection confirms the fraction $0.799242613$ and gain $0.381680557$ to the shown precision.

## Two directions

**Mode split.** For fixed private captures, discarding the off-diagonal entries of the shared error in an eigenbasis of $C$ preserves the trace and can only increase the determinant. Minimizing $\lambda_+ e+\lambda_-\delta/e$ on $[\delta,1]$ gives both branches of (2), also for rank one. At fixed mean private rate the identity $P=h(T-V)$ makes $P/T^2$ nondecreasing, so there is at most one branch switch. On the first branch $\lambda_+$ is monotone since its crossing of $h$ would require $h(h-V)=0$. Those two exceptional cases give an increasing or constant root. On the second branch $W=T-2\sqrt{\delta h(T-V)}$ is convex. The slopes agree at a switch, which rules out a larger interior value.

The endpoint result allows ties. For $c=r=s=1/2$, every split has $\lambda_+=3/4$, $\lambda_-\le1/4$ and $W=3/8$. Private errors $2/3,3/8$ give an interior example. For the minimax reduction only the **mean** gain needs to be dominated. The mean of two gains bounds the smaller, and replacing a one-sided mode by balanced double rates on half the sites preserves average costs with equal private budgets. This works because $H_c(2r)\ge b(r)$ by isotropic capture on the span.

**Global support.** The switch has value $c$ and slope $(1-c)/2$ in natural units for $c<1$. For $c=1$ only the first branch occurs. The post-switch inequality $x/2>H(x)$ gives strict decrease of $\eta$, including the $c=0$ limit. Thus the fraction derivative changes sign at most once. After maximizing over $y$, the active bracket $\eta(x)+k(\ln(H(x)/q))-1$ decreases from positive to $k(\ln(1/q))-1<0$. Its root $x_0$ maximizes $\psi(x)/x$. The sign at the chosen $u$ gives $u\ge x_0$. For $x\ge x_0$, $\eta\ge1-H/a$ and $k\ge q/H$ imply $H^2\ge aq$, giving the required nonpositive curvature. The line from zero joins tangentially at $x_0$ and dominates the earlier part by the ratio maximum. The supporting plane therefore holds globally, with zero intercept when idle is used.

The unique fraction in (1) concerns the balanced schedule. At $c=0$ and $R=S=1/4$, the optimum fraction is one quarter of the unequal-budget fraction above, by scaling the two rates in the stationarity equation. Both orthogonal directions can be active together for this fraction, or each can run on disjoint sets of this size. Each uses shared rate $R/(2\tau)$ on its own sites. The total fraction with any activity changes while gains and costs agree.

**Directional rate.** When the smaller requested square root is at most $c$ times the larger one, capture along one direction realizes the single-direction determinant bound. Otherwise the span is two-dimensional. Normalizing its Gram matrix reduces the determinant to $\det E/(1-c^2)$, with the complement bounded by its Schur factor. For $z=0$ the diagonal optimum is feasible. For $z>0$ and $y\le x$, $xy<c$ gives $x^2<c/(y/x)$. The remaining positivity inequality reduces to $(y/x-c)(1-cy/x)\ge0$. The AM-GM bound on $\sqrt{d_1d_2}$ gives the adjugate coefficients $-(1-cy/x),-(1-cx/y)$, both negative. The two relative error eigenvalues thus have sum at most two and product at most one.

The restriction to $z>0$ matters. At $c=0$, $x=y=1/2$ a feasible error has diagonal $3/4$ and off-diagonal $-1/8$. Applying that step with $z=0$ would incorrectly force a nonnegative off-diagonal. Hadamard handles this branch directly. The endpoint shared costs reduce to the sum at $c=0$ and the maximum at $c=1$. The orthogonal case allows the product of independent scalar schedules.

## Reproduction

From the repository root, with Python 3.11 and its standard library, run

```sh
set -eo pipefail
review=artifacts/tc-overnight/reviews/gaussian
shasum -a 256 -c "$review/inputs.sha256"
(
    cd artifacts/tc-overnight/shared/theory
    python3.11 -B check_gaussian.py | diff -u check_gaussian.txt -
)
python3.11 -B "$review/independent.py" | diff -u "$review/independent.txt" -
```

I used Python 3.11.15. All six input hashes matched. The [original replay](replay.txt) and the [independent checks](independent.py) matched their saved outputs with empty diffs. The [rational checks](independent.txt) include 100 determinant comparisons allowing excess capture and 2,360 comparisons of feasible gains against full-use planes, with two slope checks at switches. These finite checks complement the arguments above. No simulation or measured performance claim enters the verdict.
