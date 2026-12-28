# Independent review of one shared bit per Gaussian row

**Verdict.** I support the sharp two-task budget law in [the revised note](../../shared/theory/one-bit-source.md) at the revision in [inputs.sha256](inputs.sha256). I checked both inequalities, the rate and the exceptional budgets. The [supplied program](../../shared/theory/one_bit_source.py) reproduced [its saved output](../../shared/theory/one_bit_source.txt) byte for byte. The [independent checker](check.py) uses sign cells and polynomial identities. Its [output](check.txt) also reproduced exactly.

This is partial evidence for [the finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The criterion asks about several regimes and instance invariants. Here the gain is for a known Gaussian source, averaged over draws and coins. Its invariants include the relative eigenspaces of two weighted second moments. A fixed matrix instance, a measured model workload, general joint vector codes, paid sample-dependent transforms and nested-lattice side information all require additional arguments.

## Information and normalization

Take positive row count and dimension, nonnegative integer field lengths fixed before drawing the matrices, and a joint random seed $C$ independent of the entire source. The seed may contain correlated tapes. Revealing all of it can only lower the best decoder risk. For fixed $C$, observing the row bits $U$ restricts each row to its own cell. For fixed $(C,U)$ each private label restricts one column to its own cell. Given the seed, the conditional law at any positive-probability transcript therefore factors across rows and columns. In particular, the row posterior still uses only its own bit and $C$. Even private encoders that adapt to $U$ cannot use their labels to transmit further information on a row. This argument requires independent columns across **both** tasks.

For $g=G^{-1}w$ the mean is zero. For each fixed $C$ and nonconstant bit with success probability $p$, write $d=\mathbb E[g1_{\{L=1\}}\mid C]$. The two posterior vectors are $d/p$ and $-d/(1-p)$. Thus their mean squared norm is $\|d\|^2/[p(1-p)]$. If $d=0$ or the bit is constant the gain vanishes. Otherwise project along $d$ to a standard normal $Z$. For the upper tail of mass $p$,
$$
(Z-t)(1_{\{L=1\}}-1_{\{Z\ge t\}})\le0.
$$
Taking expectations gives $\|d\|\le\phi(t)$. Cauchy–Schwarz on the square roots of the two integrands $e^{-x^2/2\pm tx}$ over the positive half-line gives the claimed $\Phi(t)\Phi(-t)/\phi(t)^2\ge\pi/2$. The sign achieves equality. The revised centering condition matters. Adding a nonzero mean to a vector independent of a fair bit leaves its explained covariance zero but makes the uncentered numerator nonzero.

At fixed $(C,U)$ the column in any specified direction has its original Gaussian law. For a positive variance, standardize the scalar projection. Its posterior mean given its label has at most $2^b$ values, even when the label uses other coordinates. Replacing that assignment by nearest reconstruction among the same levels only decreases squared loss. Orthogonal projection in mean square then bounds the posterior second moment by $\eta_b$. The existence proof works because pointwise nearest squared distances converge along the extended-real subsequence. Having no finite limit level would force infinite limiting risk by Fatou. With at least one finite limit, the same inequality gives risk no higher than the infimum. Replacing occupied cells by their conditional means preserves optimality. This also covers the single level $b=0$.

Write $h_r=\mathbb E[g_r\mid C,U]$ and $v_r=Gh_r$. At fixed $(C,U)$ the product posterior mean equals the conditional mean of $v_r^\top y_{tj}$ given its private label. Its conditional second moment is at most
$$
(v_r^\top\mu_{tj})^2+\eta_{b_{tj}}v_r^\top\Sigma_{tj}v_r .
$$
For zero projected variance only the first term survives, regardless of the number of bits. The unconditional target second moment is $\mu_{tj}^\top\Gamma\mu_{tj}+\operatorname{tr}(\Gamma\Sigma_{tj})$ per entry. Summing columns and averaging rows gives the stated $T_t$ and a single $P=\sum_r\mathbb E[h_r h_r^\top]/(m\alpha)$ of trace at most one. Bounding each direction separately is a relaxation for mixed row directions. For the attaining line $u$ all directions are proportional to $Gu$. Gaussian regression on the standardized projection gives the stated vector centroids, also for singular covariances. Both factors then attain their posterior means with exactly the charged fields. The mean contribution gains one factor $\alpha$, while a centered binary column gains two. There is no extra division by the number of columns.

## Independent rank argument and dual endpoints

Fill unused trace with any positive semidefinite increment to trace one. Neither gain decreases. The feasible trace-one section is compact and convex when $z\le\beta$, and the maximizing face has an extreme point of that section. If such a point has rank $r\ge2$, symmetric perturbations within its range have dimension $r(r+1)/2\ge3$. Some nonzero perturbation preserves both trace and second gain. Small perturbations of either sign remain positive semidefinite, contradicting extremality. Thus one real unit vector suffices, without any assumption that the two matrices commute.

The resulting value $F$ is concave and nonincreasing in $z$ by mixing feasible matrices. At $z<\beta$ choose a finite supporting slope $-\lambda\le0$. Applying its inequality at $u^\top H_2u$ gives $u^\top(H_1+\lambda H_2)u\le F(z)+\lambda z$ for every unit $u$. The opposite bound follows by testing a feasible maximizer. This covers a slack budget and repeated eigenvalues. At $z=\beta$ equality in the second gain forces support in the top eigenspace. As $\lambda$ grows, maximizing vectors have second deficit at most $\|H_1\|/\lambda$. Their limit points lie in that space and the dual penalty is nonpositive. This proves equality at the endpoint. If $\beta=0$ then $H_2=0$ and the budget is feasible precisely for $B\ge T_2$.

For the normalized oblique example express a competing line as $(a+t a_\perp)/\sqrt{1+t^2}$ with $a_\perp=(4/5,-3/5)$. Its gains are $q_1=(3+4t)^2/[25(1+t^2)]$ and $q_2=1/(1+t^2)$. The identity
$$
32/25-q_1-(14/25)q_2=(4t-3)^2/[25(1+t^2)]
$$
also holds by continuity at the missing line. Equality at $t=3/4$ gives $(576/625,16/25)$. At threshold one the primal value is $9/25$. In this basis the dual slack for that value has first diagonal zero and off-diagonal $-12/25$, hence negative determinant for every finite multiplier. For perpendicular axes the sum of normalized gains is exactly one, giving the tied case with multiplier one.

## Three tasks and information about the chosen line

Use coordinates $(x,\sqrt3 y)$ and rotate a line into the sector $0\le y\le x$, permuting the tasks. The gap between $1/4$ and the squared projection onto the 120-degree axis, multiplied by $4(x^2+3y^2)$, is $6y(x-y)\ge0$. The first axis attains a minimum of $1/4$. For $m=1$ this also bounds every deterministic binary row encoder since the covariance of its posterior mean has rank at most one. Summing all three projectors gives $3I/2$, so the trace bound limits the minimum normalized gain to $1/2$ even with coins.

For $y_t=a_t Z_t$ the private sign of $a_t^\top y_t$ reveals the same latent sign for **every** choice of row line. The decoder multiplies the two signs by $\alpha u_r^\top a_t$. This directly checks the correction to the original claim about private access to the coin. Choosing uniformly from a public pair of orthogonal lines achieves $1/2$. So do the fixed row angles $j\pi/m$ for every $m\ge2$ since the doubled-angle roots of unity sum to zero. The checker verifies two and three fixed rows exactly. The distinction is between one fixed line and several lines. Randomness is unnecessary with enough rows in this example.

## Independent transcript test

The checker uses $G$ with diagonal two and off-diagonal one, two whitened rows and independent columns $y_t=\mu_t+a_t Z_t$. The pairs $(G\mu_t,Ga_t)$ are $((0,-3),(3,0))$ and $((2,1),(3,3))$. Thus $T_1=18$ and $T_2=23$. A fair coin swaps which row sends which coordinate sign. Conditional on all six Gaussian signs, independence integrates every absolute magnitude to $\sqrt\alpha$. The checker groups all 128 equiprobable sign and coin outcomes by decoder transcript and squares the resulting conditional means. The first private field is absent, carries the latent sign masked by a known row sign, or carries that masked sign when the row bits agree and a fixed bit otherwise. The second field always carries its own masked sign. In the adaptive case the first gain with the coin revealed is $9\alpha/2+9\alpha^2/4$. Hiding the coin halves it. This exercise checks the direction of the information relaxation and the row normalization. The general converse is analytic.

From the repository root with Python 3.11.15 and its standard library, both comparisons should be silent.

```sh
set -o pipefail
r=artifacts/tc-overnight/reviews/one-bit
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$t/one_bit_source.py" | diff -u "$t/one_bit_source.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```
