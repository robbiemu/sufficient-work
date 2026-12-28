# Independent review of the uniform cap estimate

**Verdict.** I support (1), the strict joint cutoff for $h=2$ at all fixed $p,q\ge2$, and positivity of the weighted constant $H$. This Codex review checks the [uniform estimate](../../shared/theory/positive-uniform.md) at the hashes in [inputs.sha256](inputs.sha256), against project base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [supplied check](../../shared/theory/check_positive_uniform.py) matched its [transcript](../../shared/theory/check_positive_uniform.txt). The [independent calculation](check.py) also [passed](check.txt). The general assertions depend on the mathematical arguments.

The [source and decoder contract](../../shared/theory/positive-vectors.md#contract) fixes the law and book sizes, permits signed real entries with free precision and keeps the decoder books fixed within each code. Only the encoders can randomize their decisions. The estimates are relative even for a budget gap vanishing faster than any inverse power of the cap. They leave the cap threshold and error constants dependent on the fixed law. This gives a sharp case of the [GF question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Other laws, rate models and transform rules still require separate results.

## Endpoints and stochastic choices

The proposed change of basis has determinant $A^2/6$. Its inverse has rows $(3,6)/(2A)$ and $(-1,6)/(2A)$. The high row $(1,6)$ becomes $(A,A)$, and the low matrix has determinant $\lambda A^2/6$. Its largest absolute entry divided by $A$ is at most $1/2+3/46$ when $A\ge8$. The largest absolute private numerator is bounded by $36+2(A^2-18)=2A^2$. At $\theta=0$ the prescribed zero quotient is valid because only the projection along $g$ is needed. This endpoint permits a singular row. At $\theta=2$ the low second outputs are exact. The low first errors are $\lambda r_j c$, so the upper bound for $d=\sqrt{F_A(B)}$ is $\sqrt\kappa\,\theta_B/(A^2-18)$.

Write $\delta$ for the minimum first-label separation. Every draw has a cell within $\sqrt N d$. When this radius is below $\delta/2$, the $ph$ labeled balls exhaust the $ph$ cells. Missing the designated cell costs at least $(\delta-\sqrt N d)^2$ on that draw, bounding the probability by $u=Nd^2/(\delta-\sqrt N d)^2$. On the remaining event the second error is at least the nearest second error in that row. Thus the mean of the nearest errors is at most $B/(1-u)$ even for a joint stochastic kernel. A local low input has a single shared-row marginal, so two different rows cannot each have mass at least $1-u>1/2$. Taking nearest words independently only relaxes the local converse.

For $h\ge3$ the [mixed rank exclusion](../../shared/theory/positive-vectors.md#what-changing-assignments-can-do) applies uniformly. Every mixed center is outside the closed set of stacked tables of rank at most two, and there are finitely many centers. For the rank and pure projection arguments I also checked the [base review](../positive-vectors/review.md) and [limit review](../positive-limits/review.md).

## Why the errors remain relative

For a pure table the designated high row from the projection bound satisfies $\operatorname{dist}(x,\operatorname{span}a)\ge6\|r\|$. The two perturbed lists stay uniformly independent. Thus both coefficients of the transverse low list are $O(d)$, and the low first loss, counting each cell $q-1$ times, gives
$$
2\sqrt\kappa\,|\beta|\le d(1+O(d)).
$$
The first private book has full row rank, allowing cancellation without inverting the low matrix. The nearest low predictions stay bounded since $B\le B_0$ and there are finitely many draws. The missing high product costs at most $2A^2$ in its second coordinate. Together these give $B\ge(1-u)\Phi(T)$ with $T=2A^2|\beta|+O(d)$ taken as a nonnegative upper bound.

A direct inverse estimate avoids differentiating at the knots. For $0\le T<\theta<2$, project $((\ell-T)_+)_\ell$ onto the unit vector along $((\ell-\theta)_+)_\ell$. On the latter support each entry increases by $\theta-T$, and the unit vector has one-norm at least one. At $\theta=2$ use the single coordinate $\ell=2$. Thus
$$
\sqrt{\Phi(T)}-\sqrt{\Phi(\theta)}\ge\sqrt{h/(2N)}(\theta-T).
$$
For $\theta=\theta_B$ the left side is at most $\sqrt B((1-u)^{-1/2}-1)=O(d^2)$. Hence $\theta_B\le T+O(d^2)$ in all cases. Since $d=O(A^{-2})$, this gives $\theta_B\le A^2d(1+O(A^{-2}))/\sqrt\kappa$. The argument remains valid as $\theta_B$ tends to zero.

For joint encoding with mixed tables at $h=2$, invertibility near the target columns permits normalization by the first private book for the lower bound with relaxed caps. The finite set of second assignments has smooth minimized losses near each center. Every used word has a positive definite normal matrix. Choices with center cost above $C$ are eventually excluded by their positive gap. For the rest, the dual of the first-loss norm has squared value $N\sum\|g_{ij}\|^2/m_{ij}$. Taylor expansion gives
$$
C-B\le H d/\sqrt{1-u}+O(d^2)=d(H+O(d)).
$$
The error scales with the achieved $d$ even for extremely small gaps. For an assignment maximizing that dual norm the proposed direction has squared norm $1/H^2$ and derivative $-1$ with its fitted words fixed. If this branch wins or ties, $\gamma=C-B=O(A^{-2})$. Solving $\gamma=t-Rt^2$ on the small root gives $t/\gamma=1+O(A^{-2})$, and the books remain bounded. Both lower and upper estimates therefore pass to the minimum of the two branches. At the cutoff itself an exact first code suffices.

## Why $0<C<B_0$ and $H>0$ for joint encoding with two first words

A zero mixed cost would force both rows containing lows to use every second word and realize the same $q$ distinct multiples of $z$. The map between rows would fix $z$. In the $(g,z)$ basis its first coordinate scales positively, and the minimum slope in each row is zero. The shear must vanish, repeating a high second coordinate across distinct labels. This is impossible. All mixed minima are attained by least squares, so $C>0$.

I checked the strict witnesses as total squared errors against $NB_0=\sum_{c\in S}c^2$. The common high-only word gives $H_{2,t}-2H_{1,t}=3z$. The crossed pair at $q=2,p=2$ and at $q=3,4$ costs $3313/3600$, $829/240$ and $23557/3600$, respectively. At $q=2,p>2$ the three-row sum is $381/100+9t/5+81t^2/10<4$ even at $t=1/100$. With $q\ge5$, two independent centroid fits plus the two high targets and the common spare use at most five words. Their cost is $10(m^2-1)/(12m)<m$ for $m=q-1$. These cover every fixed pair $p,q$.

Suppose all minimizing assignments are stationary. Ties on a high-only row can be broken toward the same word, as the previous words still attain the global minimum. No retained word is zero by positivity of the normal-equation right side. Multiplying the zero row gradient on the left by $(2,-1)$ and on the right by $P_i^\top(2,-1)^\top$ gives a sum of squared transverse predictions. Hence all predictions lie on the line through $z$, and each high-only row fits exactly.

A word shared by the two rows with lows would have opposite signs in its coordinates. If low slots differ, the two vectors $P_i^\top z$ have their larger components in opposite slots. If slots agree, the common null direction in the first basis coordinate requires high types $1,2$ with equal shifts. Their second basis coordinates have ratio $(9-2t)/(3-t)\ge3$, while the low ratio is two. Thus $P_i^\top z$ are independent in either case. The word normal equation forces both multipliers to be means in $[1+1/m,3]$. Opposite signs in the first case and a ratio at least three in the second exclude sharing. Each low row now fits centroids. For sharing with a high-only row, put the low slot first and write the low row’s word as a positive multiple of $(-R,1)$ with $R=a_H(1+2t)/a_L$. The separation of the three type ratios gives $a_2-Ra_1\le0$ in the high-only row. Its multiplier before the positive scale is at most $3(R-1)$, strictly below the low row's $6a_H-3-a_Ht$ by at least $a_H(3-7t)$. It cannot attain three.

For disjoint words the small cases $q=2,3$ contradict the explicit witnesses by counting or by the one-center cost. For $q\ge4$ and $k\le k'$ as in the proof, deleting the minimum of a cluster of size $s\ge3$ saves at least $s(s-1)/(4m^2)>1/m^2$. If every cluster is smaller, counting forces pairs and the pair containing $3$ costs at least $1/2$. Translating the surviving lower points upward by one spacing weakly contracts every pairwise distance and produces the prescribed deletion. Also $k'-1\ge m/4$, so fitting the low points in groups of size at most four costs at most $5/(4m)<1/2$. A minimizer with $k'$ centers must isolate $3$. The proposed shared word gives multipliers one and three. This leaves $k$ words for the first row's remaining targets and $k'-1$ for the second row's low targets. This strictly improves the disjoint minimum, a contradiction. Only one minimizing assignment needs a nonzero gradient for (2).

For example, take $p=2,q=4$ and the disjoint split $2+2$. Here $V(2)=U(1)=2/9$ and $V_-(2)=1/18$. Sharing reduces the comparison cost from $20/9$ to $35/18$ including the factor five. The scalar check tests both $2+2$ and $1+3$ here. It enumerates all partitions, including nonconsecutive groups, for $3\le m\le9$.

## Checks and replay

The independent script forms 90 capped books by solving for each private word, including $A=8$, a fractional cap, the singular endpoint and spacings $2^{-180}$. For $p=h=2$ and $q=2,3,4$ it enumerates all mixed choices up to relabeling, orthogonalizes the two design columns and takes exact centered differences of the fixed-word quadratic at each minimizer. At $q=3$, dropping multiplicities would give $104052378125/160900419519$ in place of $26969723434375/55564278207228$ for $H^2$. The checks include the small quadratic root at steps $2^{-16}$ and $2^{-220}$. Each of these enumerations found one minimizer up to relabeling. Handling multiple winners relies on the finite maximum argument above.

Run from the repository root with Python 3.11 and its standard library. This review used Python 3.11.15.

~~~sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/positive-uniform
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$theory" && python3.11 -B check_positive_uniform.py | cmp - check_positive_uniform.txt)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
