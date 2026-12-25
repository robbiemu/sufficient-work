# A characterization for arbitrary banks of base losses

This expands [the two-batch certificate](mixture.md). It concerns a **fixed query** with a cosine ranking on every nonnegative mixture of a bank, including ties. It allows correlated batches and any degree of parameter sharing. Exact agreement for an entire bank is stronger than agreement on one grid or a single top set.

Write $H,F$ for the head and full Gram matrices of the base gradients and $h,f$ for their vectors of inner products with the respective query gradients. Either normalize each query or omit its norm consistently. Assume both queries are nonzero and all nonzero nonnegative mixtures have nonzero norm under both maps. The latter can be checked by testing whether either convex hull contains zero. The two scores up to constant factors are

$$
R(x)=\frac{h^\top x}{\sqrt{x^\top Hx}},\qquad
S(x)=\frac{f^\top x}{\sqrt{x^\top Fx}}\qquad(x\ge0,\ x\ne0).
$$

The range of each covector lies in the corresponding Gram image in the sense $h\in\operatorname{im}H,\ f\in\operatorname{im}F$, by the gradient construction. Positive homogeneity of degree zero makes this equivalent to scores on the simplex. A check involves base gradients rather than a pass over the candidate mixtures.

## The classification

A score is constant iff its covector vanishes or its Gram has rank one. In rank one all base gradients lie on the same ray, by the noncancellation assumption. In rank at least two the image of the positive orthant has interior in the gradient span, and a nonzero linear functional on the unit sphere cannot be constant on this patch. For constant scores the orders agree iff both are constant.

For nonconstant scores the orders agree **only if** $\ker H=\ker F$. For any $w\in\ker H$ and any strictly positive $x$, $R(x+tw)$ is constant for all sufficiently small real $t$. Equality of weak orders makes $S$ constant there too. On squaring and comparing the coefficients of $t^2$,

$$
(f^\top w)^2=S(x)^2 w^\top F w .
$$

The right multiplier $S(x)^2$ takes two different values since the score is continuous and nonconstant on a connected open set. Thus $w^\top Fw=0$, implying $Fw=0$. Interchanging the roles gives the converse containment. Work on the common quotient, on which both Grams are positive definite.

**Rank two.** The positive cone generated in the two-dimensional quotient lies in an open half-plane by separation of the finite convex hull from zero. Take two base gradients on its extreme rays. Every nonnegative mixture in the quotient is on a ray of their segment. The same ray coefficients apply to both maps by equality of kernels. Therefore [Theorem 1](mixture.md#the-complete-order-test) on those two base indices is necessary and sufficient.

**Rank at least three.** Equality of the weak orders holds iff
$$
 f=\alpha h,\qquad F=\lambda H+\mu hh^\top
 \quad\text{for some }\alpha>0,\ \lambda>0,\ \mu\in\mathbb R.
$$
The inputs are actual Grams, so positive definiteness on the quotient is already required. In particular, a conformal change of metric is sufficient but unnecessary. For example $H=I_3$, $h=f=e_1$ and $F=\operatorname{diag}(4,1,1)$ preserve the entire order by a nonlinear transformation.

**Proof of sufficiency.** The second score is $\alpha R/\sqrt{\lambda+\mu R^2}$, strictly increasing as a function of the first throughout its attained interval. Ties are preserved exactly.

**Proof of necessity.** Whiten $H$ and rotate so $h$ is along coordinate 1. Write the remaining coordinates as $y\in\mathbb R^{r-1}$, with $r\ge3$. The quotient image of the positive orthant is open. On a smaller patch of rays we may scale coordinate 1 to $\varepsilon=1$ or $-1$ without changing scores. Then $R=\varepsilon\|h_{\rm whitened}\|/\sqrt{1+\|y\|^2}$, and

$$
 S^2=\frac{(a+b^\top y)^2}{c+2d^\top y+y^\top E y}
$$

for the corresponding transformed full covector and positive definite full metric. Choose two distinct positive radii meeting that patch on which $S^2$ has distinct values $k_1,k_2$. This is possible since $S$ is strictly ordered by the radii there and the patch includes an interval of radii. On each sphere the quadratic polynomial

$$
 (a+b^\top y)^2-k_i(c+2d^\top y+y^\top E y)
$$

vanishes on a relatively open part and hence on the whole sphere. Indeed a great circle connecting an interior point of the patch and any target point contains an arc on which the restricted trigonometric polynomial vanishes, forcing it to vanish identically. This needs at least two transverse coordinates. Comparing opposite points gives $ab=k_i d$ and testing coordinate directions and their pairwise sums gives $bb^\top-k_i E=\gamma_i I$. Subtract the relations at the two radii. Then $d=0$, $E$ is scalar, and $bb^\top$ is scalar. Its rank is at most one, so $b=0$. Unwhitening gives the claimed form with $\lambda>0$. Strict preservation of order forces $\alpha>0$. ∎

For a quick way to falsify the condition, take $H=I_3,\ h=f=e_1,\ F=\operatorname{diag}(1,1,4)$. The mixtures $(1,1,0)$ and $(1,0,1)$ tie for $R$ and separate for $S$. Perturb the third coordinate from 1 to $3/4$ to get a strict reversal. Both sets of covectors are realizable with the same coordinate query and suitably scaled base vectors.

## Cost and relation to deployment

With $m$ base losses the test needs at most two $m\times m$ Grams and two query vectors plus the separate zero-norm checks. Computing these from dense features of dimension $p$ costs $O(m^2p)$ arithmetic by direct contraction and includes $m$ base gradient acquisitions and a query for each map unless features can be shared. Kernel and proportionality checks use polynomial work, for example $O(m^3)$ real operations by Gaussian elimination. Testing whether a convex hull contains zero is linear feasibility in Gram coordinates and is an additional cost. For positive definite Grams this test is automatic. In rank two one can take a strictly positive linear functional on the cone, rescale its generators to a line and find their extrema.

For any fixed finite selection the direction can also be evaluated from the full Gram by taking the two coefficient contrasts (each selected mean minus the common population mean) and computing their Gram inner products. If the orders agree the selected sets coincide under common tie policy. If the orders differ the direction may still agree, as in [the two-comparison rule](mixture.md#a-separate-direction-test-using-at-most-two-comparisons-per-map). This general classification neither amortizes when each candidate needs its own full gradient nor predicts how a changing model will alter the Gram matrices.
