# Independent check of simultaneous orthogonal compression

**Verdict.** The universal cutoff is dimension three. Every linear Euclidean isometry from $\mathbb R^r$ into $\mathbb R^m$ admits the stated simultaneous $\ell_1$ compression for $r\le3$. In dimension four, every orthonormal basis of $\mathbf1^\perp\subset\mathbb R^5$ gives at least one simplex edge $\ell_1$ length greater than $7/(2\sqrt3)$, compared with its original length $2$. The positive result reduces the deterministic ternary budget problem to its active spaces. The obstruction uses ten single-column products. The corresponding two-product question in dimension four and the full finite-rate OP4 criterion remain open. [Reviewed theorem](../../axes/compression.md) · [Shared-factor assumptions](../../../tc-overnight/shared/theory/nuclear-axes.md#model) · [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

The reviewed theorem has SHA-256 `a7d8acf47349e7ea354f78e16930902d63384acd5136974a754e4eebb9a2e802`. The model and criterion were read at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. [Input manifest](inputs.sha256)

## The constructive direction

Among any $r+1$ remaining rows of the isometry, choose a unit dependence $u$, padded by zeros elsewhere. After changing its sign, a largest coordinate is $u_j=a\ge1/\sqrt{r+1}$. Reflecting in the normal $u+e_j$ sends each image point $z$ to $z-z_j(u+e_j)/(1+a)$, whose $j$-th coordinate is zero. Extend the displayed formula linearly to all ambient inputs. On surviving coordinates the deletion map is the identity on every incoming column other than $j$. The incoming $j$-th column of this deletion map has $\ell_1$ length at most

$$
\frac{\sum_{i\ne j}|u_i|}{1+a}
\le\sqrt{\frac{r(1-a)}{1+a}}\le1.
$$

The last step holds for $r\le3$ because $a\ge1/2$. This certifies contraction for every input at once. Reflection followed by deleting a zero coordinate preserves Euclidean inner products on the image. Iteration therefore ends at a square orthogonal map, including when intermediate row subsets have deficient rank. A zero row can be deleted directly. The zero-dimensional case is immediate. With fixed $r$, an implementation can swap the deleted row to the end and process at most $r+1$ rows per step.

For the boundary example $r=3$, take $u=(1,1,1,1)/2$ and $z=e_4-e_1$. After deletion, $z$ has coordinates $(-4/3,-1/3,-1/3)$, still of $\ell_1$ length two. For the cube formulation, the support functions of $J^\top[-1,1]^m$ and $Q^\top[-1,1]^r$ are $\|Jx\|_1$ and $\|Qx\|_1$. Convexity and central symmetry turn a translated cube inclusion into a centered inclusion by averaging opposite translates.

## The fourth-moment test

Let $U$ have four orthonormal columns spanning $\mathbf1^\perp$. An edge cap $R$ is equivalent to every $y=Us$, $s\in\{-1,1\}^4$, having coordinate range at most $R$. This follows by maximizing each coordinate difference over signs. Every such $y$ has sum zero and squared norm four.

At a stationary point of the fourth power sum with sum zero and squared norm $T>0$, the constraints have independent gradients. The coordinates solve a cubic with vanishing quadratic coefficient. Three distinct roots sum to zero. Comparing with their multiplicity-weighted sum forces the coordinate value occurring three times in the $3,1,1$ pattern, or the singleton in the $2,2,1$ pattern, to be zero. The two-root cases follow from the sum and norm constraints.

| Multiplicities | Squared range | Fourth power sum |
| --- | ---: | ---: |
| $1,4$ | $5T/4$ | $13T^2/20$ |
| $2,3$ | $5T/6$ | $7T^2/30$ |
| $3,1,1$ | $2T$ | $T^2/2$ |
| $2,2,1$ | $T$ | $T^2/4$ |

In particular each unit column has fourth power sum at most $13/20$. Each row of $U$ has squared norm $4/5$ from $UU^\top=I-\mathbf1\mathbf1^\top/5$. Averaging over all signs therefore gives

$$
\mathbb E_s\sum_i (Us)_i^4
=3\cdot5(4/5)^2-2\sum_{i,j}U_{ij}^4
\ge 22/5 .
$$

I checked the reviewed argument's interior extrema, its fixed-sum box bound, and its use of the positive triple entry $t\ge8/9$. If its lower bound for the product of the two negative entries is negative, their actual positive product still gives the claimed inequality. All four published Bernstein coefficients agree in rational arithmetic. The following variant replaces that polynomial estimate and yields an explicit edge gap.

## An edge exceeds $7/(2\sqrt3)$

Suppose the cap is $R=7/(2\sqrt3)$, put $h=R/2=\sqrt{49/48}$, and set $x=y/h$. Then $\sum x_i=0$, $\sum x_i^2=T=192/49$, and the range is at most two. Write $d=4-T=4/49$. We show

$$
\sum_i x_i^4\le 10004/2401.
$$

The maximum exists by compactness. At a maximum with range strictly below two, the stationary-point table applies. The first and third rows have squared range above four. The other two rows give fourth power sum below four.

For range two, reverse all signs if necessary so the endpoints are $c-1,c+1$ with $c\ge0$. The five numbers $x_i-c$ belong to $[-1,1]$, sum to $-5c$ and have squared sum $T+5c^2$, giving $c<1/2$. If $c>1/5$, the maximum squared sum in the box at this fixed sum occurs with at least four endpoints, by moving any two interior entries apart. Four endpoints then sum to $-2$, so $T+5c^2\le4+(2-5c)^2$. Thus $20c(1-c)\le4+d=200/49$. Monotonicity up to $1/2$ gives $0\le c\le2/7$, also covering $c\le1/5$.

If $c\le1/8$, sum the inequalities $\bigl(1-(x_i-c)^2\bigr)(x_i+c)^2\ge0$. They give

$$
\sum_i x_i^4\le (1+2c^2)T+5(c^2-c^4)\le T+13/64<10004/2401.
$$

For $1/8\le c\le2/7$, call the largest of the remaining three entries $t$ and the other two $v,w$. Those three sum to $-2c$ and have squared sum $2-d-2c^2>4c^2$. If they were all nonpositive, their squared sum would be at most their sum squared, so $t>0$. Put $p=vw$. The sum and squared sum, followed by the coordinate lower bounds, give

$$
\begin{aligned}
p&=t^2+2ct+3c^2-1+d/2,\\
f(t)&=(v+1-c)(w+1-c)=t^2+(3c-1)t+6c^2-4c+d/2\ge0.
\end{aligned}
$$

We have $f(0)<0$. At $s=1-c/2$, the expression $f(s)=c(19c-6)/4+2/49$ is convex in $c$, negative at $1/8$ and zero at $2/7$. Thus $t\ge s>0$ by the unique positive root of $f$. Substituting $s$ in $p$ gives $p\ge c+9c^2/4$. The fourth power identity, obtained using $v^4+w^4=(v^2+w^2)^2-2p^2$, yields

$$
\begin{aligned}
\sum_i x_i^4
 &=4+16c^2-12c^4-8ctp-d(2+2c^2)+d^2/2\\
 &\le4+8c^2-14c^3-3c^4-d(2+2c^2)+d^2/2\\
 &\le4+16/49-2d+d^2/2=10004/2401 .
\end{aligned}
$$

The last step uses that $8c^2-14c^3$ increases through $2/7$. At the original range-two threshold, the same proof with $d=0$ gives $\sum y_i^4\le212/49<22/5$. In that case $f(1-c/2)<0$ for every $0<c\le2/7$, and the fourth power identity gives $4$ at $c=0$.

For the larger cap under test, undoing the scaling gives $\sum y_i^4\le2501/576$ for each sign. The sign average exceeds this by at least $167/2880$, a contradiction. An explicit basis from the codimension-one reflection with $u=\mathbf1/\sqrt5$, $j=5$, gives a complementary upper bound. Its six edges avoiding coordinate five stay at length two. Its four incident edges have length $1+4/(\sqrt5+1)=\sqrt5$. Consequently

$$
\frac7{2\sqrt3}<
\min_U\max_{i<j}\|U^\top(e_i-e_j)\|_1\le\sqrt5 .
$$

The minimum exists because the admissible bases form a compact set. For the exact cutoff in any $r>4$, append $r-4$ unit coordinate directions. A length-one vector with $\ell_1$ length at most one is a signed coordinate vector. The appended directions occupy distinct axes, leaving the four-dimensional obstruction on the rest. The explicit numerical gap above is for $r=4$.

## Effect on the shared-factor budget

Fix the private right rotations first. The left embedding of the joint image is common to every column of every product, so compression for $r\le3$ lowers each column cost weakly. Extend the compressed orthonormal basis inside $\operatorname{im}A$ first. The shared partial-identity factor construction then attains each product's entrywise floor. It requires operator norms at most one, adjacent mean-preserving ternary rounding without overload, and product unbiasedness for the converse. The model fixes real transforms before sampling and supplies the axes without charging their description. Transposing the same argument compresses each private row space of dimension at most three while preserving the per-product cost inequalities. Optimization over the remaining three-dimensional bases is still necessary.

For $A=I_5$, the ten private targets $(e_i-e_j)/\sqrt2$ have unit squared norm. With identity axes the shared weight is deterministic, and the sum of the two scalar rounding variances is $\sqrt2-1$ per task. The only private right rotations here are signs. In every deterministic four-axis policy, one target has entrywise norm greater than $7/(2\sqrt6)$. Its integer-output, product-unbiased distortion is therefore greater than $7/(2\sqrt6)-1$, about $0.42887$, versus the feasible $0.41421$ with five axes. Grouping columns into two tasks introduces additional right-rotation freedom. Randomized transform mixtures, the optimal unrestricted common cap, and the general rate and overload settings require separate arguments.

## Reproduction

From the repository root run `python3.11 -B artifacts/tc-followup/reviews/compression/check.py`. The standard-library replay checks rational reflection examples including equality and a zero row, enumerates the sign-moment coefficients, and checks the source and refinement constants. A separate subdivision proves the perturbed range-two boundary estimate using 265 rectangles in $(c,t)$, exact rational upper bounds and the constraint $f(t)\ge0$. The stationary-point table covers the interior. [Replay](check.py) · [Expected output](check.txt) · [Directory manifest](SHA256SUMS)
