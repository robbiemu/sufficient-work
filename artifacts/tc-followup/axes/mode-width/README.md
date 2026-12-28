# One paid mode bit and an error bound uniform over budgets

For any **fixed** source and products in the [conditional ternary model](../network-width/README.md#contract-and-orbit), the convexified entrywise price is the exact infimum over finite zero paddings under three-wise independent rounding. At sufficiently large width $k$ the first loss is within $O(k^{-1/2})$ of this price **at every feasible second ceiling, without violating the ceiling**. The implied constant is common to all ceilings of this pair. One extra bit beyond the scalar fields suffices.

This addresses the budget issue in the [replication proof](../padded-triples/README.md#paying-exactly-the-second-floor) when a random choice of supplied axes is allowed. [Review of the construction](../../reviews/padded-triples/review.md) · [Reviewed endpoint transport](../../reviews/rank-endpoint/review.md) · [Exact controls](check.py)

## The price

Fix $C_i=AB_i$, dimensions $m\times n_i$ and $\|C_i\|_{\rm op}\le1$. A joint encoder chooses one of two preinstalled designs at the requested budget. A design has common orthogonal left, private orthogonal right and common invertible inner maps, all real and provided free. The mode is drawn before rounding. **Within each mode** use in-range adjacent ternary rounding, with the prescribed scalar means and mutual independence in every triple of distinct scalar fields. The weight is drawn once and reused. Both product means are therefore correct within each mode. Use expected squared Frobenius losses averaged over the mode. All fields including all padding plus the mode cost $2k(m+n_1+n_2)+1$ bits.

For $T_i=L C_i R_i^\top$ put $F_i(T)=\sum_{ab}|(T_i)_{ab}|-\|C_i\|_F^2$ and $N_i=\|C_i\|_*-\|C_i\|_F^2$. Let $V(B)$ be the least first coordinate in
$$
 \operatorname{conv}\{(F_1(T),F_2(T)):L,R_1,R_2\text{ orthogonal}\}
                         \quad\text{with second coordinate at most }B .
$$
Below $N_2$ the problem is infeasible. At or above $N_2$ the program is feasible by choosing singular axes of product two. It has a minimum by compactness. It lower bounds even policies with arbitrary dependence and arbitrarily many modes if the product means are right in each one. This follows by applying $Z^2\ge|Z|$ to the integer outputs in each design. Two points suffice in the program. A linear objective minimum with one upper bound can be taken on the boundary of the convex hull. Each supporting face is a segment or point with extreme endpoints belonging to the compact generating set. The same reasoning applies to a segment or singleton hull.

## Uniform error in one orientation

Here is a version of the [replicated construction](../padded-triples/README.md) whose constant is uniform over the outer rotations. Take any fixed starting factorization of width $h$ with rotated factors $X=LA$, $Y_i=B_iR_i^\top$. Their entries are bounded in magnitude by a constant $M$ independent of the rotations. Use $l=\lfloor k/h\rfloor$ copies of each original channel scaled on both sides by $1/\sqrt l$, padding with zeros. With the original rotations held fixed, separate the types by their unscaled magnitude $c$. Fix a sufficiently large **constant** $K$. For $0<c<K/\sqrt l$ round all their physical fields independently of everything else. Handle the remaining positive types by the replicated rule with independent counts matching three binomial moments, disjoint exceptional triple events and coupled signed sums. This choice changes no centers.

To verify uniformity, in the latter group $\mu=c\sqrt l\ge K$ and $v=\mu(1-c/\sqrt l)=\mu+O(M^2)$. The [four-point count formula](../padded-triples/README.md#a-count-law-with-small-expected-absolute-deviation) has the same expansions uniformly for $\mu\ge K$ because the offset rounding errors are bounded by two and $|v-\mu|\le M^2$. Thus the exterior masses are $O(1/\mu)$, all masses positive, expected absolute count deviation bounded and counts between $\mu/3$ and $2\mu$. All ordinary pair means are bounded, for instance by $8M^2$ once the total triple probability is below $1/2$. That probability is $O(l^{-1/2})$ using the upper count bound. The sum of the reservations for pairs incident on one type is at most $(m+n_1+n_2)(8M^2+1)$. Take $K/3$ larger than that and the positivity threshold for the count law. For large $l$ the counts then suffice and all hits fit. Every bound is uniform. The proof of (2) in the replication note applies to these types alone with the target equal to the sum of their original contributions. The second moment function of adjacent integer rounding is Lipschitz on bounded intervals, so it can be compared to the true scalar target even if the partial mean crosses $\pm1$.

For each cell the omitted partial mean has magnitude $O(l^{-1/2})$. The realized additional output from pairs involving at least one independently rounded small type has expected absolute value and second moment $O(l^{-1/2})$. Indeed in a given group the small type has per-slot hit probability at most $K/l$. Condition on its partner's positions if the latter is a large type. There are at most $2M\sqrt l$ such positions. The number of joint hits then has a binomial distribution with mean $O(l^{-1/2})$, hence also second moment $O(l^{-1/2})$. With two small types use the independent hit product probability at most $K^2/l^2$ on all $l$ slots. Sum over the fixed number of groups, using Cauchy–Schwarz for the square. Outputs from the large types alone are uniformly bounded in every realization by the bounded pair counts and the exceptional-event rule. Thus the cross term with the additional output is $O(l^{-1/2})$ too. Triple independence holds by construction for the large types and by independent extension. For all rotations simultaneously we obtain an error allowance $e_k=O(k^{-1/2})$ such that each chosen orientation has an attaining design with
$$
                        F_i\le D_i\le F_i+e_k .                       \tag{1}
$$
The designs may differ. The physical width and the allowance are common.

## Exact budgets

The function $V$ is convex and nonincreasing. It has a finite slope bound at the second floor. Indeed, put $L_0=V(N_2)$. Any common axes diagonalizing $C_2C_2^\top$ in output coordinates admit private second axes attaining $N_2$. In these output coordinates the entrywise first price is therefore at least $L_0$ for every private first turn. The [spectral transport inequality (3)](../../reviews/all-ranks/near-floor.md) yields
$$
                    V(B)\ge V(N_2)-K_0(B-N_2)
$$
for some finite $K_0$ depending on this pair. To apply it directly to $F_i$, the [off-diagonal estimate](../stability.md#a-sharp-cost-certificate) uses only the excess of the absolute entry sum over the nuclear norm. Equivalently the pairs $F_i$ are realized by a full-row-rank identity weight if one temporarily drops the original source restriction for this lower bound. If the second Gram is scalar the value is constant. By convexity all secant slopes belong to $[-K_0,0]$.

For $B\ge N_2+e_k$, solve the convex program at $B-e_k$ and apply (1) to its two designs. Their mixture stays within $B$ and has first loss at most $V(B)+(1+K_0)e_k$. For $N_2\le B<N_2+e_k$, use the [exact second-floor construction](../padded-triples/README.md#paying-exactly-the-second-floor) at a fixed minimizing orientation at $N_2$. It has first loss $V(N_2)+O(k^{-1/2})$ and gives the claimed uniform bound on this remaining interval.

One can implement this choice without knowing asymptotic constants. Solve a joint finite-width feasibility problem for two designs with $D_2\le B$ and $D_1<V(B)+t$, halving $t$ until the next test fails or the desired tolerance is reached. For algebraic input and budget use real polynomial feasibility with finite ternary probability tables per mode, all triple constraints, scalar marginals, orthogonality and the gauge inverse enforced. The value $V(B)$ is algebraic by the two-point program. With initial tolerance large enough, an exact fallback at the second floor ensures feasibility. Testing at a requested positive tolerance directly and increasing width if needed also terminates. These are existence and reproducibility statements. A large feasibility search, table installation, private sampling and dense decoding are separate costs. This gives no inexpensive finite-width solver.

## A boundary at a hard ceiling

For two unit columns meeting at angle $\pi/4$ in two dimensions, set $a=\sqrt2-1$. The [support inequality and two alignments](../stability.md#a-sharp-cost-certificate) give $V(B)=(a-B)_+$ for $B\ge0$. At $B=a/2$ the two designs average to $a/2$. A single orientation with second loss at most $a/2$ pays strictly more on the first by strict concavity of $\cos x+\sin x-1$. In higher dimensions possible jumps of the deterministic orientation program are irrelevant to the uniform randomized guarantee. No permission to vary axes for free inside one deterministic mode is being used.

The conclusion permits retuning both supplied designs at each ceiling. It does not give one universal two-entry table, unconditional product bias, a committed weight, clipped grids or charged real transforms. These distinctions remain part of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/mode-width
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
