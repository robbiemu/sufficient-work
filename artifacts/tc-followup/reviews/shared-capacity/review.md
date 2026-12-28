# Internal review of averaged errors under a shared factor

**Verdict.** I found no counterexample to (W3), (W4) or (W5) in [the reviewed proof](../../axes/averaged-width.md) at SHA-256 `5f9e1cfc1af07d6055cf7b3694a4ec3a5be8de470e3d204232d64f188c2992ac`. The width obstruction and both sufficient tests hold under [the averaged contract](../../axes/averaged.md#contract). The tests give exact decisions about joint floor attainment and the whole budget price when their respective width hypotheses hold. Failure of a sufficient width test alone leaves the instance undecided.

This is an independent internal mathematical audit. The [inputs](inputs.sha256) include the proof dependencies and the current [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The new [boundary bounds](sharpening.md) and [rank bounds](ranks.md) are separate derivations requiring their own review.

## What is fixed within a mode

The sender knows both private inputs. A mode fixes the real gauge and all three outer bases before rounding. Each scalar has the conditional adjacent ternary law and all draws may be coupled, with one rounded weight for both products. Product means are constrained after restoring and averaging across all modes. A product need not be deterministic within a mode. The converse for (W3) must force the relevant rigidity from equality.

For canonical partial isometries $Q_i$ of $C_i$ and integer $Z_i=UV_i$, the pointwise slack
$$
 \|Z_i\|_F^2-\langle LQ_iR_i^\top,Z_i\rangle
$$
is a sum of nonnegative entrywise slacks. Its expectation is $D_i-N_i$. At zero slack every nonzero integer is a signed unit matching the corresponding entry of the contraction. Its row and column in the contraction have no other nonzero entries. Hence $Z_i$ is a signed partial permutation, $P_i=L^\top Z_iZ_i^\top L$ is a projection supported in $\operatorname{im}C_i$, and $W_i=P_iQ_i$. Taking means gives $\mathbb E P_i=(C_iC_i^\top)^{1/2}$ by multiplying on the right by $Q_i^\top$. In particular **all** projections that occur in one mode are diagonal in the same basis, even across different draws. This is stronger than commuting only within a draw.

In the two-dimensional family, the expected first projection fixes $e_1$, so the realized first projection fixes it almost surely by contraction. The first projection is $I_2$ with probability $t$ and $e_1e_1^\top$ otherwise. The second is $vv^\top$ with probability $t$ and zero otherwise. The two distinct nonorthogonal lines disallow pairing the two rank-one projections. The equal probabilities force the events $P_1=I_2$ and $P_2=vv^\top$ to coincide. A mode mixing the events and their complements would diagonalize those two lines together. Thus an active second mode always has $UV_2\ne0$.

In such a mode the number of nonzero entries of $V_2$ is at least one. Its conditional mean count equals $\|Y_2\|_1$ by the scalar laws, regardless of dependence. Since $B_2=B_1 h$ and $R_2$ is a sign, $Y_2=\pm Y_1 R_1 h$. Every row of $Y_1$ has norm at most $\sqrt2$. This gives $1\le kt\sqrt{4-2t^2}<2kt$, including every private rotation. At $t=1/16$ this already excludes width eight. The proposed two paired projections do have the prescribed means, and both floors are $t-t^2$. If $t=1$, the lines are perpendicular and the mode argument changes. The stated interval excludes that endpoint.

## Rank, subspaces and the lift

The intersection $S$ contains $\operatorname{row}C$. If $\iota_i u\perp S$ with $u\in\operatorname{row}C_i$, then $C_i u=0$, forcing $u=0$. Compactness gives strictly positive $\gamma$ on each nonempty sphere. In the graph example the normal is $(-h,1)$, giving squared minima $1/(1+\|h\|^2)$ on the first block and $\|h\|^2/(1+\|h\|^2)$ on the second. Here $\|h\|^2=t^2(2-t^2)$. This verifies the order $1/t$ from the two tests together.

The [orbit argument](../../axes/finite-width.md#realizing-the-answer) is valid at arbitrary ranks. Equal row spaces imply equal kernels of $Y,B'$. Thus $Yv\mapsto B'v$ is well defined and bijective on the images, with matching intersections with $\ker X$ and $\ker A'$ by $XY=A'B'$. Extend across the kernels, whose dimensions agree, and match lifts of a basis of $\operatorname{im}A'/\operatorname{im}T$. This yields $G$ with $A'G=X$ and $GY=B'$.

For each orthonormal basis vector $f$ of $\operatorname{im}T$, four copies of $f/2$ and $f^\top T/2$ reproduce the real product component and span the product spaces. Each block of $f^\top T$ has norm at most one by its own operator bound. A fair choice of which side to round from twice the center gives correct scalar laws and zero actual product. Completing the two spaces with disjoint zero-product slots costs $a-r+b-r$ more. The total is $a+b+2r$. If both products vanish, only those completions remain.

For a signed unit, projection divided by its squared norm gives coordinate one on the requested axis and norm bounded by $s$. The opposite groups of $s$ slots therefore have in-range centers and cancel in the real product. The cyclic shift of the position is uniform and has no fixed point for $s\ge2$. On the distinguished row the two one-hot weights pick opposite copies of every other input entry. On any other row the repeated weight multiplies opposite input sums, including at the distinguished column. Only the intended entry survives. All repeated draws keep the required individual marginals. The exact replay checks both signs at $s=3$ with nonconstant entries on both sides. This coupling need not preserve any additional prescribed joint law.

For (W4), each projection in a positive-mass representation of (29) kills the corresponding mean kernel by nonnegativity. Common diagonalization then gives orthonormal occupied rows of $LP_iQ_i$. Map each set to private coordinate vectors, which makes their original axes lie in $\operatorname{row}C_i$. Occupied left axes lie in $\operatorname{im}C_i$. Their rotated projections into the available spaces have lengths at least one and $\gamma$, respectively for the left and private axes. Thus $Q_0$ suffices for each of at most $q_1+q_2$ signed units. Carathéodory in two copies of the symmetric matrices gives at most $m(m+1)+1$ modes. The particular two-term representation in (W3) uses only two.

## Positive weights and limiting budgets

I checked the [unrestricted integer argument](../../axes/averaged-prices.md#why-the-finite-cut-loses-nothing) independently of factor rank. For positive weights the bound in (30) is a concave function of the dual pair. The nearest-integer residual estimate makes it coercive downwards. In a bounded neighborhood of a maximizer the possible nearest integers are bounded, so the affine minimum uses a compact index set. If the two target means were outside the convex hull of active restored pairs, strict separation after division by the weights would give a direction of positive derivative for every active affine function. Nearby indices retain a uniform positive derivative and the other indices have uniform slack. A sufficiently short step increases the minimum, a contradiction. Hence an active mixture realizes equality.

Common left reflection in the joint image and the two private reflections in the individual row spaces preserve the atom optimization and the targets. Averaging dual maximizers preserves optimality by concavity. At this reflected maximizer take the active mixture anew. Its means and the entrywise residual bound give $\|P_i-C_i\|_F\le\sqrt{mn_i}/2$ for the dual matrices of (30). The operator norm is at most $1+M/2$, giving the stated integer cut $H$ even at ties.

If an active integer is nonzero, its pre-rounded magnitude is at least $1/2$. The operator bound times the two axis projection lengths into the dual supports bounds that magnitude from above. Each length is therefore at least $1/(2+M)$. Embedding a private axis into the joint input space, its component perpendicular to $\operatorname{row}C_i$ is killed by projection onto $S$. The remaining component projects with loss factor at worst $\gamma$. Orthogonality of the actual rotations carries these bounds to the slot tests. The common $Q$ and $Hmn$ units in (W5) suffice.

These restrictions are closed for each of finitely many integer choices. The restricted mean slice is compact and nonempty by the positive-weight argument. Its loss set plus the nonnegative quadrant is closed and convex. An exterior point would admit strict separation by nonnegative minimizing weights, which can be made positive by a sufficiently small perturbation on the compact slice. This contradicts equality of the positive weighted minima. In particular the unrestricted second-floor witness, constructed in singular axes of $C_2$, has a weakly improving restricted witness. This proves the endpoint and the intermediate budget claims without assuming a finite supporting slope at every budget. Carathéodory needs at most $mn+3$ modes in the two mean matrices and two second moments.

## Verification and scope

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
review=artifacts/tc-followup/reviews/shared-capacity
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~

The [rational replay](check.py) checks blockwise marginals, deterministic products, invertible gauges, restored means and losses in the [listed examples](check.txt). The proof handles arbitrary ranks and separation. No optimization timing, numerical frontier solver or outside-author review is claimed.

This supports the correlated-rounding and factor-reuse part of GaugeFloors for two known products, in-range ternary scalars, free real tables, and a budget-specific design. All padded scalar fields cost $2k(m+n)$ bits together, plus the mode index. A narrow instance can have the right projected means and insufficient capacity to realize them. The review leaves arbitrary narrow widths, overload and clipping, charged real designs, unseen inputs, general vector books and nested lattices open. The full settlement criterion remains unmet.
