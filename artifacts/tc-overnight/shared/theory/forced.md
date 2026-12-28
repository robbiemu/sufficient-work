# The exact cost of fixing the coordinate support

Take the [two-candidate weight rule](shear.md) with individual output rows. Retain the same combined activation columns $B$, their ordinary fixed quantizations and the two weight words per row, chosen before selecting a basis. Restrict $Z$ to a rectangle from coordinates $L$ to disjoint coordinates $R$, with $ZB=0$, and keep the [stated rank bound](linear-rank.md). The support rule means $Z_{ij}=0$ unless $i\in L,j\in R$. There is no size limit on $Z$. Every such matrix squares to zero.

## A precheck that permits forced rows

Write $H_i=U_{i1}-U_{i0}$. Mark rows in $D$ for which $H_{i,R}=0$. More generally $A_{i,L}=0$ or $H_{i,R}^\top\in\mathrm{col}(B_R)$ also works. Compute the nearer fixed word $b_i$ at the original row $A_i$, using zero for ties. Choose any permitted frame of at most $s$ right directions annihilating $B_R$. Require full row rank of the [linear response](shear.md) **on the remaining rows** in this frame. A nonzero maximum-size minor suffices. The zero-row test for the difference is cheap when most codes agree or a clipping decision only changes a few large entries. One must check the actual reconstructed words including scales.

Then exactly the masks with $x_i=b_i$ for $i\in D$ are attainable in the entire allowed support class. Indeed, for any allowed shear the change in each marked comparison vanishes since $A_{i,L}Z_{LR}H_{i,R}^\top=0$. On the other rows the smaller linear family can solve for the desired comparisons with arbitrary strict margins. This proves both inclusions. A failed minor alone gives no impossibility certificate. A verified forced bit alone excludes the opposite bit even without the minor.

For each row store its two **pairs** of losses $c_i(j)=(a_i(j),e_i(j))$. Hold the marked rows fixed and add their costs to every point of the residual frontier. The resulting staircase is the sharp first loss as a function of second budget, by independence of the other choices and additivity over output rows. Below the sum of the forced second losses and the remaining individual second minima there is no feasible solution. A randomized encoder can select one shear per realization. For expected constraints take the lower convex envelope, using at most two masks. A per-realization bound has the deterministic answer. These statements allow a different $Z$ for each requested mask. They say nothing about a single basis reused across deployments.

## Two ways to read the cost

If every marked row has a common best bit for both losses, let $(p,q)$ be the extra loss of the prescribed bits over these common best bits. Let $F(t)$ denote the optimum over all binary row masks at second budget $t$, with value $+\infty$ below the feasible range. Then exactly
$$
                   F_{\rm fixed}(t)=p+F(t-q).
$$
This holds for both deterministic and expected-loss frontiers. Here the free comparator permits every mask. If it too must use a shear, certify its universality separately. Removing the rectangle alone may fail. For instance, any $H_i^\top$ in $\mathrm{col}(B)$ makes $(TZ)_i=0$ for every $Z$ killing $B$. In the measured class the [linear rank tests](../../reports/linear.json) supply a separate universal family. Each common best bit can replace the corresponding free decision without making either loss worse. Conversely, replacing the prescribed bits by their common best bits in any constrained answer gives the free answer at the translated costs. When both comparisons are strict the witness adjustment is a fixed mask of bit flips. The [query tool](../fixed_query.py) applies it only in that strict case.

One strictly worse prescribed bit on both products excludes **every** free Pareto point. Replacing that bit improves both products at once. This also works with any other marked rows including genuine tradeoffs. Thus wherever the restricted optimum is finite it exceeds the free optimum strictly. This conclusion for finite tables uses attainment. It also holds for expected losses by the same replacement on every draw.

For a single marked tradeoff with the lower second error prescribed, suppose the other option adds $v>0$ second loss and saves $u>0$ first loss. After undoing $(p,q)$ for the common-best rows, the free staircase is the lower envelope of two copies. For deterministic budgets it is
$$
       F(t)=\min\{F_{\rm fixed}(t+q), F_{\rm fixed}(t+q-v)-u\}-p .
$$
For expected budgets convexify the two translated sets together. This gives a check without repeating the full search. In [projection 83](../../reports/linear.json) the exact free deterministic staircase and lower hull including their masks recover both historical hashes. The [verifier](../linear_report.py) also checks the least second loss, loose-budget minimum and infeasibility on all 18 blocked projections. Table ticks are converted back to physical squared-error units for queries.

## A boundary and its cost

With $k=3$, $B=e_1$ and allowed entry $Z_{23}$ only, a row $A_i=e_2^\top$ and candidate weights $e_2^\top,e_2^\top+e_3^\top$ give a controllable comparison. Moving the second candidate to $e_2^\top+e_1^\top$ freezes it. A frozen choice can be harmless or costly. For example, in a row cost table with pairs $(1,2),(4,6)$ forcing bit 1 shifts the whole curve by $(3,4)$ while forcing bit 0 leaves its values unchanged.

Charge both word computations, the forced tests and full-rank check, the two product cost tables and one chosen [frontier computation](../solver.md). For an actual shear also charge solving on the unmarked rows, recovery of the basis and verifying all comparisons at the chosen precision. If only the deployed weight and activation words are required, the proof establishes existence and the selected words may be transmitted directly. A new frame on a different support changes the optimization problem.
