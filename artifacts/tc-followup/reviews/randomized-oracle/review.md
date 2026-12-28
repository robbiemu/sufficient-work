# Internal review of the randomized expectation oracle

**Supported.** I checked [the proof](../../moments/randomized.md) at the revision in [inputs.sha256](inputs.sha256), focusing on (5)–(7) and the constants. The argument covers fixed finite budgets of exact single-draw expectations, jointly measurable adaptive choices and seed randomness independent of the law. I treated the seed and supplied training draws as outside parameters for (7). The separate sample-mixture argument is needed to apply it to actual data.

## Why the pivot argument works

* All hard laws have density in $[\epsilon,2]$ relative to $p_*$. Testing absolute integrability there by integrating a nonnegative jointly measurable function makes the zero extension measurable. The revised paragraph handles even a sign-independent feature such as $1/x$ whose sign difference vanishes while its intercept diverges. Valid queries give a finite intercept, $g\in L^1(I)$ and $\sum_j|a_j|\le\epsilon\|g\|_1/2$.
* Each $r_n$ is a finite linear combination of the centered indicators at level $n$. Hence every row relation holds for the shifts, including zero rows. Approximation in $L^1$ by fixed dyadic steps proves pointwise shift convergence at **every fixed history**.
* Induct on prefixes, carrying retained replies $y$ and unused uniforms $v$. On a given prefix chart the density is (7) with the current pivot list $J$. It starts at one. Write $A$ for the retained rows, $a$ for the next row and $w=a_J A_J^{-1}$ (empty at rank zero). The residual $\rho=a-wA$ vanishes on $J$. If it vanishes everywhere, the new reply is $c_{\rm new}+w(y-c)$ in both experiments. Otherwise the next pivot $j$ is the first nonzero coordinate of $r$. These countable tests depend only on the prefix.
* On that branch, hold $y$ and the other unused coordinates fixed. Substituting the old pivot solution makes the next reply affine in $v_j$ with slope $\rho_j$. Replacing $dv_j/2$ by the new reply measure contributes $1/(2|\rho_j|)$ and the new cube test. Carry forward the old cube tests evaluated at this inverse. Together they test precisely the enlarged pivot solution. The enlarged determinant is $\det(A_J)\rho_j$. This proves the density by iterated integration, including history-dependent rank and arbitrarily small nonzero pivots. The carried density already accounts for the dependence of unused coordinates on earlier replies.
* On the countable disjoint union of final charts the A density integrates to one. A draw has **all** original uniforms interior almost surely. At each such chart point the inverse converges with $y,v$ fixed, so the two densities eventually coincide there. Their minimum is dominated by the A density. Its integral tends to one, also after averaging over common independent parameters. The common measurable reconstruction can only decrease total variation.

**Boundary.** Without the continuous perturbation, one exact expectation of $\mathbf1_{\{S=-1\}}\sum_{j\ge1}2^{-j}r_j$ separates $p_*$ from every unperturbed shifted law. The gap is $(1/2-\epsilon)|I|2^{-n}$ by digit orthogonality. Mere convergence of each answer would leave total variation one in this example.

## Checks and scope

[Independent rational control](check.py) takes $V_i=U_i+t$ for three independent uniforms. First ask $y=V_1+V_2$. Next ask $3+2y$ for $y\le0$, $y+yV_2$ for $0<y\le1$, or $y-V_3$ otherwise. This gives dependence, a pivot tending to zero and a different pivot column. Direct integration of the triangular first density and conditional supports agrees branch by branch with the inverse cube cuts. At the tested shifts the total variation equals $17t/16-t^2/4$.

At $B=1$ all profitable flips fit since $1-d_2\ge8q$. From [calibration](../../moments/calibration.md), $2\int_I Z=M=127/512$. The A optimum excess is at least $(1-\epsilon)M$ and the D optimum at most $3\epsilon M$. Thus the common transcript mass forces limiting price error at least $M/2$. The midpoint envelope attains it. For [policy regret](../../moments/policy.md), any fixed separate policy pays at least $M$ excess at $p_*$, and the zero-query rule spends $191/98304$ when active and caps regret at $M$. These agree with the stated constants given the sample and deployment steps.

This addresses calibration of one scalar shared bit within [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General vector and lattice codebooks are outside this check.

Both transcripts matched byte for byte under Python 3.11.15. Run from the repository root.

~~~
set -eo pipefail
src=artifacts/tc-followup/moments
rev=artifacts/tc-followup/reviews/randomized-oracle
shasum -a 256 -c "$rev/inputs.sha256"
python3.11 -B "$src/randomized.py" | cmp "$src/randomized.txt" -
python3.11 -B "$rev/check.py" | cmp "$rev/check.txt" -
(cd "$rev" && shasum -a 256 -c SHA256SUMS)
~~~
