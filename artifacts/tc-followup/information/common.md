# After revealing every changed gradient

For each of the 648 cases left undecided by the [exact switch-norm check](switch.md), give the service **the actual switched gradients** and replace the 330 observation intervals by their exact values on the recorded full Gram. The lists are still fixed. Only three more cases become determined. The other **645** still admit both answers, even with those particular rows fixed. Their uncertainty is in the part shared by the updates.

A sequential check that probes large remaining contributions first settled every case on the [numerical reference](../reviews/qwen-angles/review.md). Counting every switched row and the first-stage charges across all 2,040 pairs, the policy uses **33,040 candidate returns** instead of the earlier 45,542 with full fallback. The extra precision on the paid entries is a change of contract. These are row counts in a retrospective study. No speedup is inferred.

## What can still change

Work with the [supplied masks and access conditions](../plans/common-probes.md), allowing arbitrary joint completions. Use the two known four-times-centered coefficient vectors $c,d$ with entries 3 and $-1$. Project all gradients on the span of the query bank by the 330 exact observations. Among the remaining orthogonal components, fix those already revealed. These include every switched row, so all remaining coefficients agree. Write the updates as
$$
   x=p+a+u,\qquad y=q+b+u
$$
with $p,q$ the query projections, $a,b$ the known residual contributions and $u$ the unknown common sum. Require $p,q$ nonzero, checked throughout this replay. For remaining rows set $\ell_i=|c_i|$ times the residual norm. The [polygon rule](../probes/completion.md) gives exactly
$$
  L\le\|u\|\le U,\qquad U=\sum\ell_i,\qquad
  L=\max(0,2\max\ell_i-U).
$$
Take $L=U=0$ on the empty list. All orientations are allowed. At least three hidden dimensions suffice here. No independence, identity or fixed-anchor assumption enters. The known residuals stay fixed in the ambient space.

### Test for the earliest determined answer

Let $X,Y,Z$ be the two squared lengths and cross product of $p+a,q+b$ and let $P,Q,T$ be those of $a,b$. For $\lambda>0$ define
$$
 C=10Z\lambda-4(X\lambda^2+Y),\quad
 \alpha=5\lambda-4\lambda^2,\quad \beta=5\lambda-4,\quad
 A=\alpha+\beta,\qquad W=\|\alpha a+\beta b\|^2.
$$
On the sphere of radius $s$ the minimum and maximum of
$5\lambda[2x^\top y-(4/5)(\lambda\|x\|^2+\|y\|^2/\lambda)]$ are
$$
                    C+A s^2 \ \mp\ 2s\sqrt W .                         \tag{6}
$$
This follows by orientation against or along the displayed known vector. The entries $P,Q,T$ evaluate $W$.

* **Some strict success** is equivalent to a positive maximum for some $\lambda$, by equality in AM–GM at $\lambda=\|y\|/\|x\|$. Strict failure throughout is equivalent to a negative maximum for every $\lambda$.
* **Strict success throughout** is equivalent to a positive minimum for some $\lambda$. For the nontrivial implication, the feasible Grams of $a,b,u$ form a compact convex set with a fixed leading block and last diagonal in $[L^2,U^2]$. Any such Gram can be realized with $a,b$ fixed since their span has dimension at most two. The margin $2x^\top y-2(4/5)\|x\|\|y\|$ is convex and differentiable in these entries by concavity of geometric mean and the nonzero projections. At a minimum the first-order inequality supports it everywhere by the linearized expression at the minimizing ratio. Its value there is the same by AM–GM. This also proves that a negative minimum in (6) for **every** $\lambda$ is equivalent to some strict failure.

To test either envelope use $C,A$ themselves for the first minimum and negate them for minus the second maximum. Minimize $C+A s^2-2s\sqrt W$ for $L\le s\le U$. Test the two endpoints and, only for $A>0$ and $A^2L^2\le W\le A^2U^2$, the stationary point where the value is $(AC-W)/A$. An endpoint is positive if $C+A s^2>0$ and $(C+A s^2)^2>4s^2W$. It is negative if the former is negative or the latter strict inequality reverses. These conditions involve only polynomial signs of degree at most four.

[The verifier](annulus.py) sets $\lambda=t/(1-t)$, clearing positive homogeneous denominators on $0<t<1$. It certifies signs by Bernstein coefficients on $[0,1]$ with exact integer subdivision, using point signs at dyadic midpoints for existence. If strict signs cannot be proved, including a possible equality, it returns unknown. A call is capped at 512 nodes and depth 48. It uses an outer interval for universal claims and an inner interval for opposite strict examples. Integer square roots enclose each length in the scaled units of the determinant-cleared table. With one unknown row its squared radius is exact. A zero residual is known. On the replay no sign or precision limit prevented a decision.

## Charges and a lower bound on any common-row order

[The policy](common.py) sees only the paid data, row IDs and Gram entries among the returned rows. It orders the common rows by decreasing $\ell_i$ with lower ID first on ties. Each probe updates the known moments from the new row's dots with those already returned. It stops at the first forced answer. The [complete chains](common.json) record a strict alternative of each sign at **every** earlier prefix. This proves earliest stopping in that order. The [replay](common.txt) used 406,299 subdivision nodes including repeated interval checks, at maximum depth 10. Lower-bound calculations using the reference are separate.

| Outcome on these 648 | Pairs | Changed rows | Lower bound on common rows from lengths | Stronger lower bound using actual returned orientations | Common rows used |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fails | 305 | 4,050 | 2,263 | 3,335 | 8,734 |
| Passes | 343 | 2,996 | 4,038 | 6,440 | 13,190 |
| Total | 648 | 7,046 | 6,301 | 9,775 | 21,924 |

For the first lower bound, suppose any $h$ common rows are revealed. Their total length is at most $S_h$, the sum of the $h$ largest lengths. If $U-S_h\ge2\max\ell_i$, the rest can generate every vector up to their total length. The contribution already revealed has length at most $S_h$. Hence the possible **total** common vectors still include the ball of radius $U-2S_h$ when nonnegative. If that ball admits both signs, no deterministic exact policy can stop after $h$ common rows. The same reasoning applies to each adaptive transcript. For $h=0$ one may directly test the original annulus.

For the second lower bound the auditor can use the measured Gram. Write $v_i$ for the actual coefficient-weighted residuals among the common rows. For $h\ge1$ let $d_i(h)$ be $\ell_i^2$ plus the $h-1$ largest signed $v_i^\top v_j$ among other common rows. On any $h$-subset $J$,
$$
 \Big\|\sum_{i\in J}v_i\Big\|^2\le\sum_{i\in J}d_i(h)
 \le\text{the sum of the largest }h\text{ values of }d_i(h).
$$
Thus one can replace the second $S_h$ by the smaller of $S_h$ and an upper square root of the latter sum. The search only uses individually rechecked bounds, without assuming that these relaxations are monotone. Unqueried off-diagonal entries enter the auditor's lower bound alone.

There were three requests needing all 64 under the proposed order. On `marketing` with masks 300263431632597442 and 12384976513323394 the first 12 returns are switched. After **51 more** both answers remain possible. The last row forces failure. The lower bound for any order on the measured instance is 15 additional rows, so order optimality on this case is open.

The 594 cases previously approved with an exact switch norm contribute another 4,070 switched rows. The other 798 were already settled without one. Thus with the same first stages, total charges on this reference lie between 20,891 and 33,040 for an optimal choice of common rows. Recomputing all 64 per pair costs 130,560, reduced to 79,488 if allowed the same original prechecks. With enough storage one can instead retain a reusable Gram or precompute answers. Any fresh scoring, setup of the bank, per-probe contractions, exact-arithmetic verification, storage and subsequent execution of the selected update are separate. Current totals do not compare resident runtimes.

## Replay and scope

Run `python3.11 -B artifacts/tc-followup/information/common.py` and compare to [common.txt](common.txt). The input [switch table](switch.json) supplies both the previous decisions and the row charges. The verifier recomputes the recorded switch norm on every case entering the new stage. It checks the full reference through the Gram receipt and uses its exact dyadic entries. The policy does not receive the numerical verdict. The audit checks it only after stopping.

This addresses how much new information an exact directional check needs **after scoring**. It makes no assertion that the simulated residual rotations are actual model gradients. It does not establish a way of avoiding the original full scoring pass. A separate question is whether decreasing residual length is optimal for a representative distribution, or even for a more informative geometry of the unseen rows.
