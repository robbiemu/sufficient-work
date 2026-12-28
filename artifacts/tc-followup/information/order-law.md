# When is decreasing residual length the right order?

In the [common-row problem](common.md), after fixing every switched row the remaining uncertainty is one vector sum. Let $m$ be the number of positive remaining lengths $\ell_i$. Absorb the signs of the common coefficients into their **oriented** unit directions $v_i$. Thus
$$
 x=p+a+u,\quad y=q+b+u,\qquad u=\sum_i\ell_i v_i .
$$
The visible $p,q$ are nonzero and fixed. The known $a,b$ lie in the common hidden space of dimension at least three. Any unit directions there are admissible. A certificate must work on this entire class. A probability law, where stated, is used only to compare how quickly policies obtain such certificates.

## Worst case with a fixed request

**If strict passes and strict failures are both possible, every remaining positive-length row can be necessary on one transcript.** Revealing them all clearly suffices. This statement allows even an adaptive choice of which row to buy. It holds regardless of the supplied numerical score order.

For $m=1$ the assertion is immediate. Otherwise the attainable sums fill a closed annulus with nonempty interior. Write
$$
 f(u)=2x^\top y-2\rho\|x\|\|y\|,\qquad 0<\rho<1.
$$
There is an interior zero $u_*$ with $u_*\ne0$ and nonzero gradient. In fact the strict signs occur at interior points by continuity. Join them inside the open annulus avoiding zero and the line through $-a,-b$ (just the point when $a=b$). This is possible in at least three dimensions since the annulus is open and connected and a polygonal path can be perturbed off a finite union of lines. For $a\ne b$ the gradient divided by two is
$$
 (1-\rho\lambda)(a+u)+(1-\rho/\lambda)(b+u),
 \qquad\lambda=\|y\|/\|x\|.
$$
It cannot vanish off the line, since the two vectors are independent and the coefficients cannot both vanish. For $a=b$ the margin is a convex differentiable function of $\|a+u\|^2$ by the geometric mean inequality for concavity. A zero with zero scalar derivative would be a global minimum, contradicting a strict negative value.

Realize $u_*$ with no summand parallel to the gradient. For two lengths, strict triangle inequalities give a noncollinear decomposition. More generally choose the length of the sum of all but the first within its attainable interval and strictly between $|\|u_*\|-\ell_1|$ and $\|u_*\|+\ell_1$. The interior annulus conditions are precisely what permits that strict overlap. Rotate this nondegenerate triangle about $u_*$ so its two summands avoid parallelism with the gradient. After decomposing the second summand into its prescribed lengths one may rotate that decomposition about its sum. Vectors parallel to the sum already avoid the forbidden line, and the other finitely many directions can avoid it simultaneously.

At this one configuration each row can be varied individually on its sphere with nonzero directional derivative. Every omission hides a possible failure. The equality case itself passes. One may also move slightly to the strict passing side while preserving a failing alternative on each individual row, by continuity and finiteness. In particular, if a randomized rule must accept every passing completion surely and falsely accepts any failing completion with probability at most $\eta$, its worst-case cap must be at least $\lceil(1-\eta)m\rceil$. Couple each one-row alternative with the passing input using the same coins and sum the probabilities of querying each row. This completeness requirement differs from one covering only perfect membership.

## A checkable condition for good average cost

Suppose conditional on the public data and the switched rows the $v_i$ have an **exchangeable joint law**. No spherical uniformity or independence is needed. Let $0<h<m$ be a probe allowance. Check the lengths before any common probes. If
$$
       \max_i\ell_i\ \le\ \text{sum of the smallest }m-h-1\text{ lengths}, \tag{7}
$$
then revealing the $h$ largest lengths maximizes the probability of a determined answer over all adaptive strategies with at most $h$ probes. This holds for any decision depending on the total sum. An ideal stopping test is assumed. The condition holds when enough small rows remain to balance any one large contribution. It is especially natural with many comparable lengths. It is restrictive near exhaustion or when a few gradients carry most of the length.

**Proof.** By (7), every possible remaining set of $m-h$ rows can realize its entire ball of radius the sum of its lengths, by polygon addition. Compare two fixed $h$-subsets differing in one index. Couple the revealed directions by swapping those indices, valid by exchangeability. Replacing a revealed length $s$ by a larger $r$ moves the known center by $r-s$ and reduces the remaining radius by $r-s$. Thus the new feasible ball lies inside the old one. Any formerly determined answer stays determined. Repeated exchanges prove the fixed-subset comparison.

For adaptivity, pad early stops with further probes. Induct on $h$. Conditional on the first chosen ID and observed direction, the remaining directions are exchangeable. Every terminal remaining set still has the ball property. By induction the best remaining choice can be the largest $h-1$ unobserved lengths irrespective of the observed value. The resulting strategy queries a fixed subset once the first ID is fixed. The preceding comparison finishes the proof, also for randomized strategies by conditioning on their coins.

Condition (7) at $h$ implies it at all smaller horizons. The chance of still needing another probe is therefore minimal at each such horizon. Summing these probabilities proves optimal expected **truncated** stopping cost through $h+1$. For an alternative information contract allowing every radius from zero to each maximum with exchangeable normalized vectors of norm at most one, the same proof works at every horizon without (7). A norm bound alone already gives a ball.

## A two-row obstruction even with isotropy

Take $\rho=4/5$, $p=-q$ a unit vector and $a=b=-2e$ for a hidden unit $e$. The test becomes $\|u-2e\|\ge3$. Two common lengths remain, 6 and 2. Use independent identically distributed hidden directions, uniform on the ten vertices of a regular simplex in dimension nine with probability $99/100$, and uniform on the unit sphere otherwise. One vertex is $e$. This is centered, isotropic and has full support.

After revealing length $r$ at dot $z$ with $e$, the known midpoint has squared norm $d^2=4+r^2-4rz$. The last unknown length $s$ gives midpoint norms from $|d-s|$ through $d+s$. On the simplex component, $z=1$ or $-1/9$. Starting with 6 leaves ambiguity at $z=1$. Starting with 2 determines success at both dots, since $d<3$ and $s=6$. Thus the probability of needing both probes is at least $99/1000$ with the larger first and at most $1/100$ with the smaller first. Here (7) fails. The annulus hole matters.

For a 16-of-64 embedding use one exchange, with residuals $-4e$ on the two switched rows. Take their visible scalars to be $1+2A$ and $-1+2A$ along $p$, with $A=23/1000$. Give 15 common winners visible scalar $-1/1000$ and 47 common losers $1/1000$. With coefficients $3/4,-1/4$ the common visible contribution is $-A$ and the two total visible parts are exactly $1,-1$. Give two common losers residual norms 24 and 8 and all other common rows zero residual. A query $-p$ puts the negative visible rows strictly above all positive ones. The readout list is supplied separately.

## Incidence in the recorded bank

Among the [648 requests](../plans/common-probes.md), the 34,425 active common rows give 33,777 positive probe horizons strictly below full acquisition. The conservative length test certifies (7) at 25,150 of these horizons. On 446 requests the observed stop was no later than the last certified horizon, counting the trivial zero-probe case. The total length-only ceiling on expected regret is 8,627 rows, counting one for each uncovered horizon. **The exchangeability assumption is unverified.** These counts describe the condition on lengths only. The deterministic bounds on actual probes require no distribution. All 645 initially ambiguous requests separately satisfy the strict two-sign hypothesis for the worst-case statement.

[Exact check](order_law.py) · [Transcript](order-law.txt). Run `python3.11 -B artifacts/tc-followup/information/order_law.py` after the [common-row replay](common.md). It tests the two-row example and counts horizons using the existing exact Gram summaries. No new model acquisition.
