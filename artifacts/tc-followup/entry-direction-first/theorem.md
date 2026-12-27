# A selection threshold can bound an unseen gradient

[Ordered selection](../exact-set/README.md) buys the actual winners. [Joint selection and direction](../ordered-direction/theorem.md) buys them and certifies a cosine. Now ask only whether it is safe to use the proxy. We give an exact criterion under a checkable common-depth condition and a sufficient version at mixed depths. It uses no candidate length record.

## What is visible

Use the [joint oracle and centered sums](../ordered-direction/theorem.md#assumptions-and-result). There are 16 winners among 64. Score with the full dot divided by candidate length, omitting the common query norm. Use a nonzero query through proxy depth $b$, positive candidate lengths there and positive remaining query energy at every proper depth. Let $S$ be the proposed set. Each purchase extends one candidate by one block, with unrestricted, independent unseen tails. Finish the members of $S$ first. The other rows may have been advanced further than $b$ individually.

At this checkpoint at least 16 rows are fully known. Write $f_1,\ldots,f_{16}$ for the best 16 **finished** rows, ordered by score then increasing ID. Let $w$ be the score of $f_{16}$ and $h$ the shallowest unfinished depth. Write $v$ for the full query after $h$. Suppose
$$
                             w>\|v\|.                                      \tag{1}
$$
The check is available from the observations. When it fails strictly, an unfinished row at $h$ can take an arbitrarily large positive multiple of $v$. Give all other unfinished rows negative scores. The large row will enter, dominating both centered sums with opposite signs. An error-free approval is then impossible at this checkpoint. At equality the same obstruction works if that row's prefix dot is positive. A nonpositive dot approaches the limiting score strictly from below.

## Which rows could enter?

For $m=1,\ldots,16$ choose $m$ unfinished rows $A$ to join the first $16-m$ finished IDs. Each must beat the key of $f_{17-m}$, including priority. Write $\sqrt t$ for that finished score. This condition is necessary and sufficient. To see sufficiency, give all other unfinished rows negative scores. The finished top set alone is always possible. Different $A$ give distinct full sets $F$. If there are fewer than $m$ eligible rows, larger $m$ are impossible as their cutoff is higher. The [reader](reader.py) counts combinations before enumerating. A cap of 256 can cause deferral.

Write $h_i$ for the observed depth of a possible entrant. Its visible squared length is $p_i>0$, its visible query dot $a_i$ and its unseen query vector $v_i$ is the restriction of $v$ to coordinates beyond $h_i$, extended by zeros. Put $V_i=\|v_i\|^2$. By (1), $t>V_i$. A necessary condition for an entrant is $a_i>0$ since the key is capped by $\sqrt{V_i}$ otherwise. For $a_i>0$ the best score is $\sqrt{V_i+a_i^2/p_i}$, attained at $u_i=p_i v_i/a_i$. Apply the tie rule at this endpoint. The closure of its eligible hidden vectors is exactly
$$
 u_i=\frac{a_i}{t-V_i}v_i+z_i,\qquad
 \|z_i\|^2-\frac{\langle v_i,z_i\rangle^2}{t}\le
                 R_i^2=\frac{a_i^2}{t-V_i}-p_i.                         \tag{2}
$$
All vectors in (2) are supported after $h_i$. Square the desired score inequality and complete the square. The negative sign branch is impossible, since $a_i>0$ and $\|v_i\|<\sqrt t$. A zero radius is legal only for an attained winning tie. Otherwise any excluded boundary point is approached by strict wins. This is the source of the length bound. A bound on an *unselected* row is unnecessary.

## A sharp common-depth test

For each possible $F$, compute the two centered sums through $h$ and their Gram entries $(P,Q,T)$ in the order proxy and full. Require $P,Q>0$ for each set tested. Positive definiteness of the visible Gram suffices. Take
$$
 d = 4\left(\sum_{i\in S}g_i-\sum_{i\in F}g_i\right)_{>h}.
$$
Include all paid parts and replace the hidden vectors of $A$ by their centers in (2), yielding $d_0$. The only remaining terms in $d$ are $-4\sum_{i\in A}z_i$. The other unfinished candidates affect the two centered sums equally.

**Theorem.** Suppose every unfinished row is at depth $h$, (1) holds, and for every possible $F$ there are at least two unfinished rows outside $F$. The latter condition holds automatically with 18 or more unfinished rows. Then a universal yes is possible **if and only if** for every possible $F$ the [common displacement test](../ordered-direction/theorem.md#one-quartic-is-enough) at $(P,Q,T,D_*)$ passes. Here
$$
 D_*=\max_z\big\{\|d_0+z\|^2:\ \|z\|^2-\langle v,z\rangle^2/t\le r^2\big\},
 \qquad r=4\sum_{i\in A}R_i.                                          \tag{3}
$$
For $A$ empty use $D_*=\|d_0\|^2$ without $t$. At unequal depths or with fewer free losers the same test is sufficient.

Indeed at a common depth all ellipsoids are dilates of the same centrally symmetric convex body, so the sum is exactly (3), up to closure. At mixed depths each smaller ellipsoid is a section of the larger shape with its own radius, since $v_i^\top z_i=v^\top z_i$. Thus (3) still encloses every admissible difference.

The most adverse margin over arbitrary common shifts depends only on $D=\|d\|^2$ and is nonincreasing in $D$. To increase it from squared difference $D$ to $D+\delta$ in the argument of the test, embed the pair in one more hidden dimension and add $\pm\sqrt{\delta}/2$ to the hidden vectors. The dot decreases by $\delta/4$ and both squared lengths increase by $\delta/4$. The collinearity proof shows the same minimum in every positive hidden dimension. An upper bound on $D$ therefore suffices.

For necessity take any feasible entrants. Two unselected rows can realize **any desired common sum** after $h$. Once all other tails are fixed, split the required vector into two parts with arbitrarily large opposite components. Both scores are then below the positive cutoff by (1), whatever the direction, so the selected set is unchanged. This also works in one hidden dimension. Thus the displacement really is free. A failed common test means a strictly bad margin. If the farthest point in (3) requires a forbidden tie, nearby strict winners still fail by continuity with that common shift. This proves necessity. The theorem is exact for the mathematical test, before any enumeration cap or numerical relaxation.

## Evaluating (3)

Put $\lambda=t/(t-\|v\|^2)>1$. Let $B$ be the squared component of $d_0$ along $v$ and $C=\|d_0\|^2-B$. For $r>0$,
$$
              D_*=\inf_{\mu>\lambda}
              \mu\left(r^2+\frac C{\mu-1}+\frac B{\mu-\lambda}\right).  \tag{4}
$$
Subtract $\mu$ times the quadratic constraint from the objective. Completing squares gives the displayed upper bound at any $\mu>\lambda$. Its derivative is $r^2-C/(\mu-1)^2-\lambda B/(\mu-\lambda)^2$. At an interior minimum use perpendicular and parallel components $d_{0,\perp}/(\mu-1)$ and $\lambda d_{0,\parallel}/(\mu-\lambda)$ for $z$. They satisfy the constraint at equality. If $B=0$ and $C\le r^2(\lambda-1)^2$, use the endpoint $\lambda$ by continuity, filling any unused radius in the parallel direction. For $C=0$ the exact answer is $(\sqrt B+r\sqrt\lambda)^2$.

The [implementation](ellipsoid.py) rounds each radius up on a dyadic grid, uses the hard endpoint or an axial formula when applicable and otherwise evaluates a rational upper bound after 24 bisections of the derivative bracket. The first upper endpoint $\lambda+\sqrt{(C+\lambda B)/r^2}$ suffices by direct substitution. It rounds the result up to an integer Gram unit. Multiplying radicands before rounding in the axial case protects the rational boundary in [the control](controls.py). Upper rounding can still make a valid release inconclusive.

## A lower bound on this panel

Suppose the actual best outsider is positive. This last condition is for hindsight, checked with the full reference. An error-free approval must finish every member of $S$. Otherwise give it a large negative query multiple. The other actual scores suffice to exclude it and it makes the centered cosine tend to $-1$. For each $i\notin S$ take the actual sixteenth score among all **other** candidates. This is the best outsider if $i$ wins, otherwise the last winner. At any prefix whose remaining query length exceeds that score, a large positive query multiple enters while all other candidates are held fixed. It sends the cosine to $-1$. Equality of the two thresholds with a positive prefix dot also works. Thus each such row must advance to at least its first surviving depth. Sum these minimum purchases and the compulsory proxy rows. If an abstention costs full, the same lower bound applies to total work on each good request, and bad requests cost full. This proof does not require the policy itself to buy $S$ first.

[Study and examples](README.md) · [Earlier bound allowing risk](../omission/theorem.md)
