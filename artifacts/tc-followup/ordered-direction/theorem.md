# A sharp joint price for selection and direction

Given a fixed proxy and a validation gradient, return **both** the true top 16 of 64 and the answer to a second question. Would updating on the proxy winners have preserved a centered update cosine of at least $4/5$ in the full gradient space? A yes and a no have different proof obligations. We compute their exact certificate prices.

## Assumptions and result

Use the [ordered oracle](../exact-set/README.md#the-observation-model) with disjoint blocks. The readout and full query are common. Each candidate costs one per further block through depth $L\ge1$. No prior candidate data. Pay a common depth $b\in[0,L]$ on all rows to define a proxy. The reference and proxy rank by gradient cosine at depths $L,b$ respectively, with smaller ID first at ties. Require nonzero visible candidate lengths, **positive query energy through $b$** and positive remaining query energy at every proper depth. All three are checkable. For example a query $(0,1)$ with $b=0$ and only the first coordinate visible has undefined proxy cosine despite positive remaining energy. In that case use full scoring or choose a defined proxy separately. Each row's unrevealed coordinates are arbitrary reals in the corresponding blocks, independently variable across rows. Require correctness on all such completions, treating an undefined cosine as a no.

Let $S,F$ be the proxy and reference sets. The centered vectors, up to a common factor, are
$$
 X=\sum_i(4\,1_{i\in S}-1)g_i,\qquad Y=\sum_i(4\,1_{i\in F}-1)g_i.
$$
For the price formula require both projections at $b$ nonzero on the returned sets. This can be checked as soon as $F$ is known. Positive definiteness of the visible Gram suffices for every $F$. If this check fails the procedure buys all remaining rows. The price theorem concerns the cases passing the check. In particular a promise that discards rival sets with a zero update must never be used to infer membership.

**Theorem.** The following four deterministic procedures give an exact pointwise price by taking the least of their final charges. This minimum is a hindsight comparison. Each procedure itself uses only purchased data. The procedure using the upper search and trying yes is within **$4/3$** of the minimum, sharp among deterministic procedures even on positive definite visible Grams.

1. Use the [upper search](../exact-set/README.md#a-pointwise-price-and-an-online-algorithm) for $F$ or the lower search for its complement, beginning at $b$. These two choices finish respectively all winners or all outsiders. Prices include the common $64b$ visits.
2. To prove yes, finish all disagreements $S\triangle F$. To prove no, finish all agreements. Skip rows already complete.
3. If anything is unfinished, test the target verdict for every displacement below. If proved, stop. Otherwise advance **all** rows at the shallowest depth one block. Repeat. On reaching full depth decide directly.

On a panel with nonnegative best outsider, the two upper procedures already give the pointwise price. The one trying the realized verdict always attains it. On a panel with nonpositive last winner use the two lower procedures instead.

## Why those observations are necessary

Membership alone forces a transcript to finish one of the two sides. Indeed an unfinished winner could have negative score and an unfinished outsider positive score simultaneously. On each side the priority search attains the componentwise least possible depths, by the nested endpoint argument in the [membership proof](../exact-set/README.md#a-pointwise-price-and-an-online-algorithm). Once membership is certified all remaining tails can vary freely without changing $F$. Every disagreement has coefficients of opposite signs. If unfinished it can drive the cosine arbitrarily near $-1$ by growing in a hidden direction, preventing a yes. Every agreement has equal nonzero coefficients. If unfinished it can drive the cosine near $+1$, preventing a no.

After the forced purchases, every remaining row has the same coefficient pair. The following table uses positive scalings of $(X,Y)$, preserving the verdict. Write $X',Y'$ for that pair and take the shallowest unfinished depth $h$.

| Finished side | Goal | Remaining rows | Scaled pair | Fixed hidden vector $d$, beyond $h$ |
|---|---|---|---|---|
| Winners | Yes | Neither set | $X,Y$ | $X'-Y'$ |
| Outsiders | Yes | Both sets | $X,Y$ | $X'-Y'$ |
| Winners | No | $S\setminus F$ | $X,3Y$ | $X'+Y'$ |
| Outsiders | No | $F\setminus S$ | $3X,Y$ | $X'+Y'$ |

In each row $d$ uses only fully observed candidates. Hidden parts of the scaled pair range over exactly
$$
 (d/2+z,-d/2+z)\quad\text{for yes},\qquad
 (d/2+z,d/2-z)\quad\text{for no}.
$$
The displacement $z$ ranges over the entire space after $h$. Even one row still at $h$ can supply any needed vector, canceling deeper observations on the other unfinished rows.

Thus, given the required purchases, whether a proof exists depends only on the **minimum** remaining depth. If it fails at $h$, every such row must move past $h$ in any sufficient transcript for that side and verdict. At a failure one can also realize the attempted verdict by growing that same row. Both answers remain possible. These facts prove sharpness by induction, since a procedure trying the wrong answer reaches full depth. If no other side is possible short of full payment, the matching procedure on the forced side is optimal.

For the upper procedure trying yes, any cheaper lower transcript already costs at least $48L$. If the true verdict is no, an upper transcript must finish the 16 winners and all common outsiders, totaling at least 48 rows. The upper procedure costs at most $64L$. This proves the factor under the stated nondegeneracy check. No ratio is claimed when that check fails.

**Sharpness.** Take $b=0,L=1$. Use a visible query unit coordinate and a hidden query scalar one. Give 16 candidates visible sign $+1$, the rest $-1$, each with an additional private visible unit tag orthogonal to the query and every other tag. Consider the path on which each hidden scalar equals its visible sign. The unnormalized scores are $\pm 2/\sqrt3$. The visible Gram is positive definite. Any correct procedure completes at least one sign group. Flip the hidden answer of the ID first completing a group. The path to this purchase is unchanged. That row now has score zero. Every unfinished opposite row can cross it. All 64 must be paid on this path. Yet the untouched opposite group alone suffices. Its scores separate strictly beyond the open bounds $\pm1$ of the other group, and $S=F$ implies cosine one with the visible nonzero sums. This costs at most 48. For larger $L$, put zero gradients and zero query energy in the intervening blocks and keep the query scalar and answers in the final block. The proof applies to the first group completed through that block.

## One quartic is enough

Let $P,Q,T$ be the two squared lengths and dot of the scaled pair through $h$, and $D=\|d\|^2$. Here $P,Q>0$. Denote final squared lengths and dot by $A,B,C$. The decision is $10C-8\sqrt{AB}\ge0$.

At fixed $\rho=\|z\|$, the first two quantities are $P+D/4+\rho^2+z\cdot d$ and $Q+D/4+\rho^2-z\cdot d$. Their sum is fixed. The dot is $T+\rho^2-D/4$ for yes and $T-\rho^2+D/4$ for no. To refute no we maximize the margin, hence minimize $AB$, attained at a collinear endpoint $z\cdot d=\pm\rho\sqrt D$. To refute yes we maximize $AB$, moving the lengths toward equality. Relax the dot to the interval between these endpoints. Until equality becomes possible the maximum is at an endpoint. Beyond this first radius the balanced margin grows with slope two in $\rho^2$. Its minimum on that region occurs at the first radius, also an endpoint. All adverse extrema are therefore attained by collinear choices even when the tail has dimension one. When $D=0$ the direction of $z$ is immaterial.

For $D>0$ use $z=s d/2$ and set $t=D,r=2D$. For $D=0$ use $s$ twice the signed length along a fixed hidden axis, $t=1,r=0$. With $\sigma=1$ for yes and $-1$ for no,
$$
 4A=4P+D+rs+ts^2,\quad 4B=4Q+D-rs+ts^2,\quad
 4C=4T-\sigma D+\sigma t s^2.
$$
Use the quartic $H=25(4C)^2-16(4A)(4B)$, leading coefficient $9t^2>0$. For yes require $4T-D\ge0$ and $H\ge0$ everywhere. The latter holds exactly when it has no real root of odd multiplicity. For no, $4T+D\le0$ suffices, otherwise require **no root at all** between $\pm\sqrt{(4T+D)/t}$. At those endpoints the dot vanishes and $H$ is strictly negative. A touching root inside would already give a yes.

The [exact implementation](extremes.py) uses integer Gram units, Sturm counts and signs at quadratic endpoints. Alternating distinct-real-root counts of the polynomial, its gcd with its derivative and successive such gcds counts the roots of odd multiplicity. Each multiplicity $m$ contributes $m$ alternating ones. The polynomial degree is fixed. Coefficient size and formation of the visible sums still cost work.

**Boundary.** Take $P=Q=9,T=9,D=4$ for yes. At $z=0$ the squared lengths are ten, the dot eight, and all common shifts pass. Increasing $D$ to five breaks the guarantee. For no at $P=Q=4,T=3,D=4$ the center has squared lengths five and dot four, ruling out a strict negative verdict. These checks also exercise repeated roots.

## A check from the observations

After either upper attempt, bound the cost of the lower alternative. The largest current outsider lower key is at most the true best outsider. A lower certificate must finish every outsider and each forced winner. For each other winner charge at least the first observed depth at or beyond $b$ whose lower key beats this bound. All winner prefixes are available. If the upper attempt matched the verdict, it is optimal on its side. When it guessed wrong and finished every row, the full panel also lets the reader check whether the matching procedure could have stopped sooner. In either case comparing that side's price with the lower bound can prove global optimality. This comparison adds arithmetic without purchasing any coordinates.

[Reproduction and accounting](README.md) · [Earlier free-displacement sufficient test](../gate/angles.py) · [Full-probe lower bound in a different oracle](../papers/selection.md)
