# Independent review of the centered direction test

**Verdict.** I support the [proof](../../t/theory/direction-general.md) under its independent-shell model. The exchange supremum is exact. The quartic suffices even with correlations, and its converse uses the stated ability to move the common center. I found no failing replay or counterexample under these assumptions.

This is an independent Codex agent review at base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [input hashes](inputs.sha256) identify the proof, [program](../../t/theory/direction_general.py), [transcript](../../t/theory/direction_general.txt) and [local T criterion](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

**Scope of independence.** For the exact claims I use one fixed attainable validation body of length $E$ at which the entire product of candidate shells is possible. Independence only among the candidates as the validation body varies would be too weak. In the scalar $m=1$ example, let the validation sign follow the sign of the A body, taking positive at zero. All candidate tuples are possible and the validation length stays $1/3$. Yet the aligned A score is increasing on $[0,1]$, with minimum $19/(6\sqrt{10})$, above the global B maximum $\sqrt{329/360}$. A always wins in that correlated model.

## Selection and exchange

The best and worst keys are simultaneously attainable on any designated winning and losing sides by using the validation axis with opposite signs. An arbitrary axis works at $E=0$. Lexicographic order gives the strict key separation in the note even when scores agree. Maximizing or minimizing the number of rows ahead of one row also proves the compulsory and impossible membership tests. The fixed group may be empty.

For $T=t_->E$ any winner needs $a>0$. At length $z$ it must satisfy
$$
(T^2-E^2)z^2-2aEz+T^2 n-a^2\le0 .
$$
Its larger root clipped at $U$ is valid since feasibility already ensures intersection with $[L,U]$. A priority loss at that root implies a strictly feasible point. Convexity gives a sequence approaching the root from that point. A losing pivot at positive score has positive numerator and realizes its minimum at $-Ue$. The other losers with nonnegative numerators do likewise, while those with negative numerators stay below zero. All exchanged contributions then align. Reversing score, priority and winning status gives the negative branch. In the middle branch any changed winning endpoint is strictly above $E$ and any changed losing endpoint strictly below $-E$ by the derivative signs and limits at infinity. Unchanged endpoints respect the original key cut.

A tie can be the only feasible point. Take $k=1$, $q=(1,0)$, $E=3/5$, heads $(4,3),(1,0)$ and shells $[0,5],[0,0]$. The first row reaches the second's score of one only at the aligned radius $15/4$. Reversing the IDs rules out that exchange. The [checks](check.py) include this tangency, reflected negative cuts, $t_-=E$, $t_+=-E$, fixed lengths and $E=0$. All 3,796 two-coordinate completions on 12 panels respected the bounds.

## Angular test and converse

At $\delta=0$ only the center norm matters. At fixed center norm and positive exchange length, reducing $|K|$ can only lower the margin. If $|P-R|/2$ exceeds $\|u\|\delta$, a collinear center minimizes $|K|$. Otherwise a collinear center of length $|P-R|/(2\delta)$ balances $K$ while reducing or preserving $J$. Its margin is at most the original one since $\rho<1$. Scalar concavity in the second body reduces the distance constraint to the two endpoints, which are equivalent under simultaneous negation. The sign guard requires the smallest dot product to be nonnegative. If $r=0$ it forces $D=0$, where small nonzero scalar bodies give negative margin.

A negative endpoint margin forces the center strictly inside the radius in (3) by $\|x\|\|y\|\le J$. Varying the fixed rows keeps their membership, the number of remaining winners and the ordering of all remaining rows unchanged. Their balls add to the full correction ball since $L_i=0$ and $s_i=f_i$ there. Thus each member of an approaching exchange sequence can have the desired center. Strict negativity survives for a sufficiently close member.

**An asymmetric witness.** Take $k=1$, scalar heads $(4,9,-34)$ in ID order, $q=1$, $v=1/4$, zero lower bounds and caps $(3,20,66)$. The first row wins the head tie. When the second wins, $p=11$, $r=16$, $T=13/20$ and $D=89/4$. The third row always loses. At $\rho=171/1000$ its radius $22$ exceeds $23/6+\sqrt{(25+D^2)/(2(1-\rho))}$ in (3). The guard passes and zero center at distance $D$ passes. Center $-3/8$ fails. With bodies $(-3,t,(t-3/4)/2)$ the first row wins at $t=77/4$ by priority. At $t=19249/1000$ the second wins and the true centered cosine is below target.

### Independent polynomial check

The supplied program removes two copies of repeated factors at each iteration and counts real simple roots at that iteration by Sturm variations. This detects precisely odd real multiplicities. I checked the quartic independently. Put $h=D^2/4$ and shift $z$ by $D/2$. The more adverse sign of the shifted variable reduces the polynomial to $a u^4+b u^2-|c|u+d$ on $u\ge0$, with
$$
\begin{aligned}
a&=1-\rho^2, & b&=2(C-h)-\rho^2(P+R-2h),\\
c&=\rho^2D(P-R), & d&=(C-h)^2-\rho^2(P+h)(R+h).
\end{aligned}
$$
For $c=0$ minimize a quadratic in $u^2$. Otherwise $d\le0$ fails. For $d>0$ the derivative starts negative and crosses zero once on the positive axis since its derivative $12au^2+2b$ increases there. At that minimum the value is $d-bu^2-3au^4$. Hence passing is equivalent to a nonnegative first derivative at $u=\sqrt{(\sqrt{\Delta}-b)/(6a)}$, where $\Delta=b^2+12ad$. Substitution gives $\sqrt{\Delta}+2b>0$ and $2\Delta^{3/2}\ge27ac^2-6b\Delta+8b^3$. The check retains signs before squaring.

This agreed with the implementation on 1,520 unequal-norm noncollinear cases at positive distance, with 550 passes and 970 failures. Another 610 cases use quadratic minimization or the planar identity $\det(x,y)^2=\|x\|^2\|y\|^2-(x^\top y)^2$, which yields two quadratic inequalities for collinear heads.

## Projection

For each scalar $z$ the unsquared margin is affine minus a nonnegative multiple of a norm of an affine map in $(r,D)$. Its nonnegative region is convex. Intersecting over $z$ preserves convexity. Each feasible set has a unique designated pivot once the branch is fixed. In that case the cap for each allowed role is fixed, so the projected choices really are fixed-count subset sums up to translation.

A supporting direction can expose a vertex strictly among distinct sums. Perturbation preserves that gap and separates all unequal optional vectors. Duplicate vectors need only one ID choice for the quartic. The converse still requires (3) on a realizing set or an explicit witness. Keeping independent columns preserves the comparison image. With strict signs scaled to unit lower bounds, a direction orthogonal to the tight rows can move toward a new tight row until the rank is full. Such a row exists by spanning and is independent of the old tight rows. This justifies enumeration even at degeneracies. Normalizing nonzero pair differences in the code preserves the arrangement. The polynomial bound counts exact operations at fixed affine dimension, with radical arithmetic and comparisons charged as primitives. Bit complexity can be larger.

For three eight-row families and every $k$ the checks compared all 762 feasible sets to 315 vertices across the pivot cases using a monotone-chain hull. For $E=0$ and a common positive head score, each winner's length ratio is bounded above by the smallest $U_i/\|H_i\|$ among losers. For a common negative score the roles reverse. At $E=1$ with positive unit query, the caps work directly. Additional checks cover identical vectors, deficient rank and the eight vertices obtained by selecting three of the six signed coordinate vectors.

## Logistic example and settlement scope

Differentiating the scaled logit at the stated checkpoint gives $(\log 2)(h_i,v_i)$. The negative loss derivative contributes $1/3$ for every candidate and $1/9$ for validation. Uniform candidate scaling preserves population centering. The independent check takes exact one-coordinate logit differences with tilted side direction $(3/5,4/5)$. The head cut is strict. Zeroing any desired winners among A and B and suppressing the others realizes every choice. The checks realize all 98 choices over $m=1,2,3,4$. For $m=16$ the count $601080390$ follows by summing $\binom{16}{j}^2$, without enumerating those sets.

The A minimum has squared score $289/396$. Substitution at B radius $17/5$ gives the same squared score and the derivative there is negative. A B entrant must beat this minimum strictly, so its radius is below $17/5$. With $j$ such entrants, $r=(0,12m,3m-6j)$ and $D=22j/5$ give a segment. At the disjoint endpoint $P=R=153m^2$ and $C=135m^2$. The margin is bounded below by $C-\rho P-(1+\rho)D^2/4$ with equality in the limit of zero center and maximal exchange. Centering the C bodies as in the note yields cosine tending to $1627/1973$ from above. The tie restores A. Interior projections have strictly positive target margin because the all-A endpoint has strictly positive margin. The cap-only value $419/733$ follows by substituting $11m$.

**Quantitative boundary.** For $m=1$ and both C bodies zero, write $\rho=1627/1973$, $D=22/5$. Upon a B win the center is $u=(b_A+b_B)/4$, so $\|u\|\ge(\delta-2)/4$ and $\|u\|\le D/4$. The margin is at least
$$
(1-\rho)\|u\|^2+(1+\rho)(D^2-\delta^2)/4.
$$
Splitting at $\delta=4$ gives at least $(1-\rho)/4$ in either range. Since $J\le153+D^2/4+D^2/16<160$, the actual cosine exceeds $\rho+(1-\rho)/640>8249/10000$. The unchanged free-center test fails at $8249/10000$. This gives a concrete boundary for the converse.

For [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md), the strict cutoff $63/(4\sqrt{3277})$ certifies all C rejections from visible bounds. Exact evaluation of A and B saves $2m$ full scores against evaluating all $4m$. The same shortcut is available to a direct scorer. On the stated panel all 32 single changes at $m=16$ changed both the selected set and the changed row's cutoff decision. Skipping one of these fields leaves every adaptive reply identical on that pair. The lower bound counts independent side-field reads for deterministic exact decisions. The zero-read direction certificate addresses a separate target. Forming updates, computing the exact mean, elapsed time, external literature claims and later training steps are outside this check.

## Reproduction

Both comparisons gave empty diffs with Python 3.11.15. The [check transcript](check.txt) records finite tests. The general claims above rest on the proof audit. The check loads the supplied Python file only for differential comparisons against the independent calculations. From the project root run

```sh
d=artifacts/tc-overnight/reviews/direction-general
p=artifacts/tc-overnight/t/theory
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/direction_general.py" | diff -u "$p/direction_general.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```
