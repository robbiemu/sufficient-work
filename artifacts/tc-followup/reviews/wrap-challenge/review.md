# Independent check of the wrapping, rank and range claims

The wrapping theorem, rank criterion and 59-bit mixture separation hold under their stated contracts. Both published replays match their saved output byte for byte. Independent integration of the actual coset decoder reproduces eight losses in the 24-bit example and all four 59-bit endpoints. [Wrapping theorem](../../lattices/wrap.md) · [Rank criterion](../lattice/rank.md) · [Mixture separation](../lattice/range.md) · [Pinned inputs](inputs.sha256)

## Why two sizes suffice

Use period-one coordinates. On the closure of a real image space $V$, the character of frequency $n$ has uniform mean one for $n\perp V$ and zero otherwise. Translation by a point of $V$ proves the zero case. Time averaging on any positive tail of $sv$ gives the same means if $n\cdot v=0$ implies $n\perp V$. Uniform trigonometric approximation extends this equality to continuous functions. A nonnegative bump positive at any target in the closure has positive average, so every neighborhood of the target is visited.

Any frequency that fails to annihilate the image of $L\mapsto AL$ acts nontrivially on some rank-one input, since these span the source space. The resulting bilinear form vanishes on two independent uniform unit directions with probability zero. This applies also to $R\mapsto RB$. Two independent orthogonal frames give the required marginal law for each selected column pair. A countable union of null events still has probability zero despite dependence between the pairs.

With singular sizes $s,1/t$, the large terms in $AG$ and $G^{-1}B$ use $s$ and $t$ respectively. The remaining variable terms decay as $1/t$ and $1/s$. Independent choices on the two tails prove (12), including deficient images and field-specific coarse bases. The expected losses are continuous by coupling, since each translated coarse boundary has zero fine volume. An effective rational-gauge search needs a recognizable open-target hit. Computable data and an effectively open target suffice with dovetailed precision.

For inner width one there is a complete boundary. Write $H_A,H_B$ for the individual closures, and let $O$ be the phase orbit of $(gA,B/g)$ over real $g\ne0$. Then
$$
 \overline O=O\ \cup\ (H_A\times\{0\})\ \cup\ (\{0\}\times H_B).
$$
A sequence of scalars has a subsequence tending to a finite nonzero value, to zero, or to infinity in absolute value. The one-dimensional tail argument realizes each axis. With $A=B=1$ and period four, the target $(2,2)$ lies on neither axis, and its two lifts would have product divisible by four.

## The hard ceiling

In aligned rectangular fields the decoded mean belongs to the erosion. A split coordinate with more than one coset increases its variance. The resulting covariance increase has strictly positive trace against the other side's positive definite fine covariance. Equality with the biased lower bound for a positively priced task forces unsplit phases in every coordinate with ratio above one. Under the headroom hypothesis, (12) approximates the common-map biased optima. First approximating an optimum at a slightly smaller budget preserves a strict interior ceiling. Continuity of the convex value gives the infimum.

In the 24-bit example the normalized squared sizes are six and zero. The strict eigengaps pin both axes and the ridge equation fixes the priced input up to their matched sign. Every lift of the optimal phases has integral entries. The true entry $7/6$ excludes attainment of either floor, $19/36,9/16$. The explicit gauges have positive excess tending to zero. Singularity of a reduced matrix alone does not determine the rank of a lift.

A six-bit family has dense sets of inputs with each floor outcome. Two changes of cell geometry give negative directional variance changes and put the decoded mean outside the erosion. [Exact six-bit classification](six-bits.md) · [Geometry counterexamples](geometry.md)

## What rank and range each control

At a fixed price put $C_*=AB_*$ and $t=\operatorname{rank}C_*$. In the normalized factorization $MN=C_*$ the residual $N-M^+C_*$ is orthogonal to $M^+C_*$. Trace rearrangement and arithmetic-geometric mean give the $t$-term support. Any extra active weight direction or nonzero residual has positive cost. Equality requires $\operatorname{rank}A=\operatorname{rank}B_*=t$. Carry the product on a complement of $\operatorname{im}B_*\cap\ker A$ in $\operatorname{im}B_*$. Shrinking the extra weight directions by $\epsilon$ and expanding the input-only kernel directions by $1/\epsilon$ makes both unwanted costs vanish. Under rank equality both extra spaces are empty.

Attainment at both endpoints forces each input span to complement $\ker A$. An interior price also attaining its support forces the sum to have the same dimension, so the spans coincide. On the common span the original singular-value bounds apply. Each transmitted vector still needs its range check, including any unpriced input.

For a small boundary use $A=(1,0)$, $B_1=(1,0)^\top$, $B_2=(1,1)^\top$ with fine steps two, periods four and no overload. The two input spans differ. The six bits admit $G_j$ with rows $(1,0),(1,j)$ for every positive integer $j$. The two losses are $8/9+1/(3j^2),8/9$. Each separate floor is attained, since using second row $(0,j)$ reverses the losses. Attaining $8/9$ in either task forces the two centers to be the same unit vector by Cauchy–Schwarz and arithmetic-geometric mean. Attaining both would force $G^{-1}B_1=G^{-1}B_2$. Thus the hard second floor is feasible and the first infimum there is unattained.

At 59 bits the support optimizer has fixed right axes up to signs. The tightened columns require $|v_1+v_2|,|v_1-v_2|\le1$ on its first unit left axis in both models. Squaring gives $v_1v_2=0$. Only the permutation losses survive. A left inverse of $A$ and a right inverse of $B_1$ turn the center bounds into bounds on $G,G^{-1}$. The capped biased centers also form a closed bounded set. Compactness makes the deterministic gap strict at every interior second budget. Public half mixing before dithering gives $(57,57)$ or $(42,42)$ under a ceiling on the overall expectation.

## Scope and replay

These results cover a joint encoder, two supplied products, one reused weight, fixed geometry and independent public subtractive dithers. Open Problem 4 remains open across arbitrary clipping, correlated rounding, general vector codes and optimization over geometry. The review establishes no deployment speed or paid-randomness bound. Which lower bound admits a matching encoder construction for rotated cells? [Project settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

Run from the repository root.

~~~sh
shasum -a 256 -c artifacts/tc-followup/reviews/wrap-challenge/inputs.sha256
python3.11 -B artifacts/tc-followup/reviews/wrap-challenge/check.py
cd artifacts/tc-followup/reviews/wrap-challenge
shasum -a 256 -c SHA256SUMS
~~~

This is an internal Codex check. The six-bit classification and the geometry examples are additional results for independent review before manuscript use. [Saved output](check.txt)
