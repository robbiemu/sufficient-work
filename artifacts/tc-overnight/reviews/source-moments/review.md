# Independent review of the finite-message source laws

**Verdict.** I support (1)–(4) of [the note](../../shared/theory/source-moments.md) with the [pinned inputs](inputs.sha256). The supplied replay matched exactly. I checked the fixed-book theorem for independent private randomness and expected losses, and the free-book theorem for mutually independent local observations. The proofs establish the continuous claims. The [additional checks](check.py) use finite rational examples. I assume the cited background and make no priority claim.

## Fixed books

Write $O$ for a local observation, including any extra class information. Take the seeds independent of each other and jointly independent of the source including its label. Given $Z$, $(X,U)$ is independent of $(Y_t,V_t)$ for each $t$. The requests can be dependent since no loss multiplies one by the other. The finite mixture and second moments make both product energies finite. I read “reconstruction norm” in the proof as the **squared** norm. Cyclic trace gives $\operatorname{tr}(U^\top U V_tV_t^\top)$ and cross term $\operatorname{tr}(U^\top X Y_t V_t^\top)$. The order of the factors matters for the generally nonsymmetric mixed moments.

For a local menu entry use the class weight $\Pr(Z=z\mid O)/\pi_z$ inside its score. This converts an unconditional average to a conditional moment, while forcing the same entry across all classes compatible with $O$. The maximum of finitely many measurable scores has a measurable first maximizer. This gives (2) for the entire support function. Mixture weights in the probability simplex form a bounded weakly closed subset of a finite product of $L^2$ spaces. Testing on indicators enforces the simplex constraints at a weak limit, up to null sets. Each moment coordinate is a continuous linear test there by bounded class weights, finite books and square integrability. Reflexivity of the Hilbert space gives weak compactness, hence compactness of each finite-dimensional image. The minima over the request sets are continuous in $a$ by uniform continuity on compact products.

A common $a$ can support both request minimizers at once. Thus the exact feasibility test and (1) follow with attainment, even if the sublevel set of $f_2$ is nonconvex. Each request minimizer can be extreme since its problem is affine. **After** fixing these request policies, optimize the first affine loss on $K$ cut by one halfspace. An extreme minimizer exists. If this minimizer is not extreme in $K$, extend a segment containing it in its relative interior maximally along its line. If one endpoint were a strict mixture, maximal extension forces its two constituents off the line. They and the opposite endpoint give a triangle containing the minimizer in its relative interior. A nonzero in-plane direction in the kernel of the second loss's linear part contradicts extremality in the cut. This proves the two-endpoint bound.

### Why successive supports and a single split work

A proper supporting face through an extreme point exists in every positive-dimensional current affine hull. Each step reduces dimension, and equality of the integrated score forces pointwise maximization almost surely among all surviving entries. Repeating on the tied menus reaches a singleton in moment space. This parametrizes policies given the source and its integrations. It gives no numerical procedure to infer the necessary directions from samples.

For example let $X$ be zero with probability $1/2$ and otherwise uniform on $[-1,1]$, with $U\in\{0,1\}$. Maximizing $\mathbb E[UX]$ fixes $U=1$ for $X>0$ and zero for $X<0$. The maximizing segment has $\mathbb E[UX]=1/8$ and $1/4\le\mathbb E[U^2]\le3/4$. Its left endpoint is extreme. A score $a+bx$ must switch sign at zero to choose the prescribed words on the continuous part. This forces $a=0$ and leaves the atom tied. A second support minimizing $\mathbb E[U^2]$ picks the endpoint.

For fixed request rules the optimal loss pair minimizes a nonzero nonnegative price by separation from its open southwest quadrant. Axis prices are allowed. Both used weight policies minimize this price. Their conditional weighted losses must agree almost surely, since the local rule could switch on the measurable set of any strict advantage. Thus conditional differences are $a(O)v$ in a fixed one-dimensional kernel. The desired signed change is $\theta\mathbb E a$. Its magnitude fits in the integral of the corresponding positive or negative part. Ordering the real matrix observations, including any finite label, by a measurable injection makes a jump of that weighted measure correspond to at most one observation. Cutting at the desired mass therefore requires at most one split. This preserves both losses for the fixed requests, with no promise of preserving the whole moment tuple. A chosen menu entry can still mandate randomization.

## Explicit tables and the budget jump

For rational tables the sets are sums of local polytopes with rational coordinates of polynomial bit length. The rationality of the words in the revised statement matters. With $X=1$ and only $U=\sqrt2$, a rational source and menu give the singleton $(2,\sqrt2)$. Discard zero-probability observations and identical comparisons. Every open chamber selects a unique moment vector. Every vertex is strictly preferred over the finitely many other vertices by an open set of directions, so avoiding finitely many walls suffices even in lower affine dimension. The [arrangement argument](../../shared/theory/pricing.md) enumerates chambers in polynomial work for fixed $h,k$. Clipping each weight segment to a single affine constraint and splitting its budget pieces at endpoints and pairwise intersections uses polynomially many rational operations of polynomial bit length. Closed endpoint values need separate comparisons. This bound counts explicit lists and describes the optimization. Exact private sampling can have unbounded running time.

In (3) write $c=16/25$. If $0\le B<c$, feasibility requires $p\le B$. The first loss decreases weakly with $p$, hence its optimum is $\min(c,1-B)$. At $B=c$, $p=1$ first becomes feasible and gives zero, a jump from the left limit $9/25$. For every $p$ the sum of the two best losses is at least $c$. A common seed can mix $(0,c)$ and $(c,0)$, giving first loss $7/50$ at $B=1/2$ versus $1/2$ privately and $c$ with a fixed weight choice. In general one must impose menu validity conditional on the common seed and average the budget over that seed. Conditioning gives the compact convex hull of private pairs, with each efficient pair on a supporting line and hence between at most two private pairs. This argument uses fixed books throughout.

## Optimizing the books

Under mutual independence, conditioning on all indices leaves a product of the individual posteriors. The two conditional product means are products of local means with the same weight mean. The squared-error projection identity lower-bounds even arbitrary postprocessing of all messages. Summing the captured energy over occupied cells gives $\operatorname{tr}(A B')$. Zero-probability cells are harmless because the trace of their positive-semidefinite summand is bounded by $R^2p$ plus the source tail second moment. Taking $R$ large and then $p$ small gives continuity at zero. Compactness and simultaneous request maximization at a common $A$ prove (4).

The menus must be independent of the decoder's numerical words. Freezing optimal posterior-mean books then applying (1) preserves feasibility and optimality. Updating the means can only help. For algebraic finite inputs the zero-mass cases and positive-denominator branches give polynomial equalities and inequalities with signed first moments. Quantifier elimination gives a decision procedure. The fixed-book complexity bound need not transfer.

**Boundary.** Let $S,T$ be independent fair signs and set $X=S$, $Y_1=T$, $Y_2=ST$. Each pair is independent. Give the first two encoders zero bits and the last one bit. The last index alone can give $XY_1$ exactly. Returning zero for $XY_2$ meets $B=1$. Using separate posterior means would predict first loss one. Mutual independence in (4) rules this out.

## Scope and reproduction

Against the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md), this gives a sharp one-draw converse and construction with one stored weight message. Fixed menus can encode clipping, coupled coordinates and prescribed finite quotient representatives. The optimized-book result identifies the captured energy for independent sources. The note leaves open general lattice and transform design, unrestricted coordination, instancewise overload guarantees and a general nuclear-norm law. I used the [prior sign review](../binary-source/review.md) for the covariance comparison. I did not audit the separate rank note.

The supplied checker compares 48 class-mixture losses, 54 budgets in (3) and 432 captured energies. Its single-coordinate neighbor check includes a global minimizer automatically. The [independent checker](check.py) instead computes every negative-slope lower edge of each fixed-request polygon on new two-class data. On each of 52 edges it checks that intervals between policies differing at one observation cover the whole edge, including a face with eight tied policies. It compares direct and moment losses for 128 local policy combinations. Across 27 codes for independent sources it checks both posterior products in 125 occupied triple-message cells, then checks the signs above. See [expected output](check.txt).

Run from the repository root using Python 3.11.15 and the standard library. Both diffs should be silent.

```sh
set -e -o pipefail
r=artifacts/tc-overnight/reviews/source-moments
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/check_source_moments.py" | diff -u "$t/check_source_moments.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```
