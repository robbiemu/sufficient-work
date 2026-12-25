# Independent review of the angle criterion

**Verdict.** I support equation (1) in the [revised proof](../../t/theory/edit-angles.md) and the sufficiency of the [two simple screens](../../t/direction_transfer.py). I checked the proof as a separate OpenAI Codex agent on base `40977a9`. [Input hashes](inputs.sha256) identify the reviewed files, including the proof revision `5839ef26`. The revision addresses the rounding and threshold wording I flagged in `6b233a5c`.

This settles the fixed-Gram mathematical part of the [angle question](../../plans/edit-angles.md) under its assumptions. The edit vectors range independently over closed Euclidean balls, each row uses one vector across both updates, the center is fixed and the dimension is at least two. Extra constraints from the original gradients or score banks could rule out a witness. The result alone establishes neither the cutoff savings required by [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) nor the full ranking guarantee in [T1c](../../../../investigation/7176d152-6714-4b3a-91ec-f008325c9add.md). I did not audit data, numerical kernels, path enumeration, the interval implementation or timing.

## Why the reduction holds

* Each group of edits can produce its entire summed ball by splitting proportionally and restoring row signs. A zero radius gives the singleton zero. If either total radius reaches its anchor length, that update can vanish regardless of the other one. Strict inequalities put the outputs in open hemispheres about the anchors. Setting edits to zero forces $\alpha\le\theta$.
* At a maximizing angle strictly between zero and $\pi$, the two angle gradients lie in the output plane. Each is nonzero and perpendicular to its own output. They are independent because the outputs are noncollinear. Every used row thus has a nonzero gradient. The first derivative along each feasible segment forces its vector to maximize that linear form, placing it in the plane. This also places both anchors there. At $\pi$, projection onto an anchor plane preserves opposition and the two positive anchor dot products. A zero maximum already certifies every edit. In finite dimension the maximum exists by compactness.
* For a trial split the two normal projections of the outputs are $\|x\|\sin(s-\xi)$ and $\|y\|\sin(w-\zeta)$. Each difference is in $(-\pi,\pi)$, so the signs are exact. For either pair of displacements, actual or obtained from projections by arcsine, shrink the edits slightly if the sum strictly exceeds $d$. Continuity preserves strictness and each positive-width coordinate then exceeds its lower endpoint. Interpolating from $(-U,-V)$ to this pair hits sum $d$ strictly before reaching it. A zero-width coordinate stays fixed. Orthogonal changes of the normals with the same Gram preserve the attainable projection pairs. Reversing orientation requires $\theta+\alpha\ge\theta-\alpha$. Along a path from zero edits any forward opening past $\pi$ already crossed the forbidden range.
* At a maximum over $K$, the arcsine sum has gradient $(1/\sqrt{A^2-l^2},1/\sqrt{B^2-h^2})$. Both entries are positive and finite. The feasible segment derivative gives a supporting normal without a concavity assumption. Each ellipse therefore uses the direction $u n_1\pm v n_2$. Its norm is nonzero since $0<\rho<1$. Positive weights select the stated axis endpoints too. At a zero weight the continuous limit is attainable even if the supporting face is nonunique. Differentiation gives $f_\sigma'=-(1-\rho^2)v/h_\sigma^3$ and $g_\sigma'=(1-\rho^2)u/h_\sigma^3$. Oddness and monotonicity justify the signed sum check before the cosine comparison.

The dimension assumption matters. In one dimension take $a=b=1$, $P=7/10$, $Q=C=D=0$. Every update remains positive, yet (1) would reject at $\rho=4/5$ since $7/10>3/5$.

## A test that needs an interior weight

Take $a=(1,0)$, $b=(B,0)$, $B=11/4$, with one common ball of radius $r<1$ and target $4/5$. For an edit of length $s$ and first component $p$, the tangent of the angle is
$$
\frac{(B-1)\sqrt{s^2-p^2}}{B+s^2+(1+B)p}.
$$
The denominator is at least $(1-s)(B-s)>0$. For $s>0$ differentiation gives the unique maximum at $p=-(1+B)s^2/(B+s^2)$. The largest angle has sine $(B-1)s/(B-s^2)$, increasing up to $s=r$. Thus $r=3/4$ gives equality, attained by $(-135,-84)/212$. At $t=1/5$ the two normalized support coordinates are $12/\sqrt{265}$ and $-3/\sqrt{265}$. Clipping the second to zero would reject even the safe radius $7/10$. At $r=19/25$, the tests at $0,1/2,1$ all pass. The test at $1/5$ fails and scaling the displayed edit by $76/75$ gives an actual violation.

## Simple screens and rounding

The [input allowances](../../plans/direction-transfer.md) are conditional. In `separate`, the positive cosine guard keeps the two tangent angles together below $\pi/2$. Adding the initial upper angle stays below $\pi$, and the outward products bound the cosine from below. With unit coincident anchors and only one radius $3/5$, the true minimum is $4/5$. The square-root floor loses that equality.

For `shared` let $E_\pm=\sum_i |p_i\pm t q_i|R_i$. The implementation charges $E_++3E_-$ against a lower bound on $\|a+tb\|-3\|a-tb\|$. Strict slack or $E_->0$ at equality ensures a positive lower bound for $\|x+ty\|$. Squaring then gives the stated dot-product inequality. The guard excludes two zero outputs at common radius one for identical unit anchors. With squared lengths and dot all $2^{-60}$ and the default allowance, the rounded $c=1023/2^{30}$ is weak, yet the shared margin at $t=1$ is $1854/2^{40}$. Direct certification remains valid.

## Replay

[The script](check.py) uses exact rational fixtures, then runs just the pinned scalar definitions and row accounting against synthetic inputs. Signs $1,0,-1$ mean above, equal to and below target. The finite checks supplement the argument. [Saved output](check.txt) was produced with Python 3.11.15 and its standard library. Run from the project root.

```sh
D=artifacts/tc-overnight/reviews/edit-proof
(cd "$D" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$D/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$D/check.py" | diff -u "$D/check.txt" -
```
