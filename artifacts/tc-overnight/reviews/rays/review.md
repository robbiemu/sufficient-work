# Independent review of the two-vector angular law

**Verdict.** The pointwise budget optimum, its common-cost expectation bound and both angular design results hold in the exact-weight model of [the ray note](../../shared/theory/vector-rays.md). I verified the revised distinctions between a candidate pair and the encoder's actual choices, and between an upper bound and a prescribed second angle. The revision also fixes the cost functions across competing designs. The earlier [Gram](../vector/review.md) and [circle](../circles/review.md) wording concerns are resolved.

This is partial evidence for GaugeFloors, question `8d2dccc7-231e-44d5-8065-3aa7d1186a84` under the [full Open Problem 4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). A vector's nuclear norm gives its length. Relative angles and the shared decoder can force positive loss even when both lengths fit. Output amplitude caps model one kind of overload. The analysis charges separate fields for one common index and two private indices, plus two signs when necessary. Instance-dependent orthogonal axes and any adjustable amplitudes are free. General finite-rate matrix quantization, correlated rounding, nested lattices and performance on inference workloads remain outside the result.

## Proof and boundary checks

**Pointwise budgets.** Holding the common index fixed, private signs replace inner products by absolute values. The metric $U^\top U$ makes each private minimization exactly a minimization of output error. Any proposed pair can be replaced at the same axes without increasing either loss, since the two menus form a product. Every returned pair is also a candidate. Thus optimizing over candidates gives an attained global optimum. An individual losing candidate need never be returned.

Here is a direct feasibility test. For given distortion bounds let $u,v$ be the least admissible squared cosines, after checking the radial floors. Write $d=\cos\delta$ and $t=u+v-1-d^2$. The two angular allowances cover $\delta$ precisely when

$$
 \sqrt{uv}\le d+\sqrt{(1-u)(1-v)}
 \quad\Longleftrightarrow\quad
 t\le0\ \text{or}\ t^2\le4d^2(1-u)(1-v).
$$

Necessity follows by two triangle inequalities on lines. For sufficiency split $\delta$ between the allowances. Rotate the two decoder lines toward or away from one another by the split angles until their separation is $\alpha$. Representatives with target inner product now exist, so the resulting isometry on the span extends to an orthogonal. This includes either separation zero or $\pi/2$, using a spare direction in the coincident case. It gives the stated optimum by spending as much of the second allowance as needed, up to $\delta$.

At target length $a$ the perpendicular squared residual is $a^2\sin^2 x$, and the parallel squared residual is the squared distance of $a\cos x$ to the allowed radius interval. This recovers the inversion at $B=a^2-R^2$ when $0<R<a$. Unbounded radii can be truncated at $a$ without changing the best losses. Zero target, zero word and zero cap contribute constants after radius optimization. The candidate minimization thus takes place on a compact domain with inclusive constraints. For the example with target angle cosine $3/5$, a second angle with cosine $12/13$ leaves first cosine $56/65$. The unit-radius losses are $(18/65,2/13)$ and the optimized free-radius losses are $(1089/4225,25/169)$.

**Ties.** With common costs the same candidate pair of closest separation witnesses every feasible budget by adjusting the split. If both costs strictly increase, a strictly improving replacement would violate the minimal mismatch by decreasing the sum of the angles. Ties can still matter. In eighth-turns take the signed unit books with even and odd indices respectively, and collinear targets. Choose the next counterclockwise word at each tie. At second budget zero the second direction must align. The possible ordered line indices modulo four are $(0,3),(2,1)$. At budget $2-\sqrt2$ first loss zero is attainable and forces $(0,1),(2,3)$. Thus the literal returned pairs can be disjoint. This does not change the attainable losses.

**Expected budgets.** With a common per-task cost, use the smallest mismatch across the menu. The function $F$ bounds the first squared sine from below at realized second squared sine $y$. It is sharp with second squared sine **at most** $y$. If both separations vanish, the two squared sines must coincide. At exact $y=16/25$ the first must then equal $16/25$ even though $F(y)=0$. The revised wording resolves this distinction.

Before the zero plateau, $F$ is affine minus a nonnegative multiple of the concave function $\sqrt{y(1-y)}$. At an interior join its derivative is zero. The endpoint cases give the constant zero and $1-y$. In squared-sine coordinates each loss is convex nondecreasing, with equal one-sided slopes $a^2$ at a cap transition. Jensen applied to the second loss and to the first loss composed with $F$ proves the expectation bound. Constant costs can be handled separately. With differing radii, the relevant frontier is the lower boundary of the convex hull under the budget inequality. The candidate curves form a compact union, and replacements by nearest words preserve the optimal expected value. For collinear unit targets, two modes with aligned radius pairs $(1,2)$ and $(2,1)$ give losses $(0,1),(1,0)$. At second budget $1/2$ randomization improves first loss from one to $1/2$.

**Ordinary factor distance.** In the metric example, let $(x,y)$ be a signed unit target. Euclidean factor distance permits the first word precisely on $200x+40y\le191$ with favorable ties. The boundary points are

$$
 (x,y)=\frac{(955\pm s,191\mp5s)}{1040},\qquad s=\sqrt{5119}.
$$

The best unconstrained directions $e_1$ and $(5,4)/\sqrt{41}$ each lie outside their respective arcs. Maximizing the corresponding dot products over those arcs gives the plus endpoint for the first word and the minus endpoint for the second. Their best output losses are

$$
 \frac{385-3s}{2080}<\frac{1060-12s}{2080}.
$$

The first exceeds $1/16$, the product-metric optimum. Equal targets can both use the plus endpoint when ties favor the first word. If ties always select the second word, the first value is an infimum approached from inside the first arc. At exactly that second budget the unfavorable rule is infeasible. The strict gap holds in both cases.

## Angular design

At common fixed costs the best curve is monotone in the distance to the nearest available separation. Taking the covering radius therefore gives the worst curve. For separate books the interval-length lower bound with $Mmn$ centers is $\pi/(4Mmn)$. The proposed placements give consecutive half-integer multiples of $\pi/(2Mmn)$ without projective folding. This uses the freedom to prescribe directions in each mode.

For identical books zero is forced. With $p=\binom m2$ further centers, equality in the length bound requires each pair distance to be distinct and to visit every multiple $1,\ldots,p$ of $\pi/(2p+1)$. Each third line sees the unique closest pair at distances differing by exactly one step. With adjacent representatives chosen acute, the total path length to the farther endpoint is below $\pi/2$. The endpoint signs therefore agree with the shortest spherical distance. Equality forces collinearity of the two tangents at the middle line, placing the third line in the same plane. For $m=2$ the plane is immediate. In that plane the odd modulus makes each distance correspond to two opposite residues, proving the equality characterization in both directions.

The prime-power existence assertion can also be checked by elementary projective incidence. The multiplicative quotient $\mathbb F_{q^3}^\times/\mathbb F_q^\times$ is cyclic of size $q^2+q+1$. Take the $q+1$ projective points of a two-dimensional $\mathbb F_q$-subspace $H$. A nonidentity quotient element represented by $w$ cannot preserve $H$, since $w$ has degree three and $h,wh,w^2h$ form a basis for every nonzero $h$. Thus $H\cap wH$ is one-dimensional. Each nonidentity quotient element occurs as a ratio exactly once among ordered pairs of these points. This checks the mathematical implication using standard finite-field facts. I did not check the external citation.

The setup count follows by applying each dense weight to both lists and taking cross inner products after normalization. Sorting incurs additional comparisons. The orientation allowance matters even for one line in each book. With both targets $e_2$ and both decoded words $e_1$, a free common rotation gives zero and identity axes force two units of loss per task. A natural next question is how a finite menu of common rotations changes the minimax law.

## Earlier review clarifications

* The [Gram revision](../../shared/theory/shared_vector_grams.md) correctly promises a rectangular lift at the same $L,K_t$ with losses no larger than the square witness. Both Procrustes minima depend only on row Grams. For square factors $e_1e_1^\top,e_1e_2^\top$ the loss is two while the one-column factors give only zero or four. Independent selection from the common dictionary is now explicit. For the identity target, forcing both columns to use the same coordinate axis costs at least one by rank and attains one, while independent choices attain zero. The fixed-width complexity restriction and span equations for cones are also present.
* The [circle revision](../../shared/theory/charged-circles.md) specifies label capacities, allowing duplicated zero outputs, and distinguishes public bases from per-instance side information. With $K\ge1$ the reduced width $h_0=\max(K/M,1/q)\le h$ gives $\lfloor Mh_0\rfloor=K$ and $\lceil1/h_0\rceil=q$ by monotonicity and the two defining lower bounds. Thus the radius and lookup may use rational turns. Rational caps or finite rational grids give algebraic chosen radii. Arbitrary compact menus and public bases still require a specification.

## Reproduction

I used local sources only, OpenAI Codex in the GPT-6 family and Python 3.11.15. The precise model variant and client version were unavailable. Run from `artifacts/tc-overnight/reviews/rays` under Bash or Zsh.

```sh
set -e -o pipefail
for name in check_rays replay_shared_vector check_circles
do
  python3.11 -B "../../shared/theory/$name.py" | diff -u "../../shared/theory/$name.txt" -
done
python3.11 -B verify.py | diff -u verify.txt -
```

The three supplied replays and the independent replay matched byte for byte. The independent check uses exact standard-library arithmetic and no randomness. It checks 1,620 sharp splits, tightening each budget in turn by $2^{-40}$, 3,087 common-axis samples and 3,087 mixtures, 343 separate-book designs and 10,849 circle-width replacements. It enumerates every subset of the predicted equal-book grid containing zero for $m=2,\ldots,6$, finding respectively $2,6,16,10,60$ sharp subsets. The continuous and off-grid claims rely on the proofs.

The current and archived sources are in `../../shared/theory/` and `../initial/shared/theory/`, respectively.

| File | SHA-256 |
| --- | --- |
| `vector-rays.md` | `614cc676e244a126e7f3a705c49f4df4fdbbb808d66e407914e93437ce504027` |
| `vector-rays-revision.md.txt` | `ef5b142dd2da1fa6d2740fa71d9930e91fd84796b24a542e9118bc848e9dc4f6` |
| `vector-rays.md.txt` | `a895b6dfc49b6a39eba57a78f3b512acd56ed32dc2a65604a0116d8cda3134fc` |
| `check_rays.py` | `2bfc88c3cd86774923c07e5e1c70e17d7b0a66fc7aab817c937ad98eb99b44a5` |
| `check_rays.txt` | `a9fde4c2830d2be9ff7849996faeb16c1991bf323889045bce5a8d835bb73f2a` |
| `shared_vector_grams.md` | `fe11f09f4191ba27b62003538357a147ba9b45292105c9602115bb856f4f0e00` |
| `shared_vector_grams.md.txt` | `f3f533a3a07c3c552f9b1547711d37bbee6dedd16170f1a5b6a6f4f83f095b2f` |
| `replay_shared_vector.py` | `93e8269766bc1850a5759b6a0855faa713c97e8f62b3c77825eb9e2bd5a6f529` |
| `replay_shared_vector.txt` | `d540de5ba659a3d33bf25a3721a4c27416a01b2cf7a34e09742413b725b88b78` |
| `charged-circles.md` | `39ae9b14126340210c6256dc2dac539306b151d76b9e839df41ec76216e60bf8` |
| `charged-circles.md.txt` | `140fef7774db146845d5c799b9601a6b788840ebba20203e20d86d4e62cd4946` |
| `check_circles.py` | `0434711f1370f7353083e8e3b896d47912fff0ecf91c9f4d8ac9c3d8b2a46988` |
| `check_circles.txt` | `5daa2aa9da890d2d49f115abb65337f5256792a4bd4c03e5a36abcf59ba0ea17` |
| [verify.py](verify.py) | `5489379800bc127fa077f2af139fcd073977940bd4d428cb9b23a1e8cd2c2021` |
| [verify.txt](verify.txt) | `b13c3f8bd09b29e3cf0a76a27df0665d3724004319776271bcb26cbf357cbfde` |
