# A bounded-dimensional exact budget solver for joint rank three

This is an algebraic algorithm for all inputs of joint rank at most three in the [shared, in-range, product-unbiased ternary model](../../tc-overnight/shared/theory/nuclear-axes.md#model). It includes nonflat, noncommuting spectra. It gives a test, a matching lower bound, and attaining rotations for any budget. Its worst-case constants are large. The [isoclinic law](isoclinic.md) is a different, explicit formula without a dimension bound in its class.

## Reduce the input once

For $C_i=AB_i$ with $\|C_i\|_{\rm op}\le1$, let $S=\operatorname{im}[C_1\ C_2]$ have dimension $r\le3$ and let $q_i=\operatorname{rank}C_i$. Choose a single orthonormal basis of $S$ and independent orthonormal bases of the two row spaces. Keep just the coordinate matrices $Z_i$ of size $r\times q_i$ in these bases. Equivalently use any thin factors $Z_i Z_i^\top=H_i|_S$ of the two output Grams in a common basis. Two such factors differ by a private orthogonal rotation. The data thus depend only on the two Grams up to simultaneous orthogonal conjugation on the joint image.

For $M\in\mathbb R^{r\times q}$ of full column rank define
$$
 h(M)=\min_{R\in O(q)}\|MR\|_{1,e},\qquad h(\varnothing)=0 .
$$
Set $F_i(U)=h(UZ_i)-\|Z_i\|_F^2$. For a budget $b$ on the second task the answer is infeasible below $\|Z_2\|_*-\|Z_2\|_F^2$. At or above that floor it is
$$
 \min\{ F_1(U): U\in O(r),\ F_2(U)\le b\}. \tag{1}
$$

Here the equality with the original, much larger, search is essential. Integer decoding and the product means lower-bound each distortion by its entrywise cost minus squared norm. Apply [coordinate elimination](compression.md) simultaneously to all oriented columns of both products. This preserves all inner products and can only lower entrywise cost. Apply the same argument to the transposes separately. Each row space still has dimension $q_i\le3$. This leaves the small matrices in (1). Conversely, extend any chosen bases to put the rest of the shared weight image on subsequent axes and complete the private bases orthogonally. The partial-identity inner lift described in the original model attains both reduced entrywise bounds. The domain is compact and $h$ is continuous. The separate floor is attained by taking the second singular bases.

## A finite private solver

For a fixed common basis, the step $h(M)$ requires no search over a three-dimensional rotation grid. Omit identically zero rows. With a single column just sum absolute values. With two columns it suffices to put each nonzero row on a coordinate axis in turn and take the minimum. More generally, **at least $q-1$ different columns of a minimizer contain a zero in a nonzero row**. Otherwise vary two zero-free columns by a plane rotation. For sufficiently small rotations the signs are unchanged and the varying part of the cost is $a\cos t+b\sin t$ with $a>0$. The value at zero strictly exceeds the mean at opposite small rotations, contradicting minimality. This also proves the two-column rule.

For $q=3$, permute columns so two indicated zeros lie in columns one and two. Enumerate their ordered rows $a,b$, viewed as nonzero three-vectors. They may coincide. The first unit axis $u$ runs over the circle $a^\perp$. Unless $u$ is parallel to $b$, the next two axes, up to immaterial signs, are
$$
 v=(b\times u)/\|b\times u\|,\qquad w=u\times v .
$$
At a parallel choice use the two-column rule on the remaining plane after projecting all rows onto it, ignoring zero projections. Even a zero remaining objective causes no difficulty.

To specify a finite root calculation, fix orthonormal $e,f$ in $a^\perp$ and write
$$
 d=1+t^2,\quad z=(1-t^2)e+2tf,\quad u=z/d,\quad
 Q=\|b\times z\|^2 .
$$
Include the missing point $u=-e$ separately. For an original row $m$ the three coordinate numerators are
$$
 m^\top z,\qquad m^\top(b\times z),\qquad
 m^\top(d^2b-z(b^\top z)),
$$
with denominators $d,\sqrt Q,d\sqrt Q$, respectively. Split the real line at every real root of nonzero numerators and of $Q$ and evaluate the split points by the original rule. On each open interval with $Q>0$ the signed sum of the absolute terms has the form
$$
 (A+B/\sqrt Q)/d,\qquad
 \deg A\le2,\quad\deg B\le4,\quad\deg Q\le4 .
$$
The derivative vanishes exactly when
$$
 a_0 Q^{3/2}+b_0=0,\qquad
 a_0=2(dA'-d'A),\quad b_0=2Q(dB'-d'B)-dB Q'.
$$
Use roots of $a_0^2Q^3-b_0^2$ in the interval and keep only true stationary points (or include all as feasible candidates). The degree is at most 18. If the polynomial vanishes identically, split again at isolated zeros of $a_0,b_0$ and test them. On each resulting interval the derivative is either identically zero or never zero, by continuity and the fixed signs. Include one interior sample for each constant piece. When one of these functions vanishes identically so does the other. Every global private minimum is covered, including a minimum that occurs at an axis where the two chosen rows are parallel. This gives univariate private evaluation with an absolute degree bound for algebraic input data.

A useful guard against an oversimplified implementation is that two zero constraints need not put a row on a coordinate axis. The algorithm keeps the entire indicated circle and tests coincidences separately. It does not assume a triangular factor minimizes the entrywise cost.

## Certifying the remaining search at every budget

Here is a finite exact method for the remaining common rotation. It also deals with nonunique private optima, budget ties, and isolated feasible orientations.

1. Introduce entries of $U,R_1,R_2$ with orthogonality equations. Introduce entrywise absolute-value variables $z_{iab}\ge0$ with $z_{iab}^2=(UZ_iR_i)_{ab}^2$. Require both distortion upper bounds $x,b$ using the respective sums of $z_{iab}$ minus the squared norms. Call the existential formula $\mathcal F(x,b)$. Empty matrices require no variables.
2. Eliminate quantifiers in $\mathcal F(x,b)\land\neg\exists y\, (y<x\land\mathcal F(y,b))$. For exact algebraic coefficients this gives the graph of the answer as a quantifier-free real sign formula. Its empty fibers are precisely the infeasible budgets. A cylindrical decomposition in budget-first order describes the graph by sections over open intervals and separate point fibers. Compactness guarantees an actual minimum at each feasible budget. The negated part of the formula proves the matching lower bound against every original policy by the reduction above.
3. At a specified algebraic budget isolate the section value and sample a feasible cell for the rotation variables at that value. Extend the axes and compute the inner lift. Taking the maximum absolute private kernel entry before rescaling, or one if larger, supplies a finite common multiplier. If a smaller claimed value is in question, emptiness of its feasible fiber refutes it. These are exact sign and real-root operations. A local minimum on a sampled grid is insufficient.

For rational input, a basis of each required space can be chosen by Gram–Schmidt on at most three independent columns or rows, using rational vectors orthogonalized before normalization. The reduced coefficients therefore involve only a fixed number of square roots of rationals of polynomial bit length. The real-algebraic part has at most 27 rotation entries and 18 absolute values per copy of the feasibility test, bounded degree and a bounded number of constraints, independent of the original ambient widths. Standard fixed-dimensional quantifier elimination and sampling therefore have polynomial bit complexity here. See [Basu, *Algorithms in Real Algebraic Geometry*, §§2.1–2.3](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf). This is a complexity statement for the reduced graph and its feasibility witnesses. The extended bases and lift may be specified as straight-line real operations, including separate square roots for normalizing complement vectors. Computing the input products, basis completion, inverse and actually applying the transforms remain charged.

For instance, let $A=I_3$, $B_1=\operatorname{diag}(1,1/2,1/4)$ and $B_2=(3/5,4/5,0)^\top$. At the first floor the simple positive spectrum forces the common output eigenbasis up to signs and permutations. The least second loss there is $3/5+4/5-1=2/5$. Each separate floor is feasible on its own. A second budget of $399/1000$ forces the first loss strictly above its floor, by compactness and the axis necessity. One can replace the zero coordinate by a nonzero rational coordinate and renormalize to couple all three axes. This algorithm neither proves that the efficient boundary is a single arc nor gives a fast implementation of the outer elimination.

The universal dimension reduction fails at rank four for arbitrary lists of columns. Its failure for ten products in [the counterexample](compression.md#consequences-for-shared-ternary-products) does not settle the two-product, free-private-rotation case. That is a separate question.
