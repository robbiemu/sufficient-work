# Review of the full coset sender

Equations (17) through (19) give the exact minimum under every second-loss ceiling for the stated fixed decoder. The proof covers private randomization and joint decisions within either side. An eight-bit example gives a strict gap for global weighted pricing. The five-bit comparison and ninefold dyadic corollary also hold. This internal Codex review used checkout 8e0069e and the pinned working files. [Reviewed theorem](../../lattices/menus.md) · [Pricing gap](budget-gap.md) · [Input revisions](inputs.sha256) · [Replay](check.py) · [Output](check.txt)

## Why conditional pricing suffices

Fix an instance. Expanding the squared Frobenius norm sums one squared inner product per row and column. Independence of the two streams factors its mean term through $U=\mathbb EW$ and $Y_i=\mathbb EV_i$, and its quadratic term through $T=\mathbb E(W^\top W)$ and $H_i=\mathbb E(V_iV_i^\top)$. Both Gram matrices sum *single-field* second moments. Dependencies among distinct rows, columns or tasks within a stream therefore leave (18) valid.

Each decoded field equals $z-u$ for some fine-lattice point $z$. The translated fine cells tile space up to null boundaries, so its marginal density is bounded by $1/\operatorname{vol}V_f$ even when its selection uses the entire local stream. A unit projection has density at most $K=(2R)^{k-1}/\omega$. Integrating $2t(1-2Kt)_+$ gives the lower bound $1/(12K^2)$ on its uncentered second moment. The radius bound gives the upper bound $R^2$. These two bounds give positive definite pricing metrics even with a single coset, zero products or deficient factor rank.

With the two input policies fixed, a weighted sum of the losses separates over weight rows with linear coefficients from $AL_\lambda$ and quadratic coefficient $P_\lambda$. Their bounds in (17) follow by summing column moments and using $\|Y_i\|_F\le R\sqrt{n_i}$. For each dither the pointwise minimum dominates every randomized local decision. Distinct candidates on a translation piece have distinct fine-lattice offsets. A positive definite metric makes their tie equation a genuine hyperplane. Finite menus and bounded cells give almost-sure uniqueness and continuity of the response moments as the arguments vary.

At price zero the new second loss meets the old second ceiling. If price one meets it, that response minimizes the first loss with these inputs. Otherwise the intermediate value theorem supplies a price meeting the old ceiling exactly. At a positive price the weighted inequality gives the claimed first-loss improvement. If only price zero works, the old weight attained its minimum second loss. Its nonnegative row gaps then vanish almost surely, and uniqueness gives the same weight decisions. This argument uses continuity of the conditional responses and allows arbitrary shapes for the global loss region.

Keep this weight and choose each input column by its own best response. This reduces each loss weakly under the same budget. The two replacements give an achievable point dominating the original policy. Conversely every pair in (17) defines an admissible policy, including pairs outside the conditional pricing path. The continuous image of the compact domain therefore gives both the second floor and a minimizer under each feasible ceiling. Slack ceilings can have $D_2<B$. Mixing the two eight-bit witnesses across streams changes the feasible region. [Explicit lower bound](budget-gap.md)

## Field costs and scope

There are $(3k^2+k)/2$ outer scalar parameters. The weight metric and linear map determine $U,T$ offline for the known factors and tables. The input sender then uses $T$ and $U^\top A$ on its columns. A field of index $N$ transmits $\lceil\log_2 N\rceil$ bits, including zero bits at $N=1$. Enumerating its words uses $N$ coarse reductions and $O(Nk^2)$ comparison arithmetic after the linear maps. Decoding uses one reduction per field and $mk(n_1+n_2)$ multiply-adds for the two products.

For algebraic data, bounded coarse and fine cells leave finitely many translates. On each dither piece the winning regions are cut out by affine inequalities in the dither. On each parameter sign stratum the vertices are rational functions of the arguments by determinants. A subdivision by face flags then integrates degree at most two with rational operations and signed determinant tests. Lower-dimensional pieces have zero dither mass. Composing the two moment maps preserves semialgebraicity, so a real-algebraic feasibility and sample procedure can recover an optimizer. Its setup includes cell construction, moment integration and constrained search. Table storage, lattice reductions, arithmetic precision and exact public randomness have separate costs.

The contract fixes the geometry and bit widths before the instance and gives both senders the factors. The finite-rate OP4 criterion also includes other code geometries, clipping and coupling rules, transform constraints and their side information. The examples below distinguish several of these contracts. [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

## A sharp three-bit tradeoff

Use one scalar row and two scalar input columns. Give each field fine step one and coarse step two. Take $A=1$ and targets $c_1=1/4,c_2=1/8$. Every decoded coordinate has density at most one in $[-1,1]$, so its mean lies in $[-1/2,1/2]$. The same tail integral about its mean gives variance at least $s=1/12$. Nearest-word selection at any such mean attains a uniform interval of length one around it.

For weight mean $w$ and input mean $v$, each loss is therefore at least $(wv-c_i)^2+s(w^2+v^2)+s^2$, with equality attainable simultaneously. Put $t=w^2+s$. Completing the square gives $v=c_i w/t$, which fits because $|v|\le c_i/(2\sqrt s)<1/2$. The best losses at that weight are $g_i(t)=s(t+c_i^2/t)$ on $1/12\le t\le1/3$.

The second floor is $1/48$, with first loss $5/96$. For $1/48\le B\le5/192$ take $t=6B+\sqrt{36B^2-1/64}$. This is the largest feasible $t$ on the decreasing branch of $g_1$, and the optimum is $g_1(t)$. Above this range the best first loss is $1/24$. Every best-response pair at that first floor has $D_2=5/192$. Deliberately taking zero for the second column mean gives a feasible pair $(1/24,7/192)$ with the same first loss. Equation (19) returns the minimum under either ceiling. At $B=85/4032$ the outer choice $P=1,L=1/4$ gives weight mean $1/4$ and column means $3/7,3/14$. Direct integration of the decoded menus gives first loss $193/4032$. [Exact replay](check.py)

## Five-bit comparison

The coarse weight bisectors partition its translated rectangle into an unsplit polygon and one wrapped triangle. The triangle has probability $1/32$, centroid $(1/3,11/12)$ in the fine error and shift $(1,2)$. Expanding its correction to the uncentered second moment gives $(h^\top(S-P)h,g^\top(S-P)g)=(-1/192,63/32)$. The orthogonal input generators weight the latter term by $1/1024$. The inputs fit their eroded rectangles for $|t|\le29/320$. The weight erosion consists of zero since each opposing pair of sloping facets touches the fine rectangle.

The example's first-coordinate noise about the supplied center is $3/32$. Thus the wrapped loss equals $\operatorname{tr}(PQ)-323/1179648+3t^2/32$. It falls below the no-wrap constant exactly when $t^2<323/110592$ in the input range. The supplied $t=1/64,1/32$ give $8875/12288,284027/393216$. At $t=1/16$ the same input encoder still has headroom and the inequality reverses. These are attained comparisons for the five-bit encoder. [Five-bit construction](../lattice-boundary/five-bits.md)

## Ninefold dyadic corollary

For the six-bit invertible gauge, strict variance increase on split intervals and completion of the square force the optimal means to be $(x,0)$ up to a common sign on the two factors. Whole-period lifts then require $1/3=4x(a+c)+16ac+32bd$. Here $a+c\ne0$, so $x=h/q$ is rational in lowest terms and multiplication by $3q$ gives $12\mid q$. Conversely $\gcd(h,8q)=1$ for such a denominator. Taking $b=1,c=0$ reduces the construction to $ha+8qd=q/12$. The row perpendicular to the lifted column completes an invertible gauge since their prescribed product is positive. [Unscaled classification](../wrap-challenge/six-bits.md)

Scaling both input columns and all their steps by nine scales each decoded input by nine under coupled rescaling of its dither. The target becomes $C'=3+9x^2$ and the hard second ceiling becomes $144+24C'$. Fractions $h/(3\cdot2^m)$ with $\gcd(h,6)=1$ and $m\ge2$ give a dense mesh of attaining dyadic targets. Dyadic $x$ gives a dense mesh of missed dyadic targets. The continuous map from $x$ to the target and ceiling carries both to dense subsets of the displayed budget graph.

Nine is the least positive integer rescaling admitting a dyadic attaining target. In $C=(3h^2+q^2)/(3q^2)$ the numerator has exactly one factor of three, so the reduced denominator has $2v_3(q)\ge2$ factors of three. Every integer scale that clears them is divisible by nine. The mesh above supplies examples at every multiple of nine. Each realizing gauge has first entry $\pm x+4a$, whose denominator retains a factor of three. Thus dyadic source data and ceiling can require a genuinely nondyadic gauge. At $C'=49/16$ the gauge $\operatorname{diag}(49/12,1)$ gives losses $435/8,435/2$. At $C'=57/16$, $x=1/4$ misses its hard ceiling. [Scaled corollary](../lattice-boundary/review.md)

## Reproduction

The run used Python 3.11.15 and NumPy 2.3.5 with one BLAS thread. The new exact checks use fractions. Their final subprocess checks the complete earlier replay against its saved bytes and exit status. From the repository root run the following commands. The cache export supplies NumPy on the review host and can be omitted when the interpreter already has that version.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
shasum -a 256 -c artifacts/tc-followup/reviews/full-menu/inputs.sha256
shasum -a 256 -c artifacts/tc-followup/reviews/lattice-boundary/inputs.sha256
(cd artifacts/tc-followup/reviews/lattice-boundary && shasum -a 256 -c SHA256SUMS)
python3.11 -B artifacts/tc-followup/reviews/full-menu/check.py
(cd artifacts/tc-followup/reviews/full-menu && shasum -a 256 -c SHA256SUMS)
~~~
