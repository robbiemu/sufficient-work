# The 980-bit independence gap at the second floor

**Supported.** This internal Codex review checks [the bound](../../axes/dependence-gap/README.md)
at [manifest](../../axes/dependence-gap/SHA256SUMS) SHA-256
`0e5fa97192be28c1cbd404c53618fcfb7af7f07999e508e6e3f22855b51ccbf3`.
At $D_2=495/256$ both three-wise and full independence cost at least
$1/8192$ above the pairwise optimum $10875/4096$. The independent
construction costs less than $.008130$ extra. The exact price remains open.

## What the floor fixes

Use the [original pair](../../axes/dependence/README.md#the-980-bit-case)
and [conditional model](../../../tc-overnight/shared/theory/nuclear-axes.md#model).
The shared weight is drawn once. All $14(15+20)$ fields cost two bits
each, including constants. The orthogonal axes are free and the common
inner gauge is invertible. Fix them before adjacent ternary rounding.

Integer outputs satisfy $\mathbb E Z^2\ge|\mathbb E Z|$. At the second
floor each nonzero target entry must saturate a nuclear dual contraction.
Its row and column have Euclidean norm at most one, forcing a matching.
The distinct singular values fix the top and second private axes up to
signs and permutations. Each second bottom entry vanishes almost surely.
The remaining first blocks are $aR,bWDR$ with $a=1/2,b=1/128$.
Since $DD^\top=5I-\mathbf1\mathbf1^\top$, every $WDR$ column has absolute
sum at most five. Expanding $WD=(WDR)R^\top$ gives $A+B+C\le D_1-P$
in the proof's notation. The [simplex bound](../../axes/simplex-price.md)
gives $B\ge0$. If $D_1-P<b/64$, the absolute column excesses $u$ of
$R$ sum to less than $.001$. Each maximum $M\ge1/(1+u)$ is unique and
the maxima occupy distinct rows. The remaining absolute sum is at most
$2u$, hence $1-M\le4u^2$. Matching by a first private signed permutation
costs at most $1.008\sum u<4A$ when $A>0$ and zero otherwise.

## Checking the geometry

Write $\delta=B/b<1/64$. A row of length at most $4/5$ gives a unit
normal with corresponding component $q\ge3/5$. Reflecting it to the
negative coordinate axis deletes the row. The other coordinates grow
in absolute sum by at most $2\sqrt{(1-q)/(1+q)}$ times the deleted
magnitude. The [four-row inequality](../../axes/two-product-obstruction.md)
would then give $\delta\ge1/20$.

For the five longer rows use $d=2/\sqrt5$ and nearest signed projected
coordinate lines. With $r_i=l_i\sin\theta_i$ and $L=\sum r_i$, the
incident cost is $\sqrt{20}l_i\cos\theta_i$. The other four coordinates
have centered length $r_i$, hence cost at least $\sqrt{12}r_i$ by sorted
jumps. As $\cos\theta_i\ge\sqrt5/4$, this gives
$\delta\ge L-Q$ with $Q=(5/2)\sum(l_i-d)^2\le121/800$.
For the sums $m_j$ of squared lengths assigned to each line, the line
projectors have off-diagonal inner product $1/16$. Replacing the actual
directions costs at most $\sqrt2\sum l_i r_i$ in Frobenius norm, so
$\|m-d^2\mathbf1\|_2^2\le(32/15)L^2$. A missing line forces $L^2\ge3/10$,
impossible. Match one row per line. Now $\sum|l_i^2-d^2|\le4L$, giving
$Q\le(110/169)L$ and $L\le3\delta$.

The off-edge sum $H$ is at least $\sqrt{12}L$. Even using $l_i+d>3/2$
and $\sqrt{20}<9/2$ gives
$$
 H-\delta=Q+\sqrt{20}\sum_i\frac{r_i^2}{l_i(1+\cos\theta_i)}
 \le(64/27+45/8)L^2=(1727/216)L^2\le8\delta H.
$$
Thus $H\le8\delta/7$ and $L\le\delta/3$. The row distances from inclusion
sum to at most $(4/1.69+\sqrt2)L\le4L$. Each edge has length $\sqrt2$,
and every $WD$ column has absolute sum below four. This yields the two
errors $2B+16bA$ per bottom entry and $F\le C+8B/7+16bA$ on the
off-edge second moments. Joint rank 14 fills the weight image. Every
bottom weight $x$ therefore lies in $\operatorname{im}W$, giving
$|\sum x_i|\le4L\|x\|_2\le\|x\|_\infty/5$ and
$|x_i|\le5\max_{u\ne i}|x_u|$.

## Why the row argument survives rounding

At one entry let $s=\mathbb E Z^2$. Covariance with a single letter
sees only its own summand by three-wise independence. Centered letters
are bounded by one, so with magnitudes $z,t$ of two partner means,
$$
 s\ge\mathbb E|Z|\ge\max\{tz(1-z),zt(1-t)\}.
$$
On the second bottom block $s=0$. Thus a channel with second private
row $v\ne0$ has integral bottom weight and integral $x_i v_j$.
When $x_i\ne0$ another component is a unit. Choosing $f$ to miss that
component and $g$ to miss $i$ charges twice the sum of two distinct
off-edge moments for the distances of $x_i y_f,x_i y_g$ to integers.

At most four channels have $v=0$ by the rank of the second input.
Choose $i$ avoiding their four selected maxima of distance to integers.
In each such channel $f$ can miss both that maximizer and a vertex
achieving $w=\max_{u\ne i}|x_u|$. For $w<1/2$ the multiplier
$\min(5w,1)/(w(1-w))$ peaks at $25/4$ for $w=1/5$, with $x_i=0$
when $w=0$. Otherwise rounding $y_f$ first costs at most four times
the moment at the $w$ vertex. Rounding $x_i$ next costs at most four
times the moment at the distance maximizer since $|[y_f]|\le2|y_f|$.
Coincident maxima still cost at most eight times that one moment.
The $g$ term costs at most six times its own moment. The edges differ,
giving $8F$ together.

The private row space equals the target row space at this width.
Subtracting the top rows gives $yR^\top-v\operatorname{diag}(8/j)$
in the row space of $D$, annihilating every signed triangle. Replacing
$yR^\top$ by $y$ costs at most $4A$ per channel. At vertex 5, edge 15,
third vertices 2 and 3 give denominators 7 and 9. Either choice allows
the common grid $63^{-1}\mathbb Z$.
Allowing vertex 4 as well would give denominator 315, with
$|b-2/315|=59/40320<b$. Only the $v=0$ channels may need this extra choice
and their second-row correction vanishes. The other four vertices
use denominators 3 or 15. Thus $\pm b$ lies at distance $b$ from each
required grid. Summing all 14 bounds gives
$$
 b\le56A+52F+2B+16bA\le(501/8)A+(430/7)B+52C< b.
$$
The contradiction is uniform over the gauges. Conditional mixtures at
the second floor use floor-achieving modes almost surely.

## Attainment checks and scope

The [pairwise law](../../axes/two-wise/README.md) uses $p=\sqrt b$.
Each private indicator succeeds with probability $p$ conditional on
either one of its gates, ensuring independence across edges sharing
one gate. Both gates and that indicator succeed together with probability
$p^2$ versus $p^3$ under triple independence. Exact last-row cancellation
and the single-product endpoint laws give $P$. For the independent upper
bound the four normalized rows have Gram sum $I-\mathbf1\mathbf1^\top/5$.
The partial identity copies the active target rows, attaining their integer
bound. Both rank-14 factorizations are reachable because the weight columns
are bases of the oriented joint image and the private coordinates are unique.

The [plan](../../plans/dependence-gap.md) also asks about widths 15 through
19. At width 15 five exceptional channels could exhaust the vertices and
the private row space can grow. The numerical bound here covers width 14
at the exact ceiling. It gives no price for larger widths, clipped grids
or the vector and lattice quantizers in
[OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay

The two upstream transcripts matched under Python 3.11.15.
The [separate controls](check.py) enclose the construction cost from
the ten differences per row, check signed cycles and all 20 ordinary
and 80 exceptional exclusion cases, and sample 830 scalar inequalities
with exact fractions. [Inputs](inputs.sha256) · [Output](check.txt)

Run from the checkout root.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/two-wise" "$x/axes/dependence-gap" "$x/reviews/dependence-gap"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
