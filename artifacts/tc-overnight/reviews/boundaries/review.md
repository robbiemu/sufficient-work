# A second audit of tie and radius boundaries

**Verdict.** I support the [planar priority example](../nearest/review.md#a-tie-sensitive-regression), the [two-row W4A8 example](../shear/review.md#a-w4a8-example-with-a-missing-pareto-point) and the [pruning obstruction](../shear/review.md#budgets-and-failed-coverage) under the specified rules. The first concerns attainment with a continuous decoder parameter. The other two concern the availability of discrete masks under a shared encoder constraint. Both supplied review transcripts reproduced exactly. The [inputs](inputs.sha256) identify the evidence over base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`.

## Planar books at second budget one

Use the [nearest-factor contract](../../shared/theory/nearest-rounding.md) with positive signs, $A=I$, targets $2e_1,e_2$, and free orthogonal $L$. Form four competitors to $U=\operatorname{diag}(1,120)$ by adding $\pm(1/10,0)$ or $\pm(0,9/10)$ to its first row. Their private books have singletons $e_1,e_2$, so each competitor decodes task two to length at least 120. At $U$ the first book contains $e_1$ and its shifts by $\pm(0,1/12)$ and $\pm(1/12,1/12)$. The second book contains only zero, giving loss exactly one. Every first neighbor at $U$ decodes to length at least ten and costs at least 64. Thus only the first center $e_1$ can matter near $13/5$.

Let $x$ be the first row of $X$ and $y$ the first preimage. Comparing distances with the four shifts of each center gives
$$
19/20\le x_1<21/20,\quad |x_2|\le9/20,\quad |y_2|\le1/24,\quad
|y_1+y_2-1|\le1/12.
$$
The upper bound on $x_1$ is strict because the positive horizontal competitor precedes $U$. The private center has first priority. Since $7/8\le y_1\le9/8$, the largest possible value on the closed cells is
$$
x\cdot y\le (21/20)(9/8)+(9/20)(1/24)=6/5.
$$
Equality forces $x^*=(21/20,-9/20)$ and $y^*=(9/8,-1/24)$. In particular $D_1=5-2x\cdot y>13/5$ under priority. At equality three weights tie, including the higher-priority competitor.

**Attainability check.** Set $r=1/2+t$ for $0\le t\le1/32$ and take $L$ to have columns $(c,s),(-s,c)$ with $c=(1-r^2)/(1+r^2)$ and $s=2r/(1+r^2)$. Hold $y=y^*$ and $x_2=x^*_2$. Solve $x_1=(2c-x_2y_2)/y_1$ and use second row $(0,2s/y_2)$ in $X$. The first target coordinate $2c$ decreases from $6/5$ to $1470/1313$, so $x_1$ decreases from $21/20$ to $77087/78780>19/20$. Hence $X$ is invertible, $G=L^\top X$ is legal, and $G^{-1}(2e_1)=y$. The second private singleton accepts $G^{-1}e_2$ regardless of its value. With favorable ties $t=0$ achieves $(13/5,1)$. For positive $t$ the stated priority accepts $U$ and the excess first loss is
$$
D_1-13/5=8(4r^2-1)/(5(1+r^2))\longrightarrow0.
$$
Thus the infimum is unchanged and its attainment depends on priority.

As a further check, all approach witnesses can use strict comparisons. For $t>0$ take $y=(1-t)y^*+te_1$ and $x_2=(1-t)x^*_2$, solving again for $x_1$. At $x_1=19/20$ the dot product is at most $87/80<1470/1313$. At $x_1=21/20$ it is $6/5-(27t-3t^2)/160$, above $2c$ since $6/5-2c=16t(1+t)/(5(1+r^2))>8t/5$. The solved $x$ and $y$ are interior.

The fixed fields use $3+3+0=6$ index bits. Real $L$ is uncharged decoder information. A finite axis menu gives finitely many loss pairs, so every feasible budget then has a minimum. This example illustrates the endpoint tests in the [cell calculation](../../shared/theory/nearest-cells.md).

## W4A8 with one choice per row

Apply the [scale rules](../../shared/solver.md) to the original rows $(8,1,1,-1)$ and $(16,4,4,-4)$ and freeze both reconstructions before [shearing](../../shared/theory/shear.md). For row $i=1,2$ the binary16 step at $8i/7$ is $i/1024$. The nearest scale is $585i/512$, differing by $i/3584$. The other scale is $i$. Both yield codes $(7,i,i,-i)$. The columns $(127,0,1,1)$ and $(0,127,2,2)$ are exact at scale one. All source integers fit BF16. The last two terms cancel in every product. The decoder receives 64 weight bits once and 96 activation bits, or 160 total. No shear or recipe index travels with those fields.

Put $p=(x,y)^\top$ and $F=p(1,-1)$ in the upper-right block of $Z$. Its squared Frobenius norm is $2p^\top p$. Both $Z^2$ and $ZB$ vanish, so the exact inputs survive the inverse. Half the squared distance to recipe zero minus half the squared distance to recipe one at $A(I+Z)$ gives
$$
u=Tp-d,\qquad
T=\begin{pmatrix}-73/32&-73/256\\-73/4&-73/16\end{pmatrix},
\qquad d=\frac1{131072}\binom{61539}{198195}.
$$
The first row controls the low bit. A bit is one exactly for positive margin. The determinant is $5329/1024$. At the common bisector,
$$
p_* = (-10773/32768,4029/4096)^\top,\qquad
T^\top h=2p_*,\qquad h=(139701/18688,-268629/299008)^\top .
$$
Mask 1 requires $u_1>0$ and $u_2\le0$, so
$$
2\|p\|^2=2\|p_*\|^2+2h^\top u+2\|p-p_*\|^2>R_*^2=1154959353/536870912.
$$
At $p_*$ both ties issue zero. Interpolation from $p_*$ toward a strict mask 1 witness reaches mask 1 at every larger cap.

The [independent replay](check.py) projects the origin onto each comparison line as well as their intersection. For masks 2 and 3 the feet $d_iT_i^\top/\|T_i\|^2$ on rows $i=2$ and $i=1$ respectively already give the required strict sign on the other row. On row $i$ equality gives zero, while moving slightly beyond the foot gives one. This verifies the open thresholds below. Loss units are $127^2/512^2$.

| Mask | Strict witness $p$ | Allowed squared radius $R^2$ | Losses $(D_1,D_2)$ |
|---|---|---|---|
| 0 | $(0,0)$ | $\ge0$ | $(5,90593)$ |
| 2 | $(-1/8,0)$ | $>7371225/570425344$ | $(1048577,5329)$ |
| 3 | $(-1/4,0)$ | $>710649/8519680$ | $(1310720,0)$ |
| 1 | $(-3/8,5/4)$ | $>1154959353/536870912$ | $(262148,85264)$ |

The corresponding shears $Z$ have squared Frobenius norms $0,1/32,1/8,109/32$ in table order. At second budget 85264 the best first loss is 1048577 at $R=1$ and $R=R_*$, then 262148 at $R=2$. The support functional $85264D_1+1048572D_2$ takes its minimum 94993709516 exactly on masks 0 and 2. Mixing those with probabilities $15/16,1/16$ reaches $(262163/4,85264)$, giving the optimal mean at all three radii. This mixture dominates mask 1 in expectation, so removing only mask 1 leaves the entire expected budget curve unchanged.

The draw is one complete encoding shared across both products, with its own allowed shear. The second loss exceeds the budget with probability $15/16$, exactly when mask 0 is drawn. Four fair bits suffice to draw. If storing offline instructions using the solver's convention, two two-bit masks and the fraction $1/16$ cost $4+12=16$ bits separately. These conclusions require frozen words and the specified family of shears.

## Why pruning a prefix can fail

In the [public-book example](../shear/review.md#budgets-and-failed-coverage) both rows $(1,0)$ become $(1,z)$ and both inputs remain $e_1$. The two ordered books are $((1,-1),(2,0))$ and $((3,0),(1,2))$. Subtracting squared distances in book order gives $2z$ and $4z$. For $|z|\le1$, ties to zero leave just masks 0 and 3. Each task has row costs $(0,1)$ and $(4,0)$, hence totals $4,5,0,1$ in mask order. Dropping the locally dominated second option in row one removes the only attainable mask meeting budget one. This holds with both original comparisons enforced. The public weight choices need two index bits with fixed singleton inputs. This obstruction concerns coupled choices. The solver's Cartesian product assumption excludes it.

These regressions give specific boundaries for [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The general criterion remains open. No measurements, deployment claims or model data enter this audit. A follow-up question is how to certify a single budget under coupled comparisons without listing every reachable mask.

## Replay

Run from the project root with Python 3.11 and assertions enabled. The [transcript](check.txt) used Python 3.11.15 and the standard library.

~~~sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for name in nearest shear boundaries
do
  r=artifacts/tc-overnight/reviews/$name
  (cd "$r" && shasum -a 256 -c SHA256SUMS)
  shasum -a 256 -c "$r/inputs.sha256"
  python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
done
~~~
