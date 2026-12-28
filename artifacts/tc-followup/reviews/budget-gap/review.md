# Exact losses at every ceiling for the eight-bit sender

At the cited ceiling $B=20848/729$, the minimum first loss is

$$
 D_1^*(B)=B-16t=21.98900446328\ldots,\qquad
 t=\frac{\sqrt{3574}-54}{14}.
$$

The best global weighted-sum lower bound is exactly $15772/729$. Its shortfall is $56t^2/27=0.35388786520\ldots$, exceeding the previously certified $10505/186624$. A deterministic choice given the four dithers attains the minimum. The proof allows each sender private randomness and arbitrary use of the dithers on its own side. [Reviewed gap](../full-menu/budget-gap.md) · [Full sender contract](../../lattices/menus.md) · [Exact replay](check.py)

## The four charged fields

Take $A=I_2$, with targets $c_+=(4,4)^\top$ and $c_-=(4,-4)^\top$, one input column per task. Each weight row and input column has fine steps $(h,h)$ and coarse steps $(4h,h)$, where $h=2/3$. Four cosets cost two bits in each of four fields. Each field uses its independent uniform fine-cell dither. Write $s=h^2/12=1/27$. All expectations condition on the fixed instance.

In a decoded field $(X,Z)$, $Z$ is the negative inactive-coordinate dither, uniform on $[-h/2,h/2]$. The active residue $R$ modulo $h$ is uniform on $[0,h)$ independently of $Z$. Its menu is $R+jh$ for $j=-2,-1,0,1$ up to boundary ties. The smallest and largest words have means $-1$ and $1$. For each $Z$, selection gives an active density at most $1/h$, since each of the four possible output intervals has just one translated copy of the uniform residue. This remains true when a selection consults other fields on its side.

Put $m=\mathbb E X$, $r=\mathbb E[XZ]$ and $M=\mathbb E[X\mid Z]$. The density bound implies $\operatorname{Var}(X\mid Z)\ge s$. Indeed any interval of radius $y$ about $M$ has conditional mass at most $2y/h$, and integrating the resulting two-sided tail proves the variance bound. From $r=\mathbb E[(M-m)Z]$ and $\mathbb E Z^2=s$ we obtain

$$
 |m|\le1,\qquad \mathbb E X^2\ge m^2+s+r^2/s.
$$

For an independent input field $(Y,J)$ put $n=\mathbb E Y$ and $q=\mathbb E[YJ]$. The squared inner product has expectation

$$
 \mathbb E(XY+ZJ)^2=\mathbb E X^2\,\mathbb E Y^2+2rq+s^2.
$$

After subtracting $(m^2+s)(n^2+s)+s^2$, the remainder is at least

$$
 (r+q)^2+\frac{n^2r^2+m^2q^2}{s}+\frac{r^2q^2}{s^2}\ge0.
$$

The mean inner product is $mn$. These two statements use independence across senders. They permit strong correlations inside a field. For example choosing active conditional centers $Z$ and $-J$ gives $m=n=0,\ r=-q=s$. The squared terms still cost an extra $s^2$.

For any $|m|\le1$, the interval $[m-h/2,m+h/2]$ fits in the coarse cell. Selecting its one word of each residue gives a uniform active coordinate independent of $Z$, with mean $m$ and variance $s$. The construction attains the bound for every row-column pair simultaneously. Summing these entry losses uses only individual field moments, even when different columns or rows on the same side coordinate their decisions.

## One real parameter gives the entire frontier

Let $a,b\in[-1,1]$ be the active weight means and put $R_0=a^2+b^2$, $t=ab$. For the task with sign $\epsilon=\pm1$, set $p=(a+\epsilon b)^2=R_0+2\epsilon t$, $K=R_0+2s$. Choose the input mean with the sign of $a+\epsilon b$. Its best magnitude $z$ and resulting loss are

$$
 z=\min(1,4\sqrt p/K),\qquad
 32+sR_0+4s^2+Kz^2-8\sqrt p\,z .
$$

At fixed $t$, both losses strictly decrease as $R_0$ rises to $1+t^2$. To see this, the unsaturated expression has derivative $s+z^2-16/K<0$, including the right derivative at $p=0$, since $K\le2+2s$ and $z\le1$. On the saturated branch the derivative is $s+1-4/\sqrt p<0$, since $\sqrt p\le2$. Both formulas agree where $4\sqrt p=K$. The weights $(1,t)$ reach the upper endpoint because $1+t^2-R_0=(1-a^2)(1-b^2)$. Thus both tasks admit the same improvement from every interior weight pair.

Write $c=25+3s+4s^2=18310/729$, $k=1+s$ and $\theta=\sqrt{7-2s}-2$. The first loss at $(1,t)$ is

$$
 f(t)=
 \begin{cases}
 32+s(1+t^2)+4s^2-\dfrac{16(1+t)^2}{1+t^2+2s},& -1\le t<-\theta,\\[5pt]
 c+kt^2-8t,&-\theta\le t\le1.
 \end{cases}
$$

The second loss is $f(-t)$. To check strict monotonicity, the derivative of the first loss is $2t(s+z^2)-8z$ with $z=\min(1,4(1+t)/(1+t^2+2s))$. It is negative for $t\le0$, including $t=-1$ where it equals $-2s$. For $t\ge0$ one has $z=1$ and the derivative is at most $2(1+s)-8<0$. Consequently every point $(f(t),f(-t))$ belongs to the lower frontier.

| Active weight means | First loss | Second loss |
| --- | --- | --- |
| $(1,-1)$ | $H=32+58/729$ | $L=18+112/729$ |
| $(1,0)$ | $c$ | $c$ |
| $(1,1)$ | $L$ | $H$ |

A ceiling below $L$ is infeasible. For $B\ge H$ the value is $L$. For every $L\le B\le H$ the value is $f(t)$ at the unique $t\in[-1,1]$ satisfying $f(-t)=B$. The following formulas specify this parameter even at the hard lower endpoint and the clipping transition.

* For $L\le B\le f(-\theta)$, use $t=(\sqrt{16+k(B-c)}-4)/k$.
* For $f(-\theta)\le B\le H$, take the unique root in $[\theta,1]$ of

  $$
  (32+s(1+t^2)+4s^2-B)(1+t^2+2s)-16(1-t)^2=0.
  $$

The row means $(1,t)$ and the two input means $z_\epsilon=\min(1,4(1+\epsilon t)/(1+t^2+2s))$ directly specify four attaining local encoders.

## How much global pricing loses

The three table rows all have total loss $2c=H+L$. In fact $f(t)+f(-t)\ge2c$, with equality exactly at $t=-1,0,1$. By symmetry take $0\le t\le1$ and put $K=1+t^2+2s$. If $t\le\theta$, the excess above $2c$ is $2kt^2$. For $t\ge\theta$, optimizing the unsaturated column subtracts the square $[K-4(1-t)]^2/K$ from that excess. Here

$$
 0\le K-4(1-t)\le Kt,\qquad K\le2k<4.
$$

The subtraction is at most $Kt^2$, with $K<2k$ for $t<1$. At $t=1$ the expressions agree exactly.

The equal price therefore certifies $D_1\ge2c-B$. Conversely every weighted lower bound also holds on the segment joining the two extreme table rows. On $L\le B\le H$ that segment gives first loss $2c-B$. Hence this lower bound is the exact global dual throughout the interval. A switch shared by both senders and independent of the dithers can realize each point on the segment by coordinating the two encoders. The exact deterministic curve touches the segment at the three table rows. At all other ceilings strictly between $L$ and $H$ it lies above the segment. This calculation concerns a price on both senders jointly. Equation (19) in the general theorem uses a constrained search after pricing one sender at fixed inputs. [General all-budget theorem](../../lattices/menus.md)

At the midpoint ceiling from the last two table rows, both optimal column means saturate at $1$. The equation $f(-t)=20848/729$ reduces to $14t^2+108t-47=0$, with the root in $(0,1/2)$. Thus $f(t)=B-16t$. A fair common switch between those rows would give first loss $15772/729$ at that ceiling. The earlier split at $7/16$ gives $5553/256$ or $7345/256$ on the indicated tasks and correctly excludes the midpoint. As a rational example, $t=1/2$ gives the deterministic pair $(15583/729,21415/729)$ and a global-price shortfall of $14/27$.

## Five bits and the integer scale of nine

For the five-bit comparison the sole wrapped region of the uniform fine weight error $(x,y)$ satisfies $3/4\le y\le1,\ 2-2y\le x\le1/2$. Its mass is $1/32$ and its centroid is $(1/3,11/12)$. Vertical integration gives changes of $-1/192$ and $63/32$ in the projected second moments along $(-2,5)$ and $(5,2)$. Scaling the second input generator by $1/32$ weights its contribution by $1/1024$. The loss difference from the no-wrap constant is $-323/1179648+3t^2/32$. Equality occurs at $t^2=323/110592$, inside the range $|t|\le29/320$ that fits the input cells. The original $1/64,1/32$ each beat the constant, while $1/16$ exceeds it. This is a comparison of the displayed encoders at their charged rate. [Five-bit construction](../lattice-boundary/five-bits.md)

For the six-bit gauge example, the equality phases require $1/3=4x(a+c)+16ac+32bd$ for integers $a,b,c,d$. The case $a+c=0$ has an integral right-hand side. Otherwise $x=h/q$ is rational in lowest terms, and multiplication by $3q$ gives $12\mid q$. For such a denominator take $b=1,c=0$ and solve $ha+8qd=q/12$, possible because $\gcd(h,8q)=1$. The target $C=(3h^2+q^2)/(3q^2)$ has exactly $2v_3(q)\ge2$ factors of three in its reduced denominator, since its displayed numerator is divisible by three exactly once. Every positive integer scale producing a dyadic attaining target must be divisible by nine. Taking $x=1/12$ gives $9C=49/16$, with scaled losses $435/8,435/2$ at gauge $\operatorname{diag}(49/12,1)$. Scale nine is therefore minimal, and every positive multiple of nine works. This scaling multiplies the input vectors and all their input steps. [Six-bit equality criterion](../wrap-challenge/six-bits.md) · [Scaled example](../lattice-boundary/review.md)

## Scope and reproduction

The eight-bit result gives matching converses and attaining encoders for all ceilings under a fixed full-coset rectangular decoder with independent sender streams and a shared decoded weight. It identifies the exact effect of adding a common switch to this example. GaugeFloors also asks for laws over other quantizer geometries, clipping and coupling rules, and transform constraints. Whether an analogous covariance bound reduces the optimum for a nonrectangular field is a direct follow-up. The five-bit projected-moment calculation illustrates how cell orientation enters that question. [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

This internal Codex review supports the pinned midpoint obstruction. The all-ceiling characterization and exact global-price gap are new deductions in this note and await an independent check. The Python 3.11 replay uses the standard library. It checks the cited manifests, replays the four arithmetic checks in the earlier file, integrates the new encoders from their menu words, and verifies the rational bounds shown in the saved output. The earlier file's separate nested calibration subprocess lies outside this replay. From the repository root run the following commands. [Input hashes](inputs.sha256) · [Checker](check.py) · [Saved output](check.txt) · [Artifact hashes](SHA256SUMS)

~~~sh
python3.11 -B artifacts/tc-followup/reviews/budget-gap/check.py
shasum -a 256 -c artifacts/tc-followup/reviews/budget-gap/inputs.sha256
(cd artifacts/tc-followup/reviews/budget-gap && shasum -a 256 -c SHA256SUMS)
~~~
