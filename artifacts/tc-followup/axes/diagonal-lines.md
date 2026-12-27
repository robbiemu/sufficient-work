# Exact averaged prices at 45 degrees

Two single-column products have lengths $0<d_i\le1$ and make an acute line angle $\theta=\pi/4$. Write them as $d_1 u,d_2 v$ with $u^\top v=1/\sqrt2$, absorbing a sign into the private input and restoring it afterwards. Use [averaged means](averaged.md#contract), so the scalar means remain correct given the mode and only the restored product means may use cancellation across modes.

Here is an exact price independent of ambient output dimension. Write $r=\operatorname{rank}A$. The lower bounds apply at every inner width, and the constructions work for $k\ge r+6$. Charge $2k(m+2)$ bits plus three mode bits. A table of at most seven real transforms may be designed for the specified pair **and budget**. Its description, sampling and application are separate from the scalar payload.

## One small convex problem for all lengths

Take the convex hull of the following four-coordinate records $(a,b,h_1,h_2)$. The first two numbers give mean projections on $u,v$. The last two give second moments.

| First two coordinates | Last two coordinates |
| --- | --- |
| $(0,0)$ | $(0,0)$ |
| $(1,0),(0,1)$ | $(1,0),(0,1)$ respectively |
| $(\sqrt2,0),(0,\sqrt2)$ | $(2,0),(0,2)$ respectively |
| $(\sqrt2,1),(1,\sqrt2)$ | $(2,1),(1,2)$ respectively |
| $(\cos x,\cos(\theta-x)),\quad 0\le x\le\theta$ | $(1,1)$ |

At second budget $B$ below $N_2=d_2-d_2^2$ no policy works. Otherwise minimize $h_1-d_1^2$ subject to $a\ge d_1$, $b\ge d_2$ and $h_2\le B+d_2^2$. The minimum equals the optimal first loss. All entries are fixed except one circular arc in two dimensions. Its convex hull is the ellipse disk $a^2+b^2-\sqrt2 ab\le1/2$ cut by $a+b\ge 1+1/\sqrt2$. A mass $z$ on that row scales the disk and chord by $z$, giving one second-order cone constraint and linear inequalities. Closed boundaries matter.

**Why no integer outputs improve the price.** Fix positive second-moment weights $s,t$. Enforce the two lower bounds on projections using multipliers $p,q\ge0$. Let $H(p,q)$ be the largest value of

$$
  p a+q b-s h_1-t h_2
$$

on the table. The minimum weighted second moment is the supremum of $pd_1+qd_2-H(p,q)$. For instance, the table allows both projections strictly above one by mixing its two long paired records. Supporting the resulting convex cost at $(d_1,d_2)$ gives such nonnegative multipliers. It suffices to consider
$p\le(1+\sqrt2)s,\ q\le(1+\sqrt2)t$. To see this, cap both variables there. Each capped coordinate at its ceiling pays equally well at lengths one and $\sqrt2$. The other coordinate at or below its ceiling prefers zero or one among all possible integer-vector lengths, with ties allowed. A record with length $\sqrt2$ in the capped coordinate and the other's preferred length attains the sum of the two individual maxima. When both caps bind, $(\sqrt2,1)$ works. Undoing any reductions therefore increases $H$ by at least the total reduction, while $d_i\le1$.

Now the same maximum bounds every integer pair in common axes, at those capped multipliers. The restored vectors have lengths among $0,1,\sqrt2$ and larger square roots of integers. For lengths $\ell\ge\sqrt2$, $p\ell-s\ell^2$ decreases. A long vector and any partner thus give at most the best corresponding long record. A zero vector is covered by the one-task records. For two unit vectors the axes force them to be parallel or orthogonal. In the parallel case the directional expression is at most $\|p u+q v\|$. In the orthogonal case it is at most the nuclear norm of $[pu\ qv]$. Both equal
$\sqrt{p^2+q^2+\sqrt2 pq}$, which is the maximum of $p\cos x+q\cos(\theta-x)$ on the arc. This proves the lower bound for all positive weights. Separation from the compact feasible cost set plus the positive quadrant gives the budgeted bound as well. A separator with a zero weight can be approximated by positive weights. Feasibility at $N_2$ follows from the record $(\sqrt2,1)$.

**Restoring vectors, not just their projections.** Each fixed record is attainable as an integer pair in some common frame with each nonzero output along its desired direction. When one length is $\sqrt2$ use the sum of two perpendicular unit axes making angles $\pi/4$ with that target. For an arc record, measure angles in the oriented target plane from $u$ toward $v$. Mix the following two choices equally.

1. Use the same unit axis of angle $x$ for both.
2. Use the perpendicular pair of angles $-x$ and $\pi/2-x$, respectively.

Their means are exactly $\cos x\,u$ and $\cos(\theta-x)v$. Every specified nonzero integer entry has the sign of the corresponding real product entry when that entry is nonzero. If the mixture has excess projection, erase each task's output independently with the probability needed to reach its target **before** the scalar draw, including the erasure choice in the mode. This can only lower its second moment. Retain at most seven modes by eliminating affine dependencies in the two planar outputs and the two second moments. This preserves means and both costs after erasure. It suffices to realize each remaining mode.

**Four columns per active row suffice.** Send the target plane to two coordinate axes and complete the basis inside the image of $A$ first. For each of those two active rows allocate four weight columns equal to half its unit vector. Round each pair to a uniform one-hot choice. For a given target entry $T$, the desired integer $z$ is in $\{-1,0,1\}$ and $zT\ge0$.

* If $z=0$, in each pair put $\operatorname{sign}(T)$ only at the unselected position with probability $|T|$, and zero otherwise. The product is zero. The product of means from the two pairs sums to $T$.
* Otherwise, in the first pair always put $z$ at the selected position, and also at the other position with probability $(2|T|-1)_+$. In the second pair put $-z$ only at the unselected position with probability $(1-2|T|)_+$. Use zero elsewhere. The integer sum is always $z$. The product of means is $z[1+(2|T|-1)_+-(1-2|T|)_+]/2=T$.

Take the input centers to be the means so constructed. Each individual coefficient uses only its two adjacent levels. The two tasks share all weight choices. On the other $r-2$ image rows use an identity weight and zero inputs. Pad unused coordinates with zero. The constructed weight has the same image as $LA$. The two constructed input columns are independent since their true products are independent. The map sending them to the two original inputs intertwines the weights, and extends to an invertible inner gauge by matching kernel bases and lifts of the remaining image directions. This uses exactly $r+6$ active inner coordinates. The lower bound proves the erasure step cannot strictly improve the claimed optimum on the first task.

## A closed curve with a real intermediate price

Put $p=d_1+d_2-1$. If $p\le0$, mix the singles with any remaining mass at zero. Both individual minima result. If
$$
 0<p,\qquad \sqrt2\,p\le\min(d_1,d_2),
$$
the entire efficient boundary is
$$
  (D_1-N_1,D_2-N_2)=
  \frac{p}{c+e-1}(1-c,1-e),\qquad
  c=\cos x,\quad e=\cos(\pi/4-x),\quad 0\le x\le\pi/4.
  \tag{31}
$$
At $B=N_2$ take $x=\pi/4$, at or above $N_2+(\sqrt2-1)p$ take $x=0$, and in between solve the strictly decreasing second coordinate for $x$. The first coordinate increases strictly. For example its derivative has sign $e\sin x-(1-c)\sin(\pi/4-x)>0$ in the interior by $\sin x/(1-c)=\cot(x/2)>1$.

For attainment use arc mass $z=p/(c+e-1)$ and single masses $d_1-zc,d_2-ze$. They sum to one and are nonnegative since $c+e-1\ge1/\sqrt2$. For the matching support at an interior $x$ take
$$
 P=\sin(\pi/4-x),\quad Q=\sin x,\quad h=\sin(\pi/4),\quad
 s=h-Q,\quad t=h-P,\quad g=P+Q-h .
$$
All three of $s,t,g$ are positive. Also $P=s+g,\ Q=t+g$. From $h^2=P^2+Q^2+\sqrt2 PQ$,
$$
 (2-\sqrt2)st=\sqrt2 g(s+t)+(1+\sqrt2)g^2.
$$
Hence $g\le(\sqrt2-1)\min(s,t)$. In the table the two singles and this arc point attain $Pa+Qb-sh_1-th_2=g$. The arc maximum uses $Pc+Qe=h$. Each long single has value at most zero and each long pair at most $g$, using the last bound on $g$. Therefore $s(D_1-N_1)+t(D_2-N_2)\ge gp$ and (31) is sharp. Taking neighboring interior budgets proves the lower bound at the second floor by continuity. At the other end use the individual first floor.

**Example.** For $d_1=d_2=3/5$, both individual floors are $6/25$. At the second floor the first excess is $(\sqrt2-1)/5$. At equal excess each pays $(1-\cos(\pi/8))/(5(2\cos(\pi/8)-1))$. In the [conditional model](../../tc-overnight/shared/theory/nuclear-axes.md#randomization-of-axes-changes-the-answer) the excesses instead sum to at least $3(\sqrt2-1)/5$. The averaged frontier has genuine curvature. Any one fixed finite table gives a polyhedral feasible region since conditional outcome probabilities, mode masses and all constraints are linear for fixed centers and axes. Thus a single finite table cannot attain this whole continuous curve. The three-bit statement allows redesign at the requested budget. For lengths one the arc-only formula fails its mass condition. The full table still works and gives first distortion $\sqrt2-1$ at zero second distortion, since task two must then be the specified vector in every outcome.
