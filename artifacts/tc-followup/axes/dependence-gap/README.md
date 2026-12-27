# A numerical lower bound on the cost of independence

Take the [original 980-bit pair](../dependence/README.md#the-980-bit-case), with $b=1/128$ and **exact** second budget $N_2=495/256$. For either mutual independence of every triple or full independence, the first infimum $P_{\rm ind}$ satisfies
$$
 \boxed{\quad \frac1{8192}\ \le\ P_{\rm ind}-\frac{10875}{4096}
        \ \le\ \frac1{128}\left(\sum_{j=1}^4\frac{j(9-j)}{\sqrt{j(j+1)}}-20\right)
        < .008130.\quad}                                                  \tag{1}
$$
The baseline is the optimum with [pairwise independence](../two-wise/README.md). These are rigorous brackets, leaving the exact independent price open. The bound on the left applies after optimizing all free real outer axes and the common invertible gauge, even without a bound on its condition number.

[Plan](../../plans/dependence-gap.md) · [Endpoint geometry](../dependence/README.md#geometry-at-the-endpoint) · [Five-point inequality](../simplex-price.md) · [Check of constants](check.py)

## Strategy

Write $D$ for the ten oriented incidence columns of the complete graph in lexicographic order. Label edges by $j=1,\ldots,10$. Near the best price the output coordinates must be close to the original five vertices. Use a triangle relation for the private **rows** at minimum rank. Two entries on the triangle are each almost integral after multiplying by the same weight, and the third must then be near a multiple of $1/M$ for a small odd $M$. Summing would put the required $1/128$ too close to this grid. Both the near-integrality and the number of rows requiring special treatment matter.

For the upper bound rotate the centered bottom space to four coordinates with unit rows proportional to $(1,\ldots,1,-j,0,\ldots,0)$ with $j$ ones, $1\le j\le4$. These rows are orthogonal. The absolute edge sum in row $j$ is $j(9-j)/\sqrt{j(j+1)}$. Keep the ten top axes and the private coordinates fixed. The partial coordinate identity weight and the 14 nonzero target rows are in the supplied rank factorization orbit. Their entries are in range. Each output copies an independently rounded scalar or is zero.

## How much rotation and unwanted output can be hidden?

Let $a=1/2$, $P=10875/4096$ and $\epsilon=D_1-P$. Assume $\epsilon<b/64$. The second floor fixes the top axes exactly. After signs and permutations the targets are
$$
 T_1=\binom{aR}{bWDR},\qquad T_2=\binom{J}0,\qquad J_{jj}=j/16 ,
$$
where $R$ is orthogonal and $W$ is a linear isometry of the centered five-space into five rows. Write $\|\cdot\|_1$ for the sum of absolute entries. For each first output $Z$ with mean $t$ let the nonnegative surplus be $\mathbb E Z^2-|t|$. As in the endpoint argument,
$$
 C+A+B\le\epsilon,\qquad
 C=\sum(\mathbb E Z^2-|t|),\quad
 A=(a-5b)(\|R\|_1-10),\quad B=b(\|WD\|_1-20).
$$
All three terms are nonnegative. After a private signed permutation $\|R-I\|_1\le4A$. Indeed write $l=\|R\|_1-10<1/1000$. Each column of absolute sum $1+u$ has maximum $M\ge1/(1+u)$, giving a distinct matching. Its off-axis sum is at most $2u$, so $1-M\le1-M^2\le4u^2$. Summing $u+2(1-M)$ gives the assertion.

We detail the constants for $W$. Let $\delta=B/b<1/64$. The [five-point proof](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) gives row lengths $l_i>4/5$, since deleting one shorter row gives cost at least 20.05. Choose closest signed projected coordinate lines. With $d=2/\sqrt5$, angles $\theta_i$ and $L=\sum l_i\sin\theta_i$, the row bound gives
$$
 \delta\ge L-\tfrac52\sum(l_i-d)^2 .
$$
A missing line would force $L>1/2$ and the length term is at most $121/800$. Thus after a signed permutation each row is matched to its own line. The same projector estimate gives
$$
 \|(l_i^2-d^2)_i\|_2\le\sqrt{32/15}L,\quad
 \sum |l_i^2-d^2|\le4L,\quad
 \tfrac52\sum(l_i-d)^2\le(110/169)L .
$$
In particular $L\le3\delta$. Let $H$ be the sum of the magnitudes in $WD$ **outside** the original incidence support. The other entries have total $\sqrt{20}\sum l_i\cos\theta_i$, since the matched coordinate is largest. The four-point jump bound gives $H\ge\sqrt{12}L$. Therefore
$$
 H-\delta=\tfrac52\sum(l_i-d)^2+
     \sqrt{20}\sum \frac{(l_i\sin\theta_i)^2}{l_i(1+\cos\theta_i)}
         \le8 L^2\le 8\delta H.
$$
Here $l_i+d>1.69$ and $\cos\theta_i\ge0$. It follows that $H\le8\delta/7$ and $L\le\delta/3$. The rowwise Euclidean distances of $W$ from coordinate inclusion on the centered space sum to at most $(4/1.69+\sqrt2)L\le4L$. Use the length errors and the chord lengths to see this.

Call the bottom incidences with row off its edge **forbidden**, and let $F$ be the sum of $\mathbb E Z^2$ over those first-task entries. Each column of $WD$ has absolute sum at most $\sqrt{10}<4$. We have
$$
 F\le C+(8/7)B+16b A,\qquad
 |(bWDR-bD)_{ij}|\le2B+16b A .                                          \tag{2}
$$
For the second bound use $\sqrt2\cdot4L\le2\delta$. Also every bottom weight column $x$ lies in the image of $W$, by the rank 14 assumption. Thus
$$
     |\mathbf1^\top x|\le4L\|x\|_2\le\tfrac15\|x\|_\infty .
$$
In particular $|x_i|\le5\max_{u\ne i}|x_u|$ for every row. If $x$ is integral and $x_i\ne0$ some other component has magnitude one.

## Reading a triangle at one vertex

Let $d_0(z)$ denote distance to the nearest integer. Pair a weight center $x_u$ with a first private center $y_f$ at a forbidden entry $(u,f)$, with corresponding letters $U,V$. Three-wise independence gives $\operatorname{Cov}(Z,U)=y_f\operatorname{Var}(U)$ and $\operatorname{Cov}(Z,V)=x_u\operatorname{Var}(V)$. The centered letters have magnitude at most one and $Z$ is integral. Consequently
$$
 |y_f||x_u|(1-|x_u|),\quad |x_u||y_f|(1-|y_f|)
           \ \le\ \mathbb E|Z|\ \le\ F .                                 \tag{3}
$$
In particular $|y_f|d_0(x_u), |x_u|d_0(y_f)\le2F$. At a bottom entry of task two the bounds hold with zero. For a given channel write $y,v$ for its two private rows and $x$ for its bottom weight. If $v\ne0$ then $x$ is integral, and all products $x_i v_f$ are integral.

There are **at most four** channels with $v=0$, since the second private matrix has rank ten. For each of these choose a vertex maximizing $d_0(x_u)$. Choose a vertex $i$ missed by all choices. Fix an edge $e$ containing $i$ and two permitted third vertices as follows. Use vertex numbers one through five.

| $i$ | $e$ | Third vertices | Common denominator $M$ |
|---:|---|---|---:|
| 1 or 4 | 14 | 2, 3 | 3 |
| 2 | 12 | 3, 4 | 15 |
| 3 | 13 | 2, 4 | 15 |
| 5 | 15 | 2, 3 | 63 |

For each triangle in that row every $8/j$ on its three edges has denominator dividing $M$. Write $h$ for the other endpoint of $e$. The triangle will be chosen separately in each channel. Write $f=il$ and $g=hl$ for its other edges, ignoring orientation.

**If $v\ne0$**, take either listed third vertex $l$ that avoids one other unit component of $x$ when $x_i\ne0$. Such a choice exists. Then $f$ is forbidden at that component and $g$ at $i$. By (3),
$$
 d_0(x_i y_f),\ d_0(x_i y_g)\le2F .
$$
For their **sum** the same bound $2F$ holds, since (3) uses the individual second moments at two distinct forbidden entries whose sum is at most $F$. A zero $x_i$ requires no estimate.

**If $v=0$**, allow any of the three possible third vertices. Avoid the chosen vertex maximizing $d_0(x_u)$ and a vertex maximizing $|x_u|$ among $u\ne i$. Both are different from $i$, and $f$ is forbidden at both. Thus
$$
 d_0(x_i)|y_f|\le2F,\qquad |x_i|\le5w,\qquad w=\max_{u\ne i}|x_u|.
$$
If $w<1/2$, the estimate $|x_i y_f|\le [|x_i|/(w(1-w))]F$ holds for $w>0$. Its factor is at most $25/4$, since $|x_i|\le\min(5w,1)$ and $w(1-w)$ increases up to $1/2$. A zero $w$ is trivial. If $w\ge1/2$, then $|x_i|d_0(y_f)\le4F$. With $[y]$ a nearest integer,
$$
 d_0(xy)\le |x|d_0(y)+|[y]|d_0(x)
           \le |x|d_0(y)+2|y|d_0(x) .
$$
Thus the error on $f$ is at most eight times the second moments used there. At $g$, forbidden at $i$, the same inequality and (3) give a factor six. The two edges use disjoint entries, so their combined bound is $8F$.

## Transferring the bounds to the third edge

The private rows span exactly the joint target row space, by rank 14. Therefore
$$
          y R^\top-v\,\operatorname{diag}(8/j)\in\operatorname{row}D .
$$
This row has zero signed sum around every triangle. Multiply by $x_i$. The second term has triangle sum in $M^{-1}\mathbb Z$ for the listed choices since all $x_i v_j$ are integral. For an unlisted triangle we used $v=0$. Replacing $yR^\top$ with $y$ costs at most $\|R-I\|_1\le4A$ per channel, since the three signs have magnitude one and $|x_i|,\|y\|_\infty\le1$.

It follows that $x_i y_e$ is within $4A+2F$ of $M^{-1}\mathbb Z$ for each ordinary channel and within $4A+8F$ for each of the at most four exceptional ones. Sum over the 14 channels. The resulting target at $i,e$ is within $2B+16b A$ of $\pm b$ by (2). Its intended value $\pm b$ is exactly $b$ away from the grid since $M\le63$. Thus
$$
 b\ \le\ 56A+52F+2B+16b A
 \ \le\ (56+53\cdot16b)A+(2+52\cdot8/7)B+52C
 \ <\ 64(b/64).
$$
This contradiction proves (1). The bound also holds for mixtures with the contract imposed in each mode since every used mode must achieve the second floor.

The triangle step needs minimum width and the tested arithmetic. A [one-entry change](../../reviews/merged-edge/review.md) removes the gap at width 19. At the original width the correlated construction already attains $P$. The lower bound does not price other second ceilings, clipped grids or encoded axes.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/dependence-gap
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
