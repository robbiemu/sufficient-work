# The exact price of the extra coordinate

The example in [the two-product obstruction](two-product-obstruction.md) has an **attained unrestricted optimum**, not just a separation from rank compression. The geometry can also appear on the private input side. We use inequality (32) there only in dimension four with no spare coordinate.

## A length minimum in arbitrary dimension

Let $n\ge5$, $E_n=\mathbf1^\perp\subset\mathbb R^n$ and $J:E_n\to\mathbb R^p$ be a Euclidean linear isometry. Then

$$
 \boxed{\displaystyle \sum_{i<j}\|J(e_i-e_j)\|_1\ge n(n-1).}                \tag{33}
$$

Equality requires $p\ge n$. Up to signed permutation and zero padding, the only equality case is the inclusion $x\mapsto x$. For $n=5$ and $p=4$ the stronger lower bound is 20.05. At $n=4$ the last statement about inclusion does not extend. For example the three centered unit steps from Gram–Schmidt, proportional to $(1,-1,0,0),(1,1,-2,0),(1,1,1,-3)$, give a sum below 12.

**Step 1. Few nearly full rows suffice.** Take $n=5$. Write the rows of $J$ as vectors $v_j$ in $E_5$ of lengths $l_j\le1$. Then $\sum v_jv_j^\top=I$ on $E_5$ and $\sum l_j^2=4$. The row cost $G(v)=\sum_{i<j}|v_i-v_j|$ satisfies $G(v)\ge\sqrt{20}\|v\|_2$ by the sorted-jump argument of (32) with five entries. Omit any zero rows. With four rows use (32).

If $p>4$ and $l_j\le2\sqrt{p-1}/p$, project the $j$th coordinate vector onto the normal space of the image and normalize. Its component at $j$ is $a=\sqrt{1-l_j^2}\ge(p-2)/p$. Use the [deletion reflection](compression.md#eliminate-one-coordinate-by-a-reflection) on all $p$ rows. The sum of the changes of absolute values away from coordinate $j$ is bounded above by
$|z_j|\sqrt{(p-1)(1-a)/(1+a)}\le|z_j|$
on every image vector $z$. Thus one can remove this row. When the length condition is strict some edge cost strictly drops, since the edges span the space and the row is nonzero. For $p\ge6$, if every row has length **at least** $2\sqrt{p-1}/p$, the total cost is at least $2\sqrt{20(p-1)}\ge20$. At $p=6$ all lengths at the threshold would contradict $\sum l_j^2=4$, so this bound is strict as well. By induction the only case left for the lower bound or equality is $p=5$ with $l_j>4/5$ throughout.

**Step 2. The price of turning the rows.** Put $b=2/\sqrt5$. Let $t_i$ be the normalized projection of coordinate $i$ onto $E_5$. For a nonzero row $v_j$ choose a nearest signed $t_{i(j)}$, with angle $\theta_j$, and put $r_j=l_j\sin\theta_j$. As in (32), $\cos\theta_j\ge\sqrt5/4>11/20$. That row estimate now gives
$$
 G(v_j)\ge l_j(\sqrt{20}\cos\theta_j+\sqrt{12}\sin\theta_j)
 \ge \sqrt{20}\,l_j+r_j ,
$$
because $\tan(\theta_j/2)\le3/\sqrt{31}$ and $\sqrt{12}-\sqrt{180/31}>1$. The shortfall of the first terms alone is
$$
 20-\sqrt{20}\sum_j l_j=\tfrac52\sum_j(l_j-b)^2.                         \tag{34}
$$

Let $m_i=\sum_{j:i(j)=i}l_j^2$ and $R=\sum r_j$. The trace of the product of two distinct line projectors $t_it_i^\top$ is $1/16$, and $\sum_i b^2 t_it_i^\top=I$. Since $\sum(m_i-b^2)=0$, the Frobenius triangle inequality gives
$$
 \sqrt{15/16}\,\|m-b^2\mathbf1\|_2
 =\left\|\sum_i m_i t_it_i^\top-I\right\|_F
 \le \sum_j \sqrt2\,l_j r_j\le \sqrt2 R.
$$
Here the difference between the two rank-one projectors at angle $\theta$ has Frobenius norm $\sqrt2\sin\theta$.

If an index is missing, this forces $R>1/2$, while (34) is at most $(25/2)(0.11)^2<1/2$. Otherwise every index occurs once, and
$$
 \sum_j|l_j^2-b^2|\le\sqrt5\,\|m-b^2\mathbf1\|_2\le4R .
$$
As $|l_j-b|\le0.11$ and $l_j+b\ge1.69$, (34) is bounded by $(5/2)(0.11/1.69)4R<R$ whenever $R>0$. Equality therefore requires $R=0$, all five lengths $b$, and each row on its own simplex line. These conditions give precisely the claimed signed inclusion.

**Step 3. Five vertices at a time.** For general $n$, apply the result on each set of five indices. Each edge occurs $\binom{n-2}3$ times. Division gives (33). At equality every such restriction attains equality. For one row, restrict its $n$ coefficients to any five. They must all agree or have a single exception differing by one in magnitude from the common value. Three distinct values, or two values each occurring at least twice, could be witnessed within five indices. Thus any nonconstant row has one exception globally and the gap is one. Let $k_i$ count rows exceptional at $i$. The squared length of every edge gives $k_i+k_j=2$, so every $k_i=1$. Constant rows vanish on $E_n$. This proves rigidity.

## Two consequences for shared ternary rounding

Use the [original conditional guarantees](../../tc-overnight/shared/theory/nuclear-axes.md#model). Keep all rates, axes conventions and ceiling $B=N_2$ in [the two-product example](two-product-obstruction.md#one-budget-and-two-products). Its first loss at that ceiling is exactly
$$
  10a+20b-\|C_1\|_F^2=10875/4096 .
$$
Indeed, the ten fixed axes leave five for the simplex. The same matching-permutation argument works there with column bound $\sqrt{10}$ in place of $2\sqrt2$. Thus rotations of the first input cannot beat the sum at a signed permutation, since $a>3\sqrt{10}b$. Equation (33) gives 20 for the remaining sum. Both bounds are simultaneously attained at the original axes. In particular the extra coordinate is compulsory at the optimum. This uses no extra transmitted scalar field.

**The two output Grams can miss a private width.** Take instead $A=I_{10}$, $C_2=\operatorname{diag}(1,2,\ldots,10)/16$ and $C_1=D^\top/4$ of width five. Compare the first product with $D^\top U/4$ of width four, where the columns of $U$ form an orthonormal basis of $E_5$. In both instances $H_1= D^\top D/16$, $H_2=C_2 C_2^\top$ and the operator norms satisfy the original limit. At $B=N_2$ the ten left axes are fixed up to signed permutation. A private right turn of the first product embeds the edge family isometrically. The first optimum at width five is $20/4-20/16=15/4$ by (33), attained with identity axes and ordinary input rounding. At width four (32) puts it at least $1/80$ higher. This comparison has different input shapes and logical payloads, 500 and 480 bits. It rules out a formula depending only on the two output Grams with the private widths suppressed. It does not separate instances of the same shapes.

All claims concern finite ternary levels, exact conditional means and free real axes. They give neither a bound for the [averaged contract](averaged.md) nor a runtime advantage.
