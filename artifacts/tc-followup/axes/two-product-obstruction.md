# Two shared products can require an extra output axis

In the [conditional shared ternary model](../../tc-overnight/shared/theory/nuclear-axes.md#model), concentrating the joint output space on its own number of axes can make the attainable budget strictly worse. **Two products suffice**, even with arbitrary private orthogonal rotations. The ten line tests in the [pointwise obstruction](compression.md#a-four-dimensional-obstruction) are combined into one private matrix. The second product fixes the other axes at its nuclear floor. The key is that compression raises even the **sum** of the ten line costs.

## A simplex inequality for the sum of edge lengths

Let $E=\mathbf1^\perp\subset\mathbb R^5$ and let $D$ have the ten columns $e_i-e_j$ for $1\le i<j\le5$. For every orthonormal basis $w_1,\ldots,w_4$ of $E$,
$$
 \sum_{\ell=1}^4\sum_{i<j}|w_{\ell i}-w_{\ell j}|\ \ge\ 20.05 .          \tag{32}
$$
The original sum in five coordinates is just 20.

For $w$ in that basis let $a=\max_i |w_i|$. One has $1/2\le a\le 2/\sqrt5$. For the first bound maximize squared norm on the centered box $[-a,a]^5$. By convexity all but one coordinate can be moved to endpoints. Then two are positive endpoints, two are negative endpoints and the remaining one is zero. For the second bound project $e_i$ onto $E$. Put $x=1-\sqrt5\,a/2\in[0,1-\sqrt5/4]$.

Orient a largest entry to be positive. The four differences to it sum to $5a$. The other four entries, after subtracting their own mean, have squared norm $1-5a^2/4$. On four numbers the sum of the six absolute differences is at least $\sqrt{12}$ times the centered Euclidean norm. Indeed, sort them. Write the centered vector as a nonnegative sum of centered increasing step vectors with one unit jump. The cost adds and Euclidean norm is subadditive. For a jump after $j$ entries the ratio is $2\sqrt{j(4-j)}$. The full row cost is therefore at least
$$
 f(x)=\sqrt{20}(1-x)+\sqrt{12x(2-x)} .
$$
By concavity this dominates the piecewise linear interpolation $g$ through
$$
 (0,4.47),\quad (0.015,5),\quad(0.04,5.26),\quad(0.05,5.32),
$$
continued constantly to the endpoint where $f=(5+\sqrt{33})/2$. In particular $g$ is increasing in the weak sense and concave.

Sort the four deficits $x_\ell$ in increasing order. Their first $j$ partial sums dominate those of $(0,0.015,0.04,0.05)$. To see this, let $v_i$ be the normalized projection of $e_i$ on $E$. For each row choose its nearest signed $v_i$. The resulting $j$ unit vectors have total inner product $\sum_{\ell=1}^j(1-x_\ell)$ with the orthonormal rows. This is at most the nuclear norm of their column matrix. For distinct indices the Gram is, up to signs, $5I/4-\mathbf1\mathbf1^\top/4$. Thus the bound is
$$
 (j-1)\sqrt{5/4}+\sqrt{(5-j)/4}.
$$
For an index repetition rank is at most $j-1$, giving the smaller bound $\sqrt{j(j-1)}$. Subtract from $j$ for $j=1,2,3,4$ to get the asserted partial sums. For any $t$ the sum of $\min(x_\ell,t)$ is the minimum over $j=0,\ldots,4$ of the first $j$ partial sum plus $(4-j)t$. It therefore respects the partial sums comparison. So does the sum of $g$, a constant plus a nonnegative combination of these capped linear functions. The four knot values sum to 20.05, proving (32).

## One budget and two products

Use $A=I_{15}$ and
$$
 C_1=B_1=\begin{pmatrix}a I_{10}\\ bD\end{pmatrix},\qquad
 C_2=B_2=\begin{pmatrix}\operatorname{diag}(1,2,\ldots,10)/16\\0_{5\times10}\end{pmatrix},
 \qquad a=1/2,\quad b=1/128 .
$$
Both operator norms are below one since $DD^\top=5I-\mathbf1\mathbf1^\top$. The joint output rank is 14. Use the second floor $B=N_2$ as budget. With identity gauges and axes, the shared weight is deterministic and rounding the inputs attains
$$
 D_2=N_2,\qquad D_1=10a+20b-\|C_1\|_F^2.
$$
The format charges $2(15^2+2\cdot15\cdot10)=1050$ bits plus free real axes, with no clipping.

Now require the joint output space to occupy only 14 coordinates after the common left turn. At the second floor the integer lower bound forces its ten distinct positive left eigenlines to be coordinate axes. Permuting and signing these axes leaves the costs unchanged. On the remaining four used coordinates the bottom part of the first product is $bW D$ with rows of $W$ an orthonormal basis of $E$. The last coordinate vanishes. With any private right rotation $R$ its entrywise cost is
$$
 a\|R\|_{1,e}+b\|W D R\|_{1,e} .
$$

If a column of $R$ has maximum magnitude at most $1/\sqrt2$, its absolute sum is at least $\sqrt2$. The top term alone is then at least $10a+a(\sqrt2-1)>10a+20.05b$. Otherwise each column has a unique larger coordinate and these are all distinct by the unit row norms. Match the corresponding signed permutation $P$. A column of absolute sum $l$ and maximum $M$ satisfies $lM\ge1$. Its distance to the matched coordinate is $l-1+2(1-M)\le3(l-1)$. Thus
$$
 \|R-P\|_{1,e}\le3(\|R\|_{1,e}-10).
$$
Each column of $WD$ has absolute sum at most $2\sqrt2$ by its length. By (32) and the triangle inequality the cost is at least
$$
 10a+20.05 b+(a-6\sqrt2\,b)(\|R\|_{1,e}-10)\ge10a+20.05 b .
$$
The integer converse applies to all admissible couplings. Subtracting the squared target norm, even the best compressed first loss therefore exceeds the exhibited uncompressed price by at least $1/2560$. For mixtures obeying the model in each mode every used mode must achieve the second floor, so the gap persists if all are compressed.

**What this settles.** A dimension reduction that works for every number of tasks through joint rank three cannot be extended to all ranks even for two tasks. The example uses a four-dimensional unpinned subspace. It leaves the smallest possible total joint rank for two products open. It only bounds the unrestricted price from above. It does not exclude an even better use of the fifteenth axis.
