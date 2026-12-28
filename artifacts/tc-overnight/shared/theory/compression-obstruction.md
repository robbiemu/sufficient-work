# A hyperplane cannot always be put on coordinate axes at the same entrywise cost

For a linear isometry $J:\mathbb R^r\to\mathbb R^m$, can one choose $U\in O(r)$ such that $\|Ux\|_1\le\|Jx\|_1$ for every $x$? The plane result in `nuclear-axes.md` proves this for $r=2$. Here is an obstruction with $r=8,m=9$, even after summing over a specific set of 36 inputs.

Let $H=\mathbf1^\perp\subset\mathbb R^9$ and let the columns of $J$ be any orthonormal basis of $H$. For example take column $j$ with $j$ leading ones followed by $-j$ and zeros, divided by $\sqrt{j(j+1)}$, for $1\le j\le8$. Use the inputs $x_{ij}=J^\top(e_i-e_j)$ for $i<j$. Then
$$
 \sum_{i<j}\|J x_{ij}\|_1=72,
 \qquad
 \sum_{i<j}\|U x_{ij}\|_1\ge\frac{256\sqrt2}{5}>72
 \quad\text{for every } U\in O(8).
$$
Thus even a random choice of $U$ cannot dominate the embedded norm in expectation on all these inputs.

## A column estimate

Write $F(y)=\sum_{i<j}|y_i-y_j|$ for a real vector of any length $n$. For a centered vector $y$ one has
$$
 F(y)\ge\sqrt{n(n-1)}\,\|y\|_2.
$$
Indeed, sort the entries and expand $y$ as the sum over consecutive gaps of the gap times a centered step from zero to one. The step with $k$ zeros before centering has dispersion $k(n-k)$ and Euclidean norm $\sqrt{k(n-k)/n}$. Dispersion adds in this expansion and the Euclidean triangle inequality gives the bound since $k(n-k)\ge n-1$.

For a centered unit column $y$ of length nine, choose a pivot of maximum absolute value and change sign to make it positive, of size $A=2\sqrt2\alpha/3$. Then $1/(2\sqrt2)\le\alpha\le1$ by the maximum norm and centering. Let $\rho=\sqrt{1-\alpha^2}$, and write $x$ for the absolute value of any nonpivot entry. We claim
$$
 F(y)\ge 6\sqrt2 + \frac{24}5 (x-\sqrt2/12)_+.
$$
The pivot contributes $9A$ to $F$. The remaining eight entries have mean $-A/8$ and centered Euclidean norm $\rho$. The dispersion estimate gives
$$
 \frac{F(y)}{6\sqrt2}\ge\alpha+\frac{\sqrt7}{3}\rho,
 \qquad
 x\le \min\left\{\frac{2\sqrt2}{3}\alpha,
       \frac{\sqrt2}{12}\alpha+\sqrt{7/8}\,\rho\right\}.
$$
The second bound on $x$ uses the norm $\sqrt{7/8}$ of a coordinate vector projected onto the centered subspace of length eight. The original dispersion estimate gives $F(y)\ge6\sqrt2$, so it remains to prove
$\alpha+\sqrt7\rho/3\ge14/15+(2\sqrt2/5)x$.
If $\alpha\le3/4$, use the first bound on $x$. The resulting inequality $7\alpha+5\sqrt7\rho\ge14$ follows by squaring on $1/8\le\alpha\le3/4$. If $\alpha\ge3/4$, the second bound reduces it to $\sqrt7\rho\ge7(1-\alpha)$, also true by squaring.

## The unused row

Let $B=JU^\top$. Its eight columns are centered and orthonormal. Choose one pivot per column. At least one row $w$ is unused. Its eight absolute entries $x_j=|B_{wj}|$ obey $\sum_jx_j^2=8/9$ since $BB^\top=I-\mathbf1\mathbf1^\top/9$. Each $x_j\le1/\sqrt2$ because its column has another entry of at least that size. With $d=\sqrt2/12$ we have
$$
 x_j^2\le d^2+(1/\sqrt2+d)(x_j-d)_+,
 \qquad
 \sum_j(x_j-d)_+\ge\frac{8/9-8d^2}{1/\sqrt2+d}=\frac{2\sqrt2}3 .
$$
Summing the column estimate yields $48\sqrt2+(24/5)(2\sqrt2/3)=256\sqrt2/5$ as claimed, since the left side is the sum of the row-pair distances of $B$.

## Limits and a boundary example

This proves failure of the universal compression step for all $r\ge8$ after adjoining $r-8$ mutually orthogonal coordinate directions. Indeed, an isometry dominating the embedded norm must map these additional unit vectors to signed coordinate vectors, leaving eight remaining axes. This padding argument concerns pointwise domination. It asserts no minimal counterexample dimension.

For contrast, in $\mathbf1^\perp\subset\mathbb R^4$ a basis with rows $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$ divided by two compresses every direction. Each row pair is at $\ell_1$ distance two. Every centered vector is a nonnegative combination of differences $e_i-e_j$ taking mass from negative coordinates to positive ones without cancellation. The sum of twice the combination weights equals the original $\ell_1$ norm. The triangle inequality proves domination.

In the product problem the common left axes are accompanied by free private right rotations. The 36 difference columns here have total outer product $9I-\mathbf1\mathbf1^\top$, a scalar on $H$. Right rotation can therefore replace them by orthogonal equal-length columns and zeros in a suitable basis. Scaling them by $1/3$ gives operator norm one. The obstruction rules out a general proof step. By itself it gives no separation between optimal product losses with and without extra ambient axes.
