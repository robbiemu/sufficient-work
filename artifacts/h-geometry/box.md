# What the orthogonal geometry keeps

The supplied table is the input format in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The geometry is vector discrepancy. Write $A$ for its raw sign Hadamard, $u_i=x_i/\|x_i\|_2$ for nonzero inputs, $R=\sqrt{2\ln(4md)}$, and stack
$$
 B_{(i,p),j}=u_{ij} A_{pj}.
$$
We want a sign vertex $s$ of the cube with $\|Bs\|_\infty\le R$. Equivalently we round each coordinate of $(1/2,\ldots,1/2)$ to zero or one, keeping the output error at most $R/2$. The image of this cube is an orthogonal box since
$$
 B^\top B=d\,\operatorname{diag}\left(\sum_i u_{ij}^2\right).
$$
Delete any zero columns when speaking of its dimension. This connects the question to vector balancing, for example the [Gram–Schmidt walk](https://arxiv.org/abs/1708.01079). The [input-sparsity time approach](https://arxiv.org/abs/2206.04549) also bears on computational costs. Here the explicit stacked array can contain $md^2$ nonzeros. Only $md$ input coefficients and selected table signs should be needed to meet HS.

## Why the orientation matters

All sign vertices have the same Euclidean output norm. Even specifying the column Gram matrix exactly leaves a deterministic rule unable to select signs from that information and the bank alone. For a flat input take its proposed signs and choose column signs of the supplied table to match them on one row. The corresponding raw peak is $d$, failing when $d>2\ln(4d)$. The Gram matrix has not changed. This is a different loss of information from the project's [partial Gram completion examples](../kh-sprint-2026-12-19/h1/moments.md).

For a single flat input all columns of $B$ have norm one. Projecting any column perpendicular to the others leaves it untouched. More generally, any projection onto a subset of these columns has diagonal equal to the fraction retained, by squaring the table entries. These facts explain why standard Euclidean tests alone supply no preference between signs. We still have the full **oriented** box. The [block masks](blocks.md) use projections onto disjoint row classes, and [the shared disk](disks.md) controls the two responses at each output separately.

## A sharp test for rounding an odd vector

Allow any odd integer in each coordinate of $z$, so the sign vertices minimize $\|Bz\|_2$ on the enlarged set. Given a vector from this relaxation, put $s_j=\operatorname{sign}(z_j)$, let $J=\{j:|z_j|>1\}$, $h=|J|$ and define
$$
 \Delta_i=\sum_j x_{ij}^2(z_j^2-1).
$$
In the original scaling the peak after clipping is at most
$$
 \|A\operatorname{diag}(x_i)z\|_\infty+
 \sum_{j\in J}|x_{ij}|(|z_j|-1)
 \le \|A\operatorname{diag}(x_i)z\|_\infty+\sqrt{h\Delta_i}.
$$
This follows by the triangle inequality and Cauchy–Schwarz. If $|z_j|\le a$ for $a>1$, multiply the last error by $\sqrt{(a-1)/(a+1)}$, using the ratio of $(|z_j|-1)^2$ to $z_j^2-1$. Thus a supplied peak certificate and a single pass over the bank suffice to test this margin.

The improved error is attained, and even optimizing the signs on $J$ alone need not help. Take $d=4^r$, $t=\sqrt d$, $m=1$ and the ordinary bit-indexed Walsh table. Let $g$ be the $r$-fold tensor of $(1,1,1,-1)$. Then $Ag=tg$ and $\sum g_j=t$. Take any $h$ positions with $g_j=-1$ for $J$. For odd $a\ge3$ set
$$
 (x_j,z_j)=
 \begin{cases}
 (1,-a)&j\in J,\\
 (a,g_j)&j\notin J.
 \end{cases}
$$
We have $x_jz_j=ag_j$, so the raw peak is $at$. The norm squared of $x$ is $a^2d-(a^2-1)h$. Here $\Delta=(a^2-1)h$. Clipping adds exactly $(a-1)h$ at row zero, attaining both triangle and improved margin bounds. Every legal signing that retains all coordinates outside $J$ has at least this peak, since every replacement on $J$ adds at least $a-1$ at that row. Allowing $b$ more changes outside $J$ lowers this row by at most $2ab$. Necessarily
$$
 b\ \ge\ \frac{at+(a-1)h-R\sqrt{a^2 d-(a^2-1)h}}{2a}.
$$
At $a=3$, $h=\lfloor d^{3/4}\rfloor$ and large $d$ there are enough negative positions. The odd vector's Euclidean output norm divided by the minimum is $3\sqrt d/\sqrt{9d-8h}\to1$. Its raw peak passes the target. Nevertheless every sign solution must change at least $(1/3-o(1))h$ coordinates **outside** $J$. Taking $a$ large also shows why the unrestricted error coefficient one cannot be decreased uniformly. This rules out a local repair rule, leaving open algorithms that jointly reassign the signs.

## Small checks

Run `python3 -B artifacts/h-geometry/box.py` with $J$ the first $h$ negative positions. At $d=4,h=1,a=3$ the odd peak is 6, whereas all 16 legal signings have minimum peak 8. At $d=256,h=64,a=3$ the odd peak is 48, the target lies strictly between 157 and 158, and clipping gives 176. Three additional changes still leave at least 158. Flipping positions $0,1,2,4$ after clipping gives 152, proving that four additional changes are necessary and sufficient. Pairing the low four bits with the high four in the bilinear sign $(-1)^{j_{\rm low}\cdot j_{\rm high}}$ instead gives 88. These are exact Walsh computations. No table-learning claim is made by these examples.
