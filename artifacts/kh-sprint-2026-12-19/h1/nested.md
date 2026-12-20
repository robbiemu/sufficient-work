# Nested reads on a Walsh transcript

Say the observed sets of columns in the different rows are **nested** if for each pair one set contains the other. Sorting by decreasing count then gives a diagram of initial column segments in some common column order. Both orders may depend on the bank and the replies. For example, inspecting the first $\lfloor d/i\rfloor$ columns of row number $i$ in any two orders is nested. This diagram is a [boundary for one moment argument](moments_load.md#boundary-of-this-estimate).

Let $d=2^K$, $G=\mathbb F_2^K$ and use the [rank-$K+1$ promise](probes.md). The first result concerns only the run on ordinary Walsh $W[x,y]=(-1)^{x\cdot y}$ with **one all-ones input**. Even if the algorithm makes arbitrary adaptive probes, its observed sets on this run cannot be nested and total $o(d\log^2 d)$ for a successful deterministic [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) selector. The proof uses actual sign completions. A second result relates uniform nested transcripts across banks to constructing small sets meeting all affine flats. Neither rules out the general near-linear target.

## Concentration away from the observed strips

As in [the switching proof](robust.md), fix the output mask $s$, assume its Walsh peak passes and put
$$
 \lambda=\sqrt{2\ln(4d)},\qquad b(x)=d^{-1/2}\sum_y s_y(-1)^{x\cdot y}.
$$
Then $|b|\le\lambda$, $\mathbb E b^2=1$, and all its Fourier coefficients in the uniform probability convention have absolute value $1/\sqrt d$. We include both coordinate axes as probes, preserving nesting at cost at most $2d$.

Suppose every probe lies in rows $A$ or columns $Y$ and, for some power of two $g$,
$$
 d^{1/5}\le g\le d^{4/5},\qquad |A|g/d\le (\ln d)/64,\qquad |Y|\le g/32. \tag{1}
$$
We will find an affine row flat $R$ of size $g$ missing $A$ whose target sum can be made too large by switching column groups missed by $Y$.

Choose a random affine map $\rho:\mathbb F_2^{\log_2 g}\to G$ with independent uniform offset and images of basis vectors. Use all choices including the noninjective ones. The probability the image avoids $A$ is at least $(1-|A|/d)^g\ge d^{-1/32}$ for large $d$. Indeed for a set of density $\alpha$, the probability a random affine cube of size $2^j$ stays inside it is at least $\alpha^{2^j}$. Induct on $j$, conditioning on the last direction $v$ and using the intersection of the set and its translate by $v$. The average intersection density is $\alpha^2$, so convexity proves the bound. In (1) we used $\ln(1-u)\ge-2u$ for $0\le u\le1/2$.

For $y\in G$ let $F_y(x)=b(x)(-1)^{x\cdot y}$, and put
$$
 H_y=g^{-1/2}\sum_i F_y(\rho(i)),\qquad
 c_{yz}=\mathbb E_x F_y(x) F_z(x).
$$
The sums over $i$ use all $g$ labels. Each $F_y$ has mean of magnitude $1/\sqrt d$ and second moment one. Thus $\mathbb E H_y^2=1+(g-1)/d$. We need
$$
 \mathbb E H_y^2H_z^2\le1+2c_{yz}^2+
 \lambda^2/g+4\lambda/\sqrt d+8g/d. \tag{2}
$$
Expand the four factors with denominator $g^2$. The images of up to three distinct input labels are independent uniform draws and may coincide. Indeed the labels are affinely independent. Two repeated pairs contribute at most $1+2c_{yz}^2$. One label repeated four times contributes at most $\lambda^2/g$ by $\mathbb E b^4\le\lambda^2$. A triple and a single contribute at most $4\lambda/\sqrt d$ by $\mathbb E|b|^3\le\lambda$. One pair and two singles contribute at most $6g/d$. Four distinct affinely independent labels contribute at most $g^2/d^2$. For four distinct dependent labels the fourth is the sum of the first three. There are at most $g^3$ such quadruples. For each the expectation is
$$
 \sum_\xi\widehat F_y(\xi)^2\widehat F_z(\xi)^2=1/d
$$
by character expansion on three independent images and the flat Fourier magnitudes. This gives the remaining $g/d$ and proves (2).

By Parseval $\sum_z c_{yz}^2=\mathbb E b^4\le\lambda^2$. Consequently for $T=\sum_{y\in Y}H_y^2$,
$$
 \mathbb E T\le g/16,\qquad
 \operatorname{Var} T\le 2|Y|\lambda^2+
 |Y|^2(\lambda^2/g+4\lambda/\sqrt d+8g/d).
$$
Chebyshev shows $\Pr[T>g/4]=o(d^{-1/32})$ uniformly in (1). The same failure bound holds for each of the following three conditions.

* $\rho$ is injective. Failure costs at most $g/d$ by a union bound on kernel vectors.
* $\sum_i b(\rho(i))^2\ge3g/4$. Pairwise independence gives failure at most $16\lambda^2/g$.
* $\sum_{y\in G} H_y^4\le d^{1+1/8}$. Use (2) with $y=z$ and Markov, giving failure $O(d^{-1/8})$.

Thus we can avoid $A$ and satisfy all four estimates together. The small failure probabilities are important because avoiding the heavy rows can be rare. Merely taking expectations conditioned on that event would not give (2).

## Switching and counting the scales

Write $R=x_0+U$ for this image. For $D=y+U^\perp$ let
$X_D=\sum_{z\in D}s_z W[x_0,z]$. Character orthogonality gives
$$
 H_y=\sqrt{g/d}\,W[x_0,y]\,X_D.
$$
Hence $H_y^2$ is constant on $D$. Summing over all $y$ and using Parseval on $G$ gives $\sum_y H_y^2=(d/g)\sum_i b(\rho(i))^2$. Counting once per coset, the total squared mass is at least $3g/4$, the mass on cosets meeting $Y$ is at most $T\le g/4$, and the sum of fourth powers is at most $gd^{1/8}$. On the missed cosets, interpolation now gives
$$
 \sum_{D\cap Y=\varnothing}|X_D|
 \ \ge\ \sqrt{d/g}\ \frac{(g/2)^{3/2}}{(g d^{1/8})^{1/2}}
 \ >\ \lambda\sqrt d
$$
for sufficiently large $d$, since $g\ge d^{1/5}$. Negate on $R$ any subset of these missed cosets, aligning their contributions with the retained sum at $x_0$. Products between rows inside and outside $R$ sum to zero on each such coset. The matrix remains Hadamard, the binary change has rank at most one, the anchors are unchanged and all probes agree. This proves failure under (1).

For nested sets order the rows by decreasing number of inspected columns. For each $a=2^j$, $\lceil K/4\rceil\le j\le\lfloor3K/4\rfloor$, take the first $a$ rows as $A$ and the columns seen in row $a+1$ as $Y$. Nesting gives the required cover. Take the largest power of two $g$ at most $d\ln d/(64a)$, which meets the range in (1) for large $d$. Success requires $|Y|>g/32$. Thus each disjoint block of rows $a/2+1,\ldots,a$ uses $\Omega(d\log d)$ probes. There are $\Omega(\log d)$ blocks. This gives the claimed lower bound, even after subtracting the axes.

## A prescribed heavy half can force a quadratic cost

There is a stronger obstruction when the heavy half of the physical rows is the subspace whose highest bit is zero. Take a single bank row with value one on labels $0,\ldots,d/2-1$ and two on the remaining labels. The other half of the rows is $R$ and the column cosets are pairs differing in the highest bit. Each missed pair contributes at least one in absolute value for any signs, as in [the ramp argument](adaptive.md). Thus the union of columns seen in the light half must have size at least $d/2-O(\sqrt{d\log d})$, counting the axes. By nesting, every heavy row has at least this many probes. This forces $\Omega(d^2)$ on this prescribed order for this bank. The all-ones argument allows any order.

## Uniform nested lists and affine flats

Suppose an algorithm for the rank promise costs $d\,\mathrm{poly}(K)$ for every bank of $m=\mathrm{poly}(K)$ rows and has nested sets on its Walsh run with the [one-level Moore bank](moore.md). Then in that same model and time we can generate, for every $0\le r\le K$, a list $B_r$ of $O(2^{K-r}\mathrm{poly}(K))$ points of $G$ meeting **every** affine $r$-flat. There is no output-sensitive time claim for each individual list.

Include the axes and let $h=2^r$. When $\lambda_m 2^{(r+c_r)/2}\le h/2$, take all rows with at least $h/2$ distinct probes, using the bank threshold $\lambda_m=\sqrt{2\ln(4md)}$ and the maximum listed surplus $c_r$ there. Each affine row group must touch at least $h/2$ column cosets. Its largest neighborhood contains the entire union, hence meets the threshold. The list size follows by charging its rows. Otherwise take every row. The one-level estimate $c_r=O(r/\log K+\log K)$ and $\lambda_m=O(\sqrt K)$ imply $r=O(\log K)$ in this latter case, so the size still fits.

Conversely, given such uniformly generated lists, put $C_r=\bigcup_{t\ge r} B_t$. Their sizes obey the same bounds by geometric summation. The union of $C_r\times C_{K-r}$ meets every paired coset by taking $r=\dim U$, costs $d\,\mathrm{poly}(K)$ to list and has nested neighborhoods since the $C_r$ form a chain. It implements the [last rank pivot](probes.md#adaptive-recovery-at-rank-at-most-one-above-walsh). Earlier full pivot and anchor lines preserve nesting. On Walsh, choose each pivot via the prescribed binary basis so those lines suffice and distinct labels result after $K$ pivots. On other inputs use the general collision procedure if a prescribed pivot fails. The general rank promise is still essential. A purely existential list can be obtained by the union bound, with no efficient construction implied.

Run `python3 -B nested_check.py` in this directory for the finite moment, avoidance, nested product and switch examples.
