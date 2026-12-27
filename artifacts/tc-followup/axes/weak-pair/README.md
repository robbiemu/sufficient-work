# A weak block forces the inverse square-root width

In the free-axis in-range ternary model with **pairwise independent** fields there is no sufficient width depending only on dimensions and ranks for attaining the entrywise orientation price. Even when both axes and gauge are optimized, order $\sigma^{-1/2}$ channels can be necessary, where $\sigma$ is the least positive singular value among the two separate products. This lower bound uses a single second ceiling, hence also applies to a guarantee covering every ceiling.

[Plan](../../plans/pair-width.md) · [Upper construction](../pair-width/README.md) · [Simplex inequality](../simplex-price.md) · [Simplex audit](../../reviews/simplex-price/review.md) · [Exact checks](check.py)

## One fixed set of shapes

Let $D$ be the $10\times45$ oriented incidence of the complete graph on ten vertices. Let $E$ be the $10\times5$ **transpose** of the incidence of the complete graph on five vertices, oriented so each vertex has two edges in each direction. Use edges $i\to i+1,i+2$ modulo five. In particular every column of $E$ is centered on the ten rows. Set
$$
 a=1/2,\quad b=1/1024,\quad J=\operatorname{diag}(1,\ldots,45)/64,
 \qquad
 C_1=\begin{pmatrix} aI_{45}&0\\ bD&\delta E\end{pmatrix},
 \qquad C_2=\binom{J}0
$$
for all sufficiently small $\delta>0$. Use a rank factorization of $C=[C_1\ C_2]$ at joint rank 54, with zero padding to width $k\ge54$. The weight image $W$ consists of the columns whose ten bottom entries sum to zero. The private space is $\operatorname{row}C$. The cost for the $55,50,45$ outer dimensions is $300k$ bits including all constants and padding.

Both operator norms are below one, using $\|C_1\|_{\rm op}^2\le a^2+10b^2+5\delta^2$. Its kernel consists precisely of the constant weak direction with zero strong coordinates. For $y\perp\mathbf1$,
$$
 \|C_1(x,y)\|_2^2\ge (a^2-10b^2)\|x\|_2^2+(5/2)\delta^2\|y\|_2^2 .
$$
Indeed $\|z+w\|^2\ge\|w\|^2/2-\|z\|^2$. Taking $x=0$ for the converse estimate gives $\sqrt{5/2}\,\delta\le\sigma\le\sqrt5\,\delta$ for small $\delta$. Both individual ranks, 49 and 45, are fixed.

Use a joint sender, an invertible inner change and orthogonal common output and private input axes, fixed before each draw and supplied free. Round every in-range center adjacently to $\{-1,0,1\}$ with its correct mean. Require independence for each pair of distinct scalar fields. The same rounded weight serves both tasks. Thus both product means are correct. Use expected squared Frobenius losses.

## Which orientations can give the price?

At the second floor $N_2=\|C_2\|_*-\|C_2\|_F^2$, the first entrywise orientation price is
$$
                    P=45a+90b+20\delta-\|C_1\|_F^2.                    \tag{1}
$$
At equality both oriented products can be returned to the displayed arrays by signs and permutations only. This matters because arbitrary further rotations would change the scalar law.

Indeed each integer output has second moment at least the magnitude of its mean. At $N_2$ the oriented second product must have matching support by [nuclear dual equality](../../../tc-overnight/shared/theory/nuclear-axes.md). Distinct positive diagonal entries fix the top output axes up to signing and relabeling. After that correction, write the two row blocks of the first private rotation as $R,S$ of heights 45 and 5. Write $V$ for the remaining output isometry from the centered space on ten coordinates to ten coordinates. The oriented first product is the stack of $aR$ and $bVDR+\delta VES$. Use $|M|_1$ for the sum of absolute entries.

Put $h=|R|_1-45$. After signed permutations of private columns we have
$$
                   |R-[I\ 0]|_1\le7h,\qquad
                   |S-[0\ Q]|_1\le160h
$$
for some orthogonal $Q$. To see this, a unit row of absolute sum $1+u$ has a magnitude at least $1/(1+u)$. When $u<1/3$ choose that position, which is unique and different across these rows by column lengths. The row's distance to the signed unit there is at most $3u$. Assign the other rows any remaining positions, paying at most $2+u\le7u$. The first 45 columns of $S$ have the same Frobenius norm as the last five columns of $R$, hence at most $7h$. Taking the nearest orthogonal matrix to the last block of $S$ costs at most another $7h$ in Frobenius norm, by $(1-z)^2\le1-z^2$ for its singular values. Use $\sqrt{250}$ times the combined Frobenius norm.

Since the column absolute sums of $VD,VE$ are bounded by 5 and 7, respectively, the full absolute sum is at least
$$
        45a+b|VD|_1+\delta |VEQ|_1+(a-35b-1120\delta)h .                \tag{2}
$$
The coefficient of $h$ is positive for $0<\delta\le2^{-12}$.

Let $J_*$ be a nearest signed coordinate inclusion to $V$ on the centered space, at Frobenius distance $z$. For a constant $\lambda>0$,
$$
        |VD|_1\ge90+\lambda z,\qquad |VEQ|_1\ge20-16z .               \tag{3}
$$
The second follows by applying the [simplex inequality](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) to $(EQ)^\top$ and using $\sqrt{50}\,\|E\|_{\rm op}<16$. For the first, the same inequality at ten vertices gives strictness away from the inclusions. To see local linear growth, restore $J_*$ to ordinary inclusion and put $U=V-J_*$. The absolute sum of $UD$ outside the incidence support is $H$. Near inclusion,
$$
              |VD|_1-90=H-5\|U\|_F^2 ,
$$
by keeping the incidence signs, using $DD^\top=10I$ on the centered space and expanding the isometry identity. If $H/\|U\|_F$ tended to zero along nonzero $U\to0$, a unit normalized limit $Z$ would satisfy $\langle v,Zv\rangle=0$ on the centered space. Its row $i$ would annihilate every difference of coordinates other than $i$, hence would be $\alpha_i$ times coordinate $i$ on that space. Testing the differences gives $\alpha_i+\alpha_j=0$ for each distinct pair, impossible at unit norm. This proves the local estimate and compactness gives a global $\lambda$.

Take $\delta< b\lambda/16$ as well. Equations (2) and (3) force $h=z=0$ at the minimum. Equality for $EQ$ then forces a signed permutation on the five private coordinates when restricted to the centered space, by the equality statement for five vertices. This proves (1) and the claimed restoration. In particular the restored product spans force both factor spaces back to $W$ and $\operatorname{row}C$ by rank.

## Why independent pairs cost width

In a restored channel let $x$ be the ten bottom weight centers and $(u,y,v)$ the private row in its three blocks of sizes $45,5,45$. Since this row belongs to $\operatorname{row}C$, we have
$$
  \mathbf1^\top x=0,\qquad y\mathbf1=0,\qquad
  y=\frac{\delta}{10b}\big(u-v\operatorname{diag}(a/J_{jj})\big)D^\top E .
$$
This follows by subtracting the top rows and using $DD^\top E=10E$. Consequently $\|y\|_\infty\le M\delta$ with $M=120/b$. Indeed $a/J_{jj}\le32$, and every column of $D^\top E$ has absolute sum at most $9\cdot4$.

At least a quarter of $|xy|_1$ falls on zeros of the weak pattern $E$. For a nonzero term normalize each absolute vector to sum one. No coordinate can exceed $1/2$ by centering. Assigning weight at most $1/2$ to each edge means the captured mass is at most the average of the two largest endpoint sums of the normalized private magnitudes. Those two edges share at most one vertex, so those sums together are at most $1+1/2$. This proves the fraction. The sum of the allowed magnitudes over all channels is at least $20\delta$ by the triangle inequality. Hence the sum on forbidden positions is at least $20\delta/3$.

On any one of those 30 zeros the rounded output must vanish surely at equality. The probability that a given channel hits there is the magnitude of its center product by pair independence of that weight and private letter. To cancel, another channel must hit too. In particular the two distinct weak private letters must both be nonzero. This probability is at most $M^2\delta^2$ by pair independence across the channels. A union bound over the other slots followed by summation over the chosen slot gives
$$
                   \frac{20\delta}{3}
                   \le30k(k-1) M^2\delta^2,\qquad
                   k(k-1)\ \ge\ \frac{2}{9 M^2\delta}.                 \tag{4}
$$
For each fixed width violating (4), even the infimum at $N_2$ exceeds $P$. Take a convergent subsequence of the rotations, bounded centers and probability arrays if necessary. Adjacency, pair independence and means are closed. The limiting product still has rank 54 and both exterior ranks cannot increase, giving the same restored spaces. The argument applies to the limit. At that ceiling conditional mixtures of such designs cannot improve matters since every positive-mass mode must itself reach the second floor.

This proves a lower exponent of $1/2$ even at the optimum over orientations, with no assertion that the constant or first obstruction width is sharp. In contrast, if $A$ has full row rank, the identity-weight construction attains the entire orientation program with independent draws. A large rank bound without a source assumption does not settle the dependence question. Computing the products, solving for axes, drawing the fields and decoding have separate costs. This is a finite-rate result for [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) with free real maps.

[Replay](check.py) · [Output](check.txt)

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/weak-pair
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

## One explicit size

A conservative choice in (3) is $\lambda=2^{-15}$. To check it put $\eta=|VD|_1-90$. If $\eta\ge2^{-12}$ use $z\le6$. Otherwise restrict the embedding to any five vertices. The excess $e$ over 20 there satisfies $0\le e\le56\eta<1/64$, since every edge belongs to $\binom83=56$ such subsets and each restriction has nonnegative excess.

Reduce this four-dimensional image in ten coordinates to five coordinates as follows. While the remaining row count $p\ge6$, its squared row lengths sum to four. Some length is below $1/2$. Otherwise $l^2\le3l/2-1/2$ on $[1/2,1]$ gives $\sum l\ge14/3$ and the [five-point row bound](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) gives cost at least $\sqrt{20}\cdot14/3>20+1/64$. For the short row the [deletion reflection](../compression.md#eliminate-one-coordinate-by-a-reflection) has normal component at least $\sqrt3/2$. Hence the absolute change outside that row on each edge is at most $0.81$ times its removed magnitude, using $p\le10$. Include zero rows by simply deleting them. The total absolute change including the removed row is at most $1.81/0.19<10$ times the cost decrease, hence at most $10e$ over all steps. Reinsert zero rows for comparisons.

With five rows left use the [checked five-point estimate](../dependence-gap/README.md#how-much-rotation-and-unwanted-output-can-be-hidden) for excess below $1/64$. Its sum of row distances to signed inclusion is at most $4e/3$, so each edge is within $2e$ in absolute sum of its signed inclusion. This step uses only the isometry on the centered five-space. [Independent check](../../reviews/dependence-gap/review.md)

Thus every edge on ten vertices lies within $12e\le672\eta$ of a signed coordinate difference. That integer vector is unique since $1344\eta<1$. The inclusions on all five-sets therefore agree on the edge vectors. To recover the coordinate of vertex $i$ use the unique common position of any two incident edges. A five-set containing these and any other two incident edges gives the same position and sign using differences directed from $i$. Different vertices receive distinct positions by the same local test. This gives a single signed inclusion $J$ for all ten vertices. Now $10\|V-J\|_F^2\le45(672\eta)^2$, proving the choice of $\lambda$.

Take $\delta=2^{-80}$. This meets both strict coefficient tests, and (4) requires **more than four million inner channels** for exactly the entrywise first price at the second floor, despite joint rank 54. The example uses real amplitudes far smaller than in a typical trained layer. Its purpose is to disprove a universal dimension-only test under pair independence.
