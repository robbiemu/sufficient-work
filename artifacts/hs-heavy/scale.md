# Regions at different scales

The [recovery theorem](intrinsic.md) initially requires that each true region contains at least $n/P$ data points. Here is how to handle a region with only $N/P$ data points where $N$ is the **size of that region**, possibly much smaller than $n$. The row multiplicity in the proof stays one, but up to $Pn/N$ physical columns can look identical on that region. Running an independent packed comparison and recovery per copy could exceed the budget.

## A scale-free test of a prediction

Retain the small indicator norm $\|1_X\|_{\mathcal A}\le P$, hidden signs and labels, and exact-real model of [the earlier theorem](intrinsic.md#a-test-on-one-set). At a pivot with separating panel let $I$ be the visible set. For this lemma suppose that we have a list of at most $P'$ affine regions covering $I$, each of size $N$ satisfying
$$
                       |I\cap W|\ge N/P'
$$
for some supplied polylogarithmic bound $P'$. There is no lower bound on $N$. **No cover of the true labels is needed for this test.** The projection and discrepancy test take deterministic charged $\widetilde O(n)$ work. If these visible covers are computable at that price for every separating pivot on the promised orientation, the full circuit recovery and sharp shared signing conclusion follows with all costs charged.

The predicted sign table $B$ and actual one $A$ are as before. Use the same Walsh circuit on each visible region, grouping physical columns at the same restricted label with their signs. The sum of the region sizes is at most $(P')^2 n$, and each region still costs only $\widetilde O(n)$ including placing **all** columns. Test the Gram as before. Assuming it passes, the multiplicity at any restricted column label on $W$ is at most $P'n/N$ by the operator norm of $B$.

### Localize on both sides

Take $K\ge4$ polynomial in $P,P',\log(2n)$ bounding $P^2,P'$ and the row dimension bound. Let $H=H(K)$ be rounded up in the [dense intersection lemma](indicator.md#obtaining-a-dense-piece-for-analysis) and set $\Gamma=K^4H^2$. For $s>0$ wrong rows choose a physical column $j_*$ whose discrepancy set has at least $s/K$ points. As before this uses a binary basis for the column discrepancies. Intersect with the rows visible in some $W$ retaining at least $s/K^2$ points. In the true coordinates we have a restriction of $X$ by affine equations, so the norm bound $P$ holds.

Apply the dense intersection lemma first in **true** coordinates. For some affine space of size $w\le s$ the intersection has at least $s/(K^2 H)$ points and at least $w/H$. Map that intersection to the internal visible coordinates of $W$. The [injective observation lemma](intrinsic.md#norm-under-an-injective-observation) bounds its norm by $P^2$. Apply the dense intersection lemma again, now to find within the visible region a flat $Y=y_0+U$ of size $u$ with intersection $Z$ of size $d$ satisfying
$$
                s/\Gamma\le d\le u\le w\le s .
$$
The indicator norms for $Z$ and its further intersections with any column disagreement set are at most $P$ in the true coordinates and $P^2$ in the visible ones, by affine restriction and injective observation. All these choices are for the proof.

For $v=d^{-1}\sum_{i\in Z} A_{i j_*}(A_i-B_i)/2$ keep identity (1) of [the discrepancy argument](intrinsic.md#where-to-test). Its bound (2),
$$
                        \|v\|_1\le n\Gamma^4/u ,
$$
also holds. Indeed in the true flat of size $w$ with at least $w/H$ true rows, each restricted frequency appears at most $nH/w$ times among all physical columns. The absolute sum across its $w$ possible frequencies for the signed $A$-average is bounded by $wP/d$, since the sign at $j_*$ translates frequencies. Thus the physical sum is at most $nHP/d$. On the visible side multiplicity $P'n/N$ times $NP^2/d$ bounds the $B$-average. This is why using a small region costs no factor of $n/N$ in this estimate.

Use the [same extension and base points](intrinsic.md#extending-just-the-visible-projection). Only try $u\le\min(n,N)$ since $u\le s\le n$. With $\lambda=\widehat{1_{I\cap W}}$ in internal coordinates, $p_j$ the restricted visible frequency, $\eta_j$ its sign and $v=\sum_i c_i B_i$, we have $\sum_i|c_i|\le\sqrt\Gamma$ and
$$
            h(x)=\frac1n\sum_j N\lambda(x+p_j)\eta_j v_j .
$$
For one trial, some $x$ among its $u$ base points has $|h(x)|\ge1/(2\Gamma^2)$. Keeping $|N\lambda|\ge u/\Gamma^{10}$ costs at most $\Gamma^{-6}$ pointwise. At most $K\Gamma^{10}N/u$ shifts remain.

### Use one interval for all copies

At each base point $x$ list **every** column $j$ with a retained shift $x+p_j$. Attach positive integer weight $|N\lambda(x+p_j)|$, sign $\operatorname{sgn}(\lambda(x+p_j))\eta_j$. This takes $\widetilde O(n)$ work across the trial, since the total number of entries is at most
$$
          u\cdot(K\Gamma^{10}N/u)\cdot(Kn/N)=K^2\Gamma^{10}n.
$$
The total weight at any $x$ is at most $NK\cdot Kn/N=K^2n$. Partition a common integer interval of length $J$, the next power of two at least $K^2 n$, in **a different way for each $x$**. Each entry gets as many consecutive indices as its weight. Leave the unused suffix empty.

For each pair $(x,i)$ of base point and physical row, the function of a common index is the listed sign at $x$ times $B_{ij}$ for its indicated physical column $j$, or zero on the unused suffix. Apply the [odd-power sampler](moving.md#simultaneous-sampling-at-many-base-points) with error $\Gamma^{-12}$, uniform weights on these $J$ indices and the full $nu$ constraints. Evaluating the comparisons does not cost $Ju$ terms. Bisect the common interval, using the **length of intersection** of each entry with the half under consideration for its contribution to the half sum. In the centered sum use $J$ times its previous hit count minus the number of previous draws times its weight. The same bound on the unnormalized empirical discrepancy applies, since all functions lie in $[-1,1]$ and a chosen index is common to all constraints.

Pack the row index, as in the [integer code calculation](intrinsic.md#extending-just-the-visible-projection). All segment lengths and hit counts at a comparison take a scan of the lists up to polylogarithmic factors. Use $u(1+2MJ)^{2k}$ as bound before integer recovery, with $M$ the number of draws and $2k$ the degree. The code lengths, charges and number of comparisons still meet the same bounds. Even with an interval of length $\Theta(K^2 n)$ and $u$ of order $n$, storing all the segments takes only $\widetilde O(n)$ positions.

Replacing the list sum by $J/n$ times the sampled average costs at most
$$
                  2K^2\sqrt\Gamma\,\Gamma^{-12}\le\Gamma^{-8}
$$
in the formula for $h(x)$. For one sampled column $|v_j|\ge\Gamma^{-6}$, since the sum of absolute coefficients is at most $2K^2$. Thus at least $u\Gamma^{-7}$ members of $Z$ disagree there. The same small-bias row samples find a discrepancy, at cost $\widetilde O(u\cdot N/u)$ per trial for actual probes. This proves the test.

As a small illustration, at order 16 take a visible region formed by a four-element subgroup of Walsh rows. All four copies of each of its four column labels must be kept in the projection. Here the kernel is the point mass at zero. Each base point gets its four matching columns with weights four, filling the first 16 indices with four segments and leaving the last $J-16$ unused. The physical columns represented by the same index at different base points are different. Each projection value is their local four-column average.

## A charged case with groups of arbitrary sizes

One immediate application allows **groups of physical row indices** as a hint, with overlaps, no labels, no column hints and no knowledge of the containing flats. Suppose at most $P$ nonempty groups cover the rows, and for a group of size $l$ the true binary rows lie in an affine space of size at most $Pl$. At each separating pivot take the affine spans of the projected groups. They meet the visible requirements with $P'=P$. The proof above gives the full charged conclusion even if a very small group is in a completely unrelated direction. The norm requirement is still on the actual dephased set.

For example take $n=2^{2a}$, $a\ge 2$, columns $(v,b)$ with $v$ of $2a-1$ bits. Use first the rows $y\cdot v$ in exponent notation. In the remaining half take all $b+y\cdot v$ with $y$ outside the subspace spanned by the first $a$ standard coordinates. Replace the other $2^a$ rows by $b+y'\cdot\pi(v_{[a]})$ for an arbitrary permutation of the $a$-bit words fixing zero. These are orthogonal by summing in $b$, by summing along a high bit on comparisons across the replacement boundary, and by orthogonality of Walsh within each part. Each of the three physical groups is dense at its own scale, and the set norm is at most four. Its small piece only has $\sqrt n$ rows. This example illustrates the charges without claiming that the hint is necessary.
