# Why a symmetric projection cost can still overcharge factor reuse

[Weighted support question](../../plans/weighted-planes.md) · [Test](../../plans/complement-charge.md)

The following estimate really does bound the principal-angle cost of two products. Integrating it against the singular values of one product can, however, demand more than that product's entire entrywise cost. A five-scale family shows why. This rules out the proposed sufficient inequality (C). It leaves the original weighted frontier question open.

## A valid bound at one threshold

For orthogonal projectors $P,Q$ on $\mathbb R^n$ put
$$
 H(P)=\frac12\sum_j(\sqrt{p_j}+\sqrt{1-p_j}-1),\qquad p_j=P_{jj}.
$$
Write $F(P,Q)$ for the sum of $\cos\theta+\sin\theta-1$ on the paired ordinary principal angles. Then
$$
                         F(P,Q)\le H(P)+H(Q).
$$

On a two-dimensional principal block the singular values of $P-Q$ are both $\sin\theta$, and those of $P+Q-I$ both $\cos\theta$. A common eigenline contributes one to the combined nuclear norms. Thus $2F=\|P-Q\|_*+\|P+Q-I\|_*-n$. Bound each nuclear norm by its column lengths summed. In column $j$ the two lengths are the sine and cosine of half the angle between the unit vectors $(2P-I)e_j$ and $(2Q-I)e_j$. The value of $f(x)=\cos x+\sin x-1$ is unchanged upon folding $x$ toward the nearer endpoint of $[0,\pi/2]$.

For unit vectors, the acute angle between their lines obeys the triangle inequality, by choosing signs toward a common intermediate vector. Take $e_j$ as that vector and divide by two. On $[0,\pi/4]$, $f$ is increasing and concave from zero, hence subadditive when extended constantly past its maximum. The two half-angles to $e_j$ therefore pay for the first. Their sines and cosines for $P$ are $\sqrt{1-p_j}$ and $\sqrt{p_j}$ in some order. Summing proves the claim. Equality is possible even for a single tilted line and a coordinate line in two dimensions.

## A failed integral in rank five

Let $s_i=16^{5-i}$ for $i=1,\ldots,5$, let $D=\operatorname{diag}(s_i)$ and $x_i=1/(2s_i)$. Put $m=10^7$. Construct a matrix $U$ with $m^2$ copies of $x^\top/m$, followed by the five rows of $(I-xx^\top)^{1/2}$. This is an isometry since $\|x\|^2<1$. Take an orthogonal $V$ sending the all-ones unit direction to the first coordinate and set $M=UDV^\top$.

In the repeated part each row of $M$ then has absolute sum $\sqrt5/(2m)$. Cauchy bounds the absolute sum of the last $5\times5$ block by $5\|D\|_F$. Hence
$$
                       \|M\|_{1,e}\le m\sqrt5/2+5\|D\|_F .
$$

For the left singular projector $P_t$ above level $t$, set $p(t)=\sum_{s_i>t} x_i^2$. Its repeated diagonal entries are $p(t)/m^2$. Since $\sqrt{1-z}\ge1-z$, these entries alone give
$$
 \int H(P_t)\,dt\ \ge\ \tfrac12\int [m\sqrt{p(t)}-p(t)]\,dt
 \ \ge\ \frac m4(1+4\cdot 15/16)-\frac18\sum_i 1/s_i.
$$
Indeed on $(s_{i+1},s_i)$ keep just $x_i$ under the square root, setting $s_6=0$. The subtracted integral uses every coordinate. The lower bound exceeds 11,874,999 and the entrywise upper bound is below 11,520,000. Thus the purported charge exceeds even the entrywise norm before subtracting the nuclear norm. Scaling to operator norm one preserves the violation. No large matrix has to be allocated.

For this construction, a common isometric replication of both products leaves all their principal angles unchanged. The entrywise price of the particular output coordinates can change. The obstruction concerns the surrogate for a **single** matrix.

## Two more shortcuts

* Even in two dimensions it can fail to charge both the left and the right flags of one product. For $M=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)$ the singular values are $\sqrt2\pm1$. Both leading lines fold to $\pi/8$. Thus the two charges sum to $4(\sqrt{1+1/\sqrt2}-1)>4-2\sqrt2$, the actual excess.
* Adding a coordinate column need not increase $\|M\|_*+\int H(P_t)\,dt$ by at most that column's length. Use a column with first entry one and 36 other entries $1/6$, then append $e_1$. In the orthonormal coordinates $e_1$ and the constant direction on the other entries the resulting matrix is $\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$. Its singular values are $(\sqrt5\pm1)/2$ and its top left direction has first squared entry $(1+1/\sqrt5)/2$. The remaining mass is uniform on 36 entries. The rank-two projection has diagonal $1,1/36,\dots,1/36$. These give an increase above 1.10, compared with the allowed one.

## A smaller candidate

The failure is driven by a direction spread over many duplicated coordinates. If $P'$ projects onto a subspace of $\operatorname{im}P$ of codimension $d$, then $F(P,Q)\le F(P',Q)+d(\sqrt2-1)$. For a one-dimension deletion the eigenvalues of the compression of $Q$ interlace, so the count in each interval can drop by at most one. Integrate the interval counts on the superlevel sets of $\sqrt z+\sqrt{1-z}-1$. Iterate for $d$ deletions. Thus a smaller valid charge is
$$
 \inf_{P'\le P} H(P')+(\sqrt2-1)(\operatorname{rank}P-\operatorname{rank}P').
$$
Can a rank-sensitive charge of this kind be integrated? The one-threshold estimate alone gives no proof.

From the project root with Python 3.11, run `python3.11 -B artifacts/tc-followup/axes/complement/check.py`. It bounds the examples using integer square roots and rational endpoints.
