# One quadratic score at its mean with optimal Walsh peak

Use the distribution (1) of [the test theorem](bent.md). For sufficiently large $n=4^\ell$, fix $n\le J\le n^2$ tests with $\|f\|_2^2\le n$, $\|f\|_\infty\le n^{1/256}$ and **any one** real matrix $Z$. With probability bounded below by an absolute positive constant, the same sign mask has
$$
 \|W_nq\|_\infty=\sqrt n,\qquad |\langle f,q\rangle|\le\sqrt{2n\ln(4J)}
    \ \text{on every test},\qquad q^\top Zq\le\operatorname{tr} Z.
$$
All tests and weights precede the seed. No spectral gap, score tolerance or independence between these events is required.

## Losing vanishing probability on linear tests

In fact in the test theorem (either parity) probability of any linear failure tends to zero. Contributions except splits good at $s=2$ already do. Use its notation $L,u,\lambda,p_b,a_{yb},R$ and $\theta=\lambda/\sqrt R$. Call frequencies with $p_b\ge1/(4\lambda^2)$ hot.

If hot mass is at least $1/8$, (6) on every hot frequency improves to $\exp((1-c)\theta^2p_b/2)$ for an absolute $c>0$. Indeed $x=\theta\sqrt{p_b}\ge1/(2\sqrt2)$, and $a_{yb}/\sqrt{p_b}$ has second moment one and absolute value at most $\sqrt{17/8}$. In the comparison of the cosh series with $\exp(x^2/2)$, the fourth moment alone saves at least $(3-17/8)x^4/24$. This gives uniform strict relative saving in the log on any compact interval away from zero. For large $x$ use the bound $\exp(\sqrt{17/8}x)$. Thus the independent product exponent at $\lambda$ drops by $\Omega(\lambda^2)$ and the same permutation comparison gives $o(1/J)$ failure.

Otherwise fix the assignment $\pi$ and put $S=\sum_y c_y\epsilon_y$ with $c_y=a_{y,\pi(y)}/\sqrt R$. Hot slots contribute at most $17/64$ to $V=\sum c_y^2$ by (5). For $V\le1/2$ the one-sided tail is at most $e^{-\lambda^2}$. Otherwise cold slots contribute at least $1/5$ and have $|c_y|\le1/\lambda$, again by (5) for large $n$. Tilt the conditional sign law by $e^{\lambda S}/\mathbb E_\epsilon e^{\lambda S}$. Its characteristic function has squared modulus
$$
 \prod_y(1-\operatorname{sech}^2(\lambda c_y)\sin^2(tc_y)).
$$
On $|t|\le\lambda$ the cold terms bound the modulus by $\exp(-c' t^2)$ for an absolute $c'>0$. Every interval of length $1/\lambda$ therefore has tilted probability $O(1/\lambda)$. Indeed center at the interval midpoint and majorize its indicator by a constant times
$$
 (\sin(\lambda x/2)/(\lambda x/2))^2
 =\lambda^{-1}\int_{-\lambda}^{\lambda}(1-|t|/\lambda)e^{itx}\,dt .
$$
Untilt on successive intervals of this length starting at $\lambda$. Summing a geometric series gives at most $O(1/\lambda)e^{-\lambda^2}\mathbb E_\epsilon e^{\lambda S}$. Averaging over assignments by the permutation estimate at $v=1$ and using symmetry gives $o(1/J)$ as required.

## A score cannot put all its saving on rare seeds

Now use even binary width. The law is invariant under affine relabeling and multiplication by Walsh characters. Translations of labels permute the second argument and change signs there. Character multiplication translates all frequencies of the balanced map and changes signs. Symmetrize $Z$, remove its diagonal, and subtract the mean entry on each matching $\{(x,x+e)\}_x$ for $e\ne0$. Call the result $A$. Since each nontrivial autocorrelation is zero,
$$
 F=q^\top Zq-\operatorname{tr} Z=q^\top A q,\qquad
 \mathbb EF=0,\qquad \mathbb EF^2=\frac{2n}{n-2}\|A\|_F^2 .
$$
Indeed character invariance kills nonzero XOR in any product moment. At each displacement the $n/2$ unordered pair products are balanced, and affine symmetry is transitive on distinct pairs of these pairs. The off-diagonal pair moment is therefore $-1/(n/2-1)$. Different displacements are uncorrelated.

We prove $\mathbb EF^4=O(\|A\|_F^4)$. This suffices since Hölder gives $\mathbb E|F|\ge(\mathbb EF^2)^{3/2}/(\mathbb EF^4)^{1/2}$ for nonzero $A$. The expected negative part is half that, so Cauchy–Schwarz gives constant probability of $F<0$. For $A=0$ equality holds identically. Intersect with the preceding linear event.

### Short configurations

For $p\le8$ distinct labels with augmented binary rank $r$ (rank of $(1,x)$), their product moment is $O(n^{p/2-r})$. By affine invariance, average over a random affine embedding of this pattern for a fixed bent word. First take the images of $r$ affine basis points independently uniformly. The labels are fixed binary combinations of these with coefficient matrix of rank $r$. Fourier inversion leaves $n^{p-r}$ tuples of frequencies after averaging, each contributing magnitude $n^{-p/2}$. To impose affine independence, expand the product of exclusions of the bounded list of nonzero affine dependencies of basis images. A system of extra rank $j$ costs $n^{-j}$ and leaves $r-j$ free points with coefficient matrix of rank $r-j$ because the original basis labels occur. This gives the same bound. The conditioning denominator tends to one.

For $p=8$ and zero XOR we need two improvements.

* At $r=4$ the pattern is an affine three-flat. Its moment is $O(1/n)$. Project the three directions to the second factor of the random split. Rank at most one has probability $O(M^{-2})$ by a union bound on two independent kernel directions. Rank three gives zero expectation over signs. At rank two the four pairs have the same nonzero displacement in the first factor. The product samples four signs without replacement from a balanced population of size $M$, by the uniform permutation. Its expectation is $3/((M-1)(M-3))$, by taking degree four in $(1-z^2)^{M/2}$ and dividing by $\binom M4$.
* At $r=5$ the moment is $O(n^{-2})$. The binary dependency space has dimension three and contains the all-ones vector. Each other nonzero relation has weight four since weights two and six are impossible. Two relations independent modulo ones divide the points into four cells of two, since their sum also has weight four. Every union of two cells is a relation. Thus the four pairs have a common displacement $e$, and their four images modulo $e$ are affinely independent by the rank. For fixed $e$, average the balanced derivative $q_x q_{x+e}$ on four distinct quotient points. Its product average is $3/((n/2-1)(n/2-3))$. A fraction $1/(n/2-3)$ are dependent and lift to three-flats, whose expected product is $O(1/n)$. The independent configurations have the same expectation by affine invariance (lift affine changes of the quotient). Subtracting gives the claim.

### Summing the weights

Normalize $\|A\|_F=1$. Classify the four edges in the fourth power by coincidences of endpoints. There are boundedly many multigraph patterns. Only the $p$ odd-degree vertices remain in the sign moment. Decompose the edges into closed trails and paths pairing odd vertices by the Euler trail construction. For absolute weights use the entrywise absolute matrix $B=|A|$. Drop all coincidence and distinctness constraints on internal vertices, giving a factor $\operatorname{tr} B^l\le1$ per closed trail of length $l\ge2$ and a kernel $B^l$ of Frobenius norm at most one per path. This handles $p=0$. Nonzero XOR vanishes, excluding $p=2$.

Fix the binary dependency pattern of the odd endpoints. Split the paired endpoints into two groups of whole paths, of augmented ranks $a,b$. Given the first group there are at most $n^{r-a}$ assignments of the rest, by extending a basis, and conversely $n^{r-b}$. Cauchy–Schwarz on the two products of path kernels bounds the total absolute weight by $n^{r-(a+b)/2}$, since within either group the unrestricted sum of squared products is at most one.

* At $p=4$ the rank is three and the two groups have ranks two each. At $p=6$ the rank is five, since another relation would imply a weight-two relation. One path versus two gives ranks two and four. These costs cancel the short-configuration bound.
* At $p=8$ split two paths versus two. Both ranks are at least three, enough at $r=4,5$ by the two improvements. For $r=7$ every four are independent. For $r=6$ the only dependent four-sets form a complementary pair, since the dependency space has dimension two and contains ones. Choose a different one of the three path partitions. Thus $a=b=4$ in these last two cases.

This proves the fourth moment bound.

## Scope

For example a score constant on each XOR displacement always equals its trace. In contrast the two scores $2q_0 q_1$ and $-2q_0 q_1$ cannot both be nonpositive. The theorem is for one scalar score, which can include any fixed weighted sum of squared linear responses. Apply it to the diffuse banks in [the test theorem](bent.md) or to all XOR translates of all supplied rows, with the score on the designated generator. One can include the original $n$ tests at their own sharper threshold as well by intersecting two events of failure $o(1)$. For a trace-zero score and tests scaled to norm at most one and peak at most $n^{-1/2+1/256}$, dividing the mask by $\sqrt{2\ln(4J)}$ gives a boxed direction of squared length $n/(2\ln(4J))$.

Independent signs already give useful random directions. The additional constraint here is exact optimal Walsh peak. The proof gives a structured distribution, no cheap deterministic selection or certification from scalar entries. It does not cover concentrated test banks or settle HS.
