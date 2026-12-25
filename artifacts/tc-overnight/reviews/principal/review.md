# Independent review of the principal-angle budget laws

**Verdict.** The pinned proofs support (1), its stronger version with $cq_j$, the stated sharp deterministic and randomized laws, and the hyperplane obstruction. The supplied verification reproduced exactly. I found no missing hypothesis that changes these results.

The model fixes the products with operator norms at most one. It grants a common orthogonal left map, separate orthogonal right maps and a shared gauge as free side information. It requires adjacent ternary rounding without overload, a shared weight decode and unbiased products, conditionally on the axes when randomized. The deterministic formula is proved when all nonzero folded angles agree, the principal planes reduce both Grams with their respective minimum positive singular values, and the Grams commute on the remainder. The randomized formula allows unequal angles with the same structural assumptions. Neither formula settles unrestricted rate versus distortion, the cost of communicating the transforms, or the general deterministic problem with unequal folded angles.

## Evidence revision

All paths in this table are relative to `artifacts/tc-overnight/shared/theory/`.

| File | SHA-256 |
| --- | --- |
| `principal-angles.md` | `50cdb619eedd793f5bd60b3ec9319e25dcbc32884952280cdf022e44e5799cbb` |
| `compression-obstruction.md` | `3bd8302eb75d3faed0103bf88ee9767a1302b82ba10a2ab5dfa69fa4773ddfa0` |
| `nuclear-axes.md` | `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f` |
| `verify.py` | `d451e7c3d7fcf0451fd4f62a2b9ca0f80021a0c09718c8b3351d5ff9e834b1b7` |
| `verify.txt` | `93d1c7f76bf26cbdb168015b95e5e8986888a8c5da50fd8d9721ede97d09d266` |

## Audit of the lower bound

1. **Integer outputs and polar decomposition.** For each entry of the decoded product, $\mathbb E Z^2\ge |\mathbb E Z|$. Product unbiasedness therefore bounds $D_t-N_t$ below by the entrywise norm excess over the nuclear norm. Dividing by $s_t>0$ normalizes the least nonzero singular value to one. In the thin SVD of $M=T_t/s_t$, replacing the singular values by ones gives the polar matrix $Y$. Both $Y^\top Y$ and $YY^\top$ are projections. For corresponding columns $x,y$, the squared norm $q$ of $y$ is at most one and $\langle x,y\rangle\ge q$. Summing $q$ gives the rank. Summing $\Delta=\|x\|_1-\langle x,y\rangle$ gives exactly the normalized norm excess. Clipping $\Delta$ at $d$ can only decrease it. This proves the first inequality of (1).

2. **Motion of subspaces.** The clipped sum $J_c$ counts eigenvalues of $W^\top P_TW$ inside $(\sin^2u,\cos^2u)$ integrated over $0<u<c$. Interlacing lowers each of the two upper-tail counts by zero or one upon deletion. Their difference changes by at most one, even at repeated eigenvalues. Along the principal-vector path, $W^\top W'=0$ and $\|W'\|_*$ equals the sum of the principal angles. The residual matrix $(I-WW^\top)P_TW$ has Gram matrix $K-K^2$ for $K=W^\top P_TW$. Hence after multiplication by $2h'(K)$ its operator norm is at most one with the stated derivative bound. Pairing with $W'$ bounds the trace derivative in magnitude by $\|W'\|_*$. Polynomial approximation of the derivative justifies the trace identity without differentiable eigenvectors. Smoothing the slopes in $\arcsin\sqrt\lambda$ and making them zero near both endpoints gives uniform approximation with that same derivative bound. Unmatched directions add only zero terms to $J_c$. Two coordinate subspaces have $J_c=0$, giving (3) by successive changes.

3. **Pivot selection.** A kept column satisfies $q>0$ and $\Delta=f(\beta)<f(cq)$. If $\|x\|_1/\|x\|_2\ge\sqrt2$, (5) gives $\Delta\ge\sqrt{2q}-q$. This is at least $q$ up to $q=1/2$ and at least $d$ thereafter. Both contradict $\Delta<f(cq)\le d$ since $f(cq)\le cq<q$. Thus one pivot exceeds the absolute sum of all other entries. With the notation of (6), $b\le e$ would give the same contradiction. Using $b>e$ gives $1/b-1\le\Delta/q<\ell$, hence $q>1/4$. The bound $f''\le-1$ sharpens the upper bound to $\ell-\ell^2/8<\sqrt3-1$. Thus $b^2>1/3$. Each polar row has squared norm at most one, so at most two columns share a pivot. Also $\Delta-f(\theta)\ge(1-\sqrt q)(\sqrt q-f(\theta))\ge0$, giving $\beta\ge\theta$. This proves (4) for a singleton and for pairs whose $q$ values sum to at most one.

4. **The remaining pair.** Write $Q=1+v^2$ and $T_0=\ell v^2$. It suffices that $\beta_1+\beta_2\ge\theta+T_0$ since $c\le\ell$. For $\theta\ge T_0$ this follows immediately. Otherwise $z=\tan\theta\le v$. The function $\sqrt B+z\sqrt{Q-B}$ is increasing on $[0,1]$ because $z^2 B\le Q-B$. This verifies the bound on $\|w\|_2$. Applying Hölder with exponents $3/2,3$ to $(q_j/w_j)^{2/3}w_j^{2/3}$ and minimizing the concave sum $\sum q_j^{2/3}$ at $(1,v^2)$ proves (7).

   For (8), the quadratic interpolating $k(x)=(1+x^{2/3})^{3/2}$ at zero and matching value and derivative at one has error $k'''(\xi)x(x-1)^2/6\ge0$ for $0<x<1$. The first Rolle step uses only continuity at zero. Differentiating the displayed $k''$ in the note verifies the sign. With $x=v^2$, this yields $K-Q\ge dx(3-x)$ and $K/Q\ge1+dx$. The ratio bound by $3/5$ follows from $2-3v+2v^2>0$ and $d>2/5$. The left side of (8) therefore has slope at least $(d/\ell)(1-x)$. For the right side the tangent and sine estimates give an upper bound $2d(2x-x^2)-(1-x)(\ell x-\theta)$. Subtracting this from $dx(3-x)+(d/\ell)(1-x)\theta$ leaves
   $$(1-d/\ell)(1-x)(\ell x-\theta)\ge0.$$
   Concavity of $f$ now gives $2f((\beta_1+\beta_2)/2)\ge\Delta_1+\Delta_2\ge2f((\theta+T_0)/2)$. Strict increase gives the desired pair inequality.

5. **Graph and clipping.** The selected block has unit diagonal and absolute off-diagonal column sums $a_j$ with $a_j+\|(B_0)_{:,j}\|_1=\tan\theta_j<1$. It is invertible by strict diagonal dominance of its transpose. Writing $M_Z=\max_j\|Z_{:,j}\|_1$, the graph equation at a maximizing column gives $(1-a_j)M_Z\le\|(B_0)_{:,j}\|_1<1-a_j$. Substitution at each column gives the claimed $\tan\theta_j$ bounds. The singular values of $Z$ are the tangents of the graph angles, with zeros padded. Jensen's inequality applied to the diagonal of $Z^\top Z$ has the required direction because $\arctan\sqrt u$ is concave and the squared entries of an orthogonal matrix are doubly stochastic. Combining this with (4) gives deletion plus rotation cost at most $\sum_j\min(cq_j,\beta_j)$. The empty choice has cost $cr$. Applying (3) proves the stronger clipped inequality. Integrating the ordinary clipped inequality against $-f''$ recovers $f$ since $f(0)=f'(\ell)=0$.

## Sharpness, accounting and limits

The shared gauge construction works also when $A$ is rank deficient. Lifts of the active axes and a scaled kernel basis are independent by application of $LA$. Kernel scaling shrinks only inactive input rows. One finite scale works for both tasks. The active rows are bounded by the operator norm assumption. The partial identity gives integer outputs with the required means and minimal entrywise second moments. Choosing task 2 singular axes first proves feasibility exactly at $b\ge N_2$. If a product vanishes, the same construction makes its loss zero while optimizing the other, with no division by a zero singular value.

On each reducing plane the singular directions are available in separate columns by private right rotation, even with repeated singular values. The principal vectors from both tasks span the plane inside $\operatorname{im} A$. Common eigenvectors on the commuting remainder can be chosen active first, then extended within $\operatorname{im} A$. The shortest arc modulo $\pi/2$ gives the two norm excesses in (2), including complementary directions and a tie at $\pi/4$. The two endpoints saturate the normalized linear bound, which remains valid after conditional expectation. Their mixture therefore attains the randomized optimum. For $F=0$ under the structural hypotheses the common eigenbasis attains both floors. The fixed two-bit format charges $2k(m+n_1+n_2)$ bits. A supplied pair of transform sets and one mode bit suffice for the mixture. This count assumes the free side information in the model and makes no minimality claim.

For equal positive folded angle $p$, use $c=p$ in (1). The two clipped totals sum to at least $hp$. For each total, concentration of mass at $p$ with at most one residual minimizes the concave cost. Any surplus can be removed by monotonicity. Thus the budget bounds the task 2 allocation by the inverse of $A_p$ and forces the complementary allocation on task 1. The branches join continuously and each increases strictly, including at $p=\ell$. Formula (2) achieves the lower bound by allocating whole planes and then a residual. For $h=0$ the structural hypotheses reduce to commuting Grams.

A useful boundary case is $H_1=\operatorname{diag}(1,1/4)$ with $H_2$ its $\pi/4$ rotation. The images coincide but $[H_1,H_2]_{12}=9/32$. Equality of the nuclear and entrywise norms forces at most one nonzero per row and column of each transformed product, since a dual witness of operator norm at most one needs a signed unit entry at every nonzero. This would diagonalize both Grams. Hence the zero folded sum alone cannot certify joint attainment. Whether mixing planes improves the deterministic family for distinct positive folded angles remains open here.

## Hyperplane obstruction

For a sorted centered column, consecutive centered steps have dispersion divided by norm equal to $\sqrt{nk(n-k)}$. Dispersion adds along the sorted decomposition. The triangle inequality gives the claimed minimum ratio. In length nine the pivot contributes $9A$ and the other entries have centered squared norm $1-9A^2/8=1-\alpha^2$. Projecting a coordinate onto the centered eight-space gives the stated second bound on $x$. The two squared comparisons for the refined column estimate have nonnegative differences
$$
224(\alpha-1/8)(3/4-\alpha),\qquad 14(1-\alpha)(4\alpha-3)
$$
on their respective intervals. The unsquared sides are nonnegative. The centered unit vector proportional to $(1,-1,0,\ldots,0)$ is tight at the join $\alpha=3/4$.

An unused row of $JU^\top$ exists even with tied pivots. Its squared norm is $8/9$ and each entry has magnitude at most $1/\sqrt2$ because some other entry of the same column is at least as large. The secant bound with threshold $\sqrt2/12$ forces total positive excess at least $2\sqrt2/3$. Summing the refined dispersion estimates gives $256\sqrt2/5>72$. This sum is exactly the total of the 36 compressed norms. Expectation preserves the contradiction for a common random rotation. Padding with additional unit coordinates forces signed coordinate images under pointwise domination. The four-row example works by decomposing any centered vector into differences with no cancellation. Finally the matrix $D$ of the 36 differences satisfies $DD^\top=9I-\mathbf1\mathbf1^\top$. Hence $D/3$ has eight unit singular values. Right rotation can put those columns on orthogonal directions with the remaining columns zero. This counterexample rules out universal pointwise compression. It does not show a separation in optimal product losses.

## Reproduction and independent tests

I used Python 3.11.15 and its standard library. From this review directory, set `theory` to the path of the pinned theory directory and run the following in a shell with `pipefail`.

```sh
set -o pipefail
( cd "$theory" && python3.11 -B verify.py | diff -u verify.txt - )
python3.11 -B replay.py "$theory" | diff -u replay.txt -
```

Both diffs were empty. `replay.py` checks the five pins and the original replay before running independent tests. `verify.replayed.txt` is the original replay output, identical to `verify.txt`.

| Review artifact | SHA-256 |
| --- | --- |
| `replay.py` | `c74a9f4ad24d521f73f5aa012126aaf4aa6f1563c711024ba1b552694c9b0b99` |
| `replay.txt` | `01d0e44a61b2bf3b50e9ee5f53906274a76bbb9eecd37b1463cd6928c1a1be39` |
| `verify.replayed.txt` | `93d1c7f76bf26cbdb168015b95e5e8986888a8c5da50fd8d9721ede97d09d266` |

* Exact checks cover 910 sorted, nonzero, centered integer columns, five tight refinements, a different rational hyperplane basis with total 80 and 231 centered four-entry inputs.
* Five exact policies use $A=\operatorname{diag}(2,3,4,5,6,7,0)$ with nonzero kernel input rows, private right rotations, ranks four and three, and scales $1/2,2/3$. A common uniform draw is integrated over its exact rational intervals. The floors are $119/144$ and $319/576$. For the complementary-angle example the normalized excesses are $(14/65,46/65)$. Mixing endpoints with probability $23/26$ on the task 1 optimum gives $(6/65,46/65)$. Two further endpoints use unequal folded angles.
* Independent one-sided Jacobi rotations recover the principal angles from the subspaces. Tests cover 130 frame pairs and 1,860 threshold evaluations including repetitions, with seed 834013 and comparison tolerance $10^{-7}$. They check graph costs, deletion and rotation changes, the stronger clipped inequality and the integrated lower bound. A constructed pair has $0<\theta<T_0$ with a shared pivot. Another contains repeated folded angles, complementary angles, coincident lines, perpendicular lines and $\pi/4$.
* A four-plane enumeration over 13 equally spaced angles per plane checks 147 budgets at three values of $p$ including $\pi/4$, to tolerance $10^{-12}$. This checks the family (2) on a finite grid. The proof supplies the comparison against arbitrary axes.

These finite checks supplement the mathematical review. I did not use a formal prover or test a model with charged axes, clipping or biased products.
