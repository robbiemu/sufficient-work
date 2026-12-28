# What a positive semidefinite relaxation loses

In the [fixed ternary model](README.md#contract-and-general-reduction) all stochastic choices can have exactly the advertised means and second moments one at a time. Replacing their joint law by a feasible Gram of signs loses cycle information. This section quantifies that loss in the two product budgets. No spectral claim here uses the unverified results of any new preprint.

## Four fair choices

There is a small example using only three inner channels. Set
$$
 A=\begin{pmatrix}1/2&-1&-1\\-1&1/2&-1\end{pmatrix},\qquad
 B=\begin{pmatrix}1&1\\1&-1\\1/2&1/2\end{pmatrix}.
$$
Give each task one column. The targets are $(-1,-1)^\top$ and $(1,-2)^\top$. With the two errors in each factor written as fair signs $X_i/2,Y_j/2$, the four errors are $(M_{ij}X_i-Y_j)/2$ with
$$
                     M=\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$
The product means are exact. Every draw violates an odd number of the four relations. Choose the one violation in either column and propagate signs round the remaining path. Simultaneously negate all the signs with probability one half. Mixing these laws shows that $b<0$ is infeasible and that $D_1^*(b)=(1-b)_+$ otherwise. The [enumeration](check.txt) gives the four deterministic cost pairs, each with multiplicity four among sixteen outcomes.

Charge all $2(2\cdot3+3\cdot2)=24$ bits. A separate decoder with all eight deterministic values preinstalled and only the four varying two-point alphabets costs four bits. It presupposes this frozen pattern. There is no instance-dependent side channel in the 24-bit comparison.

For a Gram relaxation let each sign have a unit vector, replacing $\mathbb E X_iY_j$ by its two vectors' dot product. Fairness can be imposed by a common constant vector orthogonal to them. Every actual joint law yields such a Gram by using the signs as functions on the sample space. Orthogonal weight vectors and their normalized sum and difference as input vectors give both losses $1-1/\sqrt2$. Their sum is less than one, so no coupling attains them. The exact [shared-law program](../../tc-overnight/shared/theory/shared-correlated.md) still gives the correct answer.

## Every budget on a negative cycle

Use any single frustrated cycle of [the signed support construction](README.md), meaning that the product of the required signs is negative. Adopt scalar marginals with arbitrary joint law. There are $p$ task-one edges and $q$ task-two edges. If both tasks occur, each count is even and at least two. The exact coupling curve remains $(1-b)_+$ for $b\ge0$. The Gram relaxation gives
$$
 D_1^{\rm Gram}(b)=p\sin^2\!\left(\frac{\pi-\theta(b)}{2p}\right),
 \qquad
 \theta(b)=
 \begin{cases}
 2q\arcsin\sqrt{b/q}&0\le b<q\sin^2(\pi/(2q)),\\
 \pi&b\ge q\sin^2(\pi/(2q)).
 \end{cases}
$$
A negative ceiling is infeasible in both models.

Traverse the cycle, flipping the current vector by the running product of required signs. The path of unit vectors starts and ends at antipodes. Its successive angles $\delta_e$ lie in $[0,\pi]$, sum to at least $\pi$ by the spherical triangle inequality and cost $\sin^2(\delta_e/2)$ on the corresponding edge. Reducing any surplus in the sum only helps. Every list summing to $\pi$ can be realized on a single semicircle, undoing the flips at the end. At fixed angle sums per task, equal angles within a task are optimal. Indeed for two angles $x,y$ with $x+y\le\pi$,
$$
 \cos x+\cos y=2\cos((x+y)/2)\cos((x-y)/2)\le2\cos((x+y)/2).
$$
Averaging the largest and smallest angles repeatedly gives the equal list by continuity, since each step decreases the sum of squared deviations by half the squared range. The task-two budget allows at most $\theta(b)$ total angle there. Taking that amount proves the formula. Monochrome negative cycles have minimum cost $\ell\sin^2(\pi/(2\ell))$ entirely in their own task for length $\ell$.

The same construction works on a cactus. Each block can rotate its planar realization to the vector already assigned at an articulation vertex. A bridge or balanced cycle needs no angular cost. Thus the Gram frontier on a cactus is the sum of the individual block upper sets, or equivalently the minimum total first loss over allocations of the second budget. The [actual cactus frontier](README.md#two-all-budget-laws-with-different-input-assumptions) instead counts unavoidable integer violations before mixing.

On a cycle of length $2n$ the minimum total cost is one under a joint rounding law and
$$
                   n(1-\cos(\pi/(2n)))\le \pi^2/(8n)
$$
under the relaxation. The ratio is unbounded. This total-cost gap is the classical chained sign-correlation obstruction in quantization coordinates. The unit-vector optimum is consistent with [Wehner's chained CHSH bound](https://arxiv.org/abs/quant-ph/0510076). The [AIRR #6 pointer](https://airr.science/papers/ARR-2026-2FE1G6SMGE8G9A1J/) suggested testing sign correlations. Only the application to two shared products is at issue here. The derivation uses neither a volume estimate nor a claim about other correlation models.
