# Short rooted cycles from a local density bound

Let $G$ be a simple bipartite graph on $n$ nonisolated vertices with $m$ edges. Fix $0<\alpha<1$ and put $\rho=1-\alpha$. Suppose $m/n^{1+\alpha}$ exceeds a sufficiently large constant. There is a subgraph on $N$ vertices with minimum degree $d$ and $\beta=d/N^\alpha\gtrsim_\alpha m/n^{1+\alpha}$ with the following property.

Fix a directed edge $x\to y$ in the subgraph, and close it by a random walk from $y$ of length $t-1$, asking it to end at $x$. For **any** test on between one and eight internal positions of this walk, assume fixing all the other test positions allows at most $B$ vertices at each one. The test can depend arbitrarily on the directed edge and any fixed earlier configuration. The total transition weight of closing walks passing this test satisfies
$$
 \Pr_y(\text{end at }x\text{ and pass test})
       \lesssim_{\alpha,t}\frac{B}{N\,\beta^{1/(1-\alpha)}}.       \tag{1}
$$
This is an unconditional mass. For $\alpha=1/3$ it holds at every even $t\ge18$, and for $\alpha=1/4$ at every even $t\ge28$. A general sufficient condition on $t$ appears below.

### Extracting the subgraph

Maximize $e(S)/|S|^{1+\alpha}$ among nonempty vertex sets. Write $s=|S|$, $M=e(S)$. The vertices of degree above $CM/s$ within $S$ number at most $2s/C$. They meet fewer than half the edges if $C$ is sufficiently large in terms of $\alpha$. Otherwise include those vertices and a uniform sample of $\lceil s/C\rceil$ more from the rest. The sample plus high vertices spans in expectation at least $M/(2C)$ edges. By maximality it spans at most $(4/C)^{1+\alpha}M$, a contradiction. Here $s\ge C$ follows from $M/s^{1+\alpha}\ge m/n^{1+\alpha}$ large and $M\le s^2$.

Discard the high vertices, then repeatedly discard vertices of current degree below $M/(4s)$. More than $M/4$ edges remain, and all remaining degrees lie between $M/(4s)$ and $CM/s$. Hence $N\asymp_\alpha s$, $d\asymp_\alpha M/s$, and $\beta\gtrsim_\alpha m/n^{1+\alpha}$. We take $\beta\ge1$. Let $P$ be simple random walk here, $\pi$ its stationary distribution proportional to degree. All $\pi(x)\asymp_\alpha1/N$. For sets of masses $a=\pi(A)$, $b=\pi(B)$,
$$
 \langle 1_A,P1_B\rangle_\pi
      \le \min\{a,b,C_\alpha\min(a,b)^\alpha\max(a,b)\}.                \tag{2}
$$
Indeed if $|A|\le |B|$, take a uniform sample $T$ of $|A|$ vertices from $B$. The directed edges from $A$ to $T$ number at most $2e(A\cup T)\le2M(2|A|/s)^{1+\alpha}$. Taking expectations and multiplying by $|B|/|A|$ proves the bound. The other order is symmetric.

### Smoothing a point mass

For $f=P1_S$ with $u=\pi(S)>0$, put $T=\{f>C'u^{1-\rho}\}$. If $\pi(T)=v\ge u$, (2) bounds the average on $T$ by $C_\alpha u^\alpha=C_\alpha u^{1-\rho}$, impossible for large $C'$. Thus $v<u$, and $\int_T f^2\,d\pi\le\int_T f\,d\pi\lesssim_\alpha u^{1+\alpha}$. Off $T$ the integral of $f^2$ is at most $C'u^{2-\rho}$. As $1+\alpha=2-\rho$, this gives $\|P1_S\|_2\lesssim_\alpha u^{1-\rho/2}$.

If $F\ge0$ with mean one and $A=\|F\|_2$, layer cake and the triangle inequality give
$$
 \|PF\|_2 \lesssim_\alpha
       \int_0^\infty \min(1/z,A^2/z^2)^{1-\rho/2}\,dz
       \lesssim_\alpha A^\rho.
$$
Split the integral at $A^2$. By reversibility the densities $P^g(v,\cdot)/\pi(\cdot)$ evolve by $P$. Their initial squared norm at $g=1$ is $O_\alpha(N/d)$. Thus for any positive integer $g$,
$$
 \sup_v\sum_w P^g(v,w)^2
     \lesssim_\alpha N^{-1}(N/d)^{\rho^{g-1}}=:R_g.               \tag{3}
$$
The implicit constant can be taken independent of $g$ since the accumulated exponent of the norm inequality's constant is bounded by a geometric series. The same holds for columns by reversibility. By splitting a transition and applying Cauchy–Schwarz, or using $P(v,w)\le1/d$ for $g=1$,
$$
 \sup_{v,w}P^g(v,w)\lesssim_\alpha R_{\max(1,\lfloor g/2\rfloor)}. \tag{4}
$$

### Two ways to cut

The internal test positions together with the two fixed endpoints specify $s'\in[2,9]$ gaps of positive integer lengths $g_1,\ldots,g_{s'}$ summing to $t-1$. Sum out other internal vertices. What remains is a product of transitions $P^{g_i}$ summed over the test relation, with endpoints fixed. Set
$$
 k(g)=1-(1-\alpha)\rho^{g-1},\qquad
 \ell(g)=k(\max(1,\lfloor g/2\rfloor)).
$$

* On any two consecutive gaps $a,b$, bound both transitions by (4). Their shared vertex has at most $B$ options. Sum the two remaining open paths from the fixed ends, using reversibility at the terminal end. Their total unrestricted mass is bounded. This works also for a single internal position with both remaining paths empty. The resulting bound is a constant times $B R_{\max(1,\lfloor a/2\rfloor)}R_{\max(1,\lfloor b/2\rfloor)}$.
* On any two disjoint consecutive pairs of gaps $a,b$ and $c,d'$, apply Cauchy–Schwarz over tuples satisfying the test. In the first squared factor omit the two transitions of lengths $a,b$, square those of lengths $c,d'$ and leave all others once. In the second squared factor exchange the pairs. In the first sum the vertex between $a,b$ has at most $B$ choices. What remains is two open paths with two squared transition kernels. Row and column sums in (3) bound their mass by $O_{\alpha,t}(R_c R_{d'})$. Applying the same calculation in the second sum gives a bound of order $B(R_a R_b R_c R_{d'})^{1/2}$.

The first test for the exponents is $\ell(a)+\ell(b)\ge1$. The second is $k(a)+k(b)+k(c)+k(d')\ge2$. Either implies (1). Indeed the bound has the form $O_{\alpha,t}(B N^{-2}(N/d)^w)$ with $w\le1/(1-\alpha)$, and $d\le N$. These tests give a sufficient condition on $t$ for any $\alpha$. For instance if $\ell(\lceil(t-1)/9\rceil)+\alpha\ge1$, the first test suffices.

### Small arithmetic for the lengths

Suppose both tests fail for every possible choice. Since every gap has a neighbor, $\ell(g)+\alpha<1$ forces every gap to be at most $G=5$ for $\alpha=1/3$ or $G=9$ for $\alpha=1/4$. For $s'\le3$, the only possible case at the claimed lengths is three gaps all of length nine when $\alpha=1/4$, violating the first test.

For $4\le s'\le9$, pair consecutive gaps. If $s'$ is odd, omit the smallest odd-indexed gap using one-based indices, so that both portions pair completely. That omitted gap is at most $c=2$ or $4$ respectively. Otherwise the pairs in positions $(1,2)$ and $(3,4)$ each have $k$-sum at least $k(c+1)+k(1)\ge1$, contradicting the second test.

Write $m_0$ for the largest sum in the resulting at most four disjoint pairs. By concavity, among positive gaps bounded by $G$ the minimum $k$-sum at pair sum $z$ is
$$
 L(z)=k(\min(G,z-1))+k(\max(1,z-G)).
$$
Every other pair sum $z$ is at most $m_0$ and satisfies $L(z)+L(m_0)<2$. The table substitutes the two values of $\alpha$. The entries are the largest such $z$ or zero when none exists.

| $\alpha$ | $m_0$ | bound $D$ on every other sum |
|---|---|---|
| $1/3$ | $2,3$ | $m_0$ |
| | $4$ | $3$ |
| | $5,6$ | $2$ |
| | $7$ through $10$ | $0$ |
| $1/4$ | $2$ through $5$ | $m_0$ |
| | $6$ | $5$ |
| | $7$ through $9$ | $4$ |
| | $10$ | $3$ |
| | $11$ | $2$ |
| | $12$ through $18$ | $0$ |

There are at least two pairs here, so rows with $D=0$ are impossible. Hence $\sum_i g_i\le m_0+3D+c\le15$ or $25$ respectively, contradicting the prescribed lengths.

### A saving for tests of total arity eight

If every failure using eight internal positions is a fixed relation on these eight labels independent of the root edge, one can use a single length $16$ or $24$ respectively. In that case keep only witnesses on at most seven internal positions rooted, giving at most eight gaps. For witnesses involving eight internal positions, drop the root entirely and sum over eight cyclic gaps with total length $t$. The same inequalities apply to these gaps, with an extra $N$ from the unrestricted start of the open path. This $N$ replaces the sum over root edges in the argument below.

Indeed, with four through eight gaps the bound becomes $\max(m_0+3D,m_0+2D+c)$, according to parity, at most $13$ or $21$ respectively. If there are at most three gaps, either all lengths are at most $4$ or $7$ respectively, or a gap reaches $5$ or $8$ respectively. In the latter case each neighbor has length at most $3$ for both values of $\alpha$, by the first test. Thus at most $13$ or $21$ in these cases as well. All witnesses now contradict totals of at least $15$ or $23$ respectively.

### Use of the estimate

If each directed edge has a bounded list of local tests, the first edge removed on any closed walk can pick its own list at removal time. Validity of the old configuration with the two endpoints ensures any failure has at least one internal position. Multiply (1) by $P(x,y)$ and sum over directed edges and $t$ possible rotations. Since $\sum_{x,y}P(x,y)=N$, the total mass of walks with such a failure is $O_{\alpha,t}(B\beta^{-1/(1-\alpha)})$, with the number of tests absorbed in the constant. For even $t$, $\mathrm{tr}(P^t)\ge1$. Thus there must be a successful walk when $m/n$ exceeds a sufficiently large multiple of $n^\alpha B^{1-\alpha}$.

For a fixed ambient upper bound $n_0\ge n$, tests of budget $B=O(n_0^\sigma)$ with $0\le\sigma<1/h$ can use $\alpha=(1/h-\sigma)/(1-\sigma)$ and a sufficiently large fixed length. Then $n^\alpha B^{1-\alpha}=O(n_0^{1/h})$. This argument does not include the endpoint $\sigma=1/h$.

## Applying the estimate to the five projections

Use the [strengthened residual](rooted.md#the-strengthened-residual) with $h=k-4$. Here $N$ in the argument above is a vertex count. Write $N_{\rm mod}$ for the cutoff on modular degree, $\Psi$ for the sum of the degrees through that cutoff and $M$ for the earlier-set size budget. The full identification hypothesis is still needed for the decoder.

* With fixed $M,N_{\rm mod}$ require a cycle of length **16** in every projection pair at $h=3$, or **24** at $h=4$, iterating to stability. Any larger fixed even length works too. The same applies with polylogarithmic $M,N_{\rm mod}$.
* More generally write $n_0=\lceil C\sqrt q\log^{C}(2q)\rceil$ with $C$ large enough for the [first-list bound](../decoder.md#a-uniform-bound-on-the-first-lists) to give $n_0\ge2L$. For $\Psi(M+t)^7=\widetilde O(n_0^\sigma)$ with $0\le\sigma<1/h$ fixed, the formula above gives a sufficiently large constant length, again with iteration to stability. At $\sigma=0$ take the explicit short lengths. At the endpoint with polylogarithmic $M$ use the [logarithmic length proof](rooted.md#logarithmic-lengths).
* For fixed $M,N_{\rm mod}$ there is a [shorter pair of alternatives](light.md). One may require that one length from $\{8,10\}$ works at $h=3$, or from $\{8,22\}$ at $h=4$. One may impose this **together with** the single-length test, and likewise any fixed number of the valid tests.

Group the removed edges by failed test after checking stars first. Record the particular earlier set witnessing the failure at each deletion. All edges on a closed walk are still present at the first deletion among them. A successful walk for this first edge contradicts its recorded failure. For equality of labels or for modular equations group the tests by their exact set of internal time positions. There are boundedly many sets for fixed $t$. A union over all possible slot choices involving those positions and earlier labels gives $B=O_t((M+t)^7\Psi)$ at any one free position by the [pole bound](walks.md#a-walk-estimate). A failure using eight new positions uses two disjoint four-subsets entirely among those positions, so that this last family is independent of the root as required.

Apply the argument to each subgraph of the removed group. It has degeneracy $\widetilde O(q^{1/(2h)})$, so the [ownership proof](walks.md#why-existence-is-enough-for-the-algorithm) and [compatible-list improvement](incidence.md) apply with the remaining moments. At stability every surviving edge can extend **any** earlier separated set within the budget. This permits joining the cycles in a common frame. The bound does not assert that such families vanish.
