# Pairwise independent rounding still reaches the optimum

For the [shared-factor family](../dependence/README.md#family-and-theorem), the switch from two to three letters is exact. At the second nuclear floor, **every pair of scalar letters can be independent** while achieving the unrestricted first optimum. When both exterior ranks are deficient, requiring mutual independence of every triple forces a strictly higher infimum, even after optimizing every allowed transform. In the pairwise construction the shared weight has fully independent entries. Each individual private column does too. The dependence crosses the two factors.

[Plan](../../plans/two-wise.md) · [Exact checks](check.py) · [Transcript](check.txt) · [Companion converse](../dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction)

## Four letters at a zero

Take four pairwise independent indicators $A,B,C,D$ with positive success probabilities. Suppose the decoded entry $AB-CD$ must vanish almost surely. Apart from all four being constant one, this is possible **if and only if** all four probabilities equal one common $p\le1/3$.

Indeed either product succeeding forces all four successes. This event has probability $v=p_A p_B=p_C p_D$. Every other pair has joint probability at least $v$. For each cross pairing, the product of the two disjoint pair probabilities is exactly $v^2$ by pair independence, so both equal $v$. Thus all probabilities equal $p$. Outside the four-way success there is at most one success. This forces mass $p^2$ on all ones, $p-p^2$ on each singleton and $1-4p+3p^2$ on zero. These masses suffice exactly when nonnegative.

This local argument dictates how to split the scale. At $b=1/128$ taking magnitudes $1/8$ and $1/16$ is impossible for this zero. Taking both $\sqrt b=\sqrt2/16$ works. At equal magnitude .34 the empty-state probability would be negative. This is a local test on a cancellation of two products. Other gauges need not have that form.

## Glue all the edges without losing pair independence

Use $n,s,a,b,H,J$ from the [companion result](../dependence/README.md). Write $p=\sqrt b$, so $0<p<1/3$. Keep the top $s$ deterministic identity channels. Use $n-1$ further columns in the bottom block
$$
                       X_\ell=p(e_\ell-e_n),\quad \ell<n .
$$
The corresponding rows of the first private input are $p$ times the first $n-1$ rows of the edge incidence matrix. In the second input they vanish. This gives $XY=[C_1\ C_2]$ because the final incidence row is minus the sum of the others and $p^2=b$. The top private block remains $[aI_s\ J]$.

Use independent Bernoulli $p$ gates $G_i$ for the entries of magnitude $p$ in the **last** output row. Its signs are negative. Round all the other active weight entries independently of each other and of everything below. On an edge $ij$ avoiding $n$, the two nonzero private incidence entries have opposite signs. Their activation indicators $V_{ij,i},V_{ij,j}$ are as follows.

| Gates $G_i,G_j$ | Two indicators |
|---|---|
| Both one | Both one |
| Exactly one | Both zero |
| Both zero | Choose each singleton with probability $p/(1-p)$ and otherwise both zero |

Make these choices independently across edges conditional on the gates. Use the ordinary independent scalar law on all other private entries, including the one incidence entry at an edge containing $n$. The top input block and this last class are independent of the gates and all edge choices.

Every edge avoiding $n$ has the four-letter distribution above. Each of its two private indicators has conditional success probability $p$ given **either one** of its two gates. Thus any two indicators on distinct edges sharing a vertex are conditionally independent given its gate, with constant success probabilities. Edges without common vertices use disjoint randomness. This proves pair independence for all entries. It also gives mutual independence within each private row since all incident edges are independent conditionally on its one gate with the same product law. Signs and constant entries preserve independence. On an internal edge the two endpoint gates and the first private indicator are all active with probability $p^2$ instead of $p^3$.

In every realization, $G_i V_{ij,i}=G_j V_{ij,j}$, giving exact cancellation in the last row. At an edge containing $n$ only one term remains, with the right sign. Each of the first $n-1$ bottom coordinates uses just one product. Its expected activation is $p^2$. The top outputs copy their private entries. Thus every decoded product entry has the adjacent law of the target, including all zeros. This attains the [integer and simplex lower bounds](../dependence/README.md#geometry-at-the-endpoint) for both tasks. The rectangular lift and added directions paired with zeros in the companion proof apply with independent extra entries.

## Price and scope

The scalar payload remains $2k(s+n+2s)$ bits, 980 at $n=5,k=14$. The same weight draw serves both products. There is no mode index or decoder seed. The real axes are supplied free. At setup verify the ranks and shaped products, construct the gauge and form the prescribed centers. The sampler uses $O(n^2)$ draws and conditional tests in the core, plus any extra entries and the cost of transmitting and decoding all fields. At $b=1/128$ the private probabilities in this construction can be irrational. Ideal continuous uniforms suffice. A fair-bit implementation can compare successive binary intervals against these algebraic constants and terminates almost surely with finite expected bit count per draw. The construction does not promise a sure cap on encoder coins. If arbitrary dependence is allowed instead, the seven-bit common threshold in the companion note suffices for that core.

At and just above the second floor the attaining construction gives a strict advantage over three-wise independence for the deficient-rank class. Away from that endpoint it supplies a feasible pair. The best pairwise independent value at every interior budget remains a separate question. This is a constraint on the law of scalar draws in a particular model of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It is distinct from independence only between the two streams. Ordinary clipping or charging every real transform changes the problem.

## Replay

The checker enumerates all coupled states for the four nonfinal vertices at the original magnitude, at $1/16$ and at the feasibility boundary. It uses exact arithmetic in $\mathbb Q(\sqrt2)$ for all 120 pair tests per case, the failed triple and every zero sum. The other letters are independent by construction. From the project root use

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/two-wise
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
