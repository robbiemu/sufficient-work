# Testing all proposed labelings in a batch

The [seven-row threshold at order 8192](joint.md) exposes a gap in decoding by triples alone. The five anchors $144,3381,6565,7145,7961$ cannot tell rows 0 and 1 apart by triples. Including both labels in the panel still leaves their swap undetected. But the [full counts](local-counts.md) see 135 versus 127 pluses on the all-positive anchor block. Reading seven rows already supplies that information. How much work does it take to use it?

**Batch comparison.** Let the known binary template $D$ have $q$ rows and columns. Let the cost of constructing and applying a linear circuit for $D^\top$ be $S$. For a supplied binary panel of $k$ rows, we can check the full pattern histograms of $M\ge1$ candidate ordered label lists in
$$
              \widetilde O\big(S+q+M2^k\big)
$$
operations when $k=\operatorname{polylog} q$ and $M$ is polynomially bounded in $q$. Use the [indexed exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), including setup and decoding. This is an arithmetic bound with large registers. For Paley take $D$ to be the indicator of a plus. Its transpose applies by cyclic convolution.

## Comparing histograms without separate scans

Put $B=q+1$ and write a column pattern $v$ as $[v]=\sum_{r=0}^{k-1}2^r v_r$. Encode a histogram by
$$
                    H=\sum_{j=0}^{q-1}B^{[v(j)]}.
$$
It is less than $B^{2^k}$ and determines every count, since each count is at most $q$. Compute the observed value $H_*$ with $O(kq)$ operations using powers $B^{2^r}$ obtained by squaring.

For each candidate $i$ take a power $m_i\ge B^{2^k}$ of a different small prime. Set $P=\prod_i m_i$, $b_i=P/m_i$ and $W=\sum_i b_i$. Modulo $m_i$, all other cofactors vanish while $b_i$ is a unit. We need no inverse. At position $r$ of the candidate lists $a_i$, form
$$
        u_r = D^\top\left(\sum_i b_i e_{a_i(r)}\right).
$$
This costs one circuit call per position, even when candidates agree on some labels. Each output is an integer in $[0,W]$. Form the single integer
$$
   Z=\sum_{j=0}^{q-1}\prod_{r=0}^{k-1}
        \left(W+(B^{2^r}-1)u_{rj}\right)-W^k H_* .
$$
Modulo $m_i$ the $r$th factor reduces to $b_i$ times either $1$ or $B^{2^r}$ according to candidate $i$'s entry in column $j$. Thus
$$
                  Z\equiv b_i^k(H_i-H_*)\pmod{m_i}.
$$
The residue is zero exactly for a matching histogram. This is deterministic, without integer digit extraction or a probability of false matches.

Use the prime sieve and remainder tree of [Exact block powers by Chinese remaindering](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex). Square each prime until the bound is met. Each modulus has $O(2^k\log q+\log(2M))$ bits, giving $\widetilde O(M2^k)$ total bits. The cofactors use exact division. Since $|Z|< W^k B^{2^k}$ and $W\le MP$, the initial reduction of $|Z|$ by comparisons and doubling costs $\widetilde O(M2^k)$. At each tree level the sum of parent bit lengths is at most the total modulus length up to rounding. Passing a remainder to both children costs linear work in the parent length. The $O(\log(2M))$ levels preserve the bound. Building the vectors and evaluating the products costs $O(k(q+M))$ besides the circuit calls. This proves the estimate.

## What slow growth would buy

Assume an exact known Paley word of prime size $q\equiv3\bmod4$, marked border, both axis permutations hidden and arbitrary sign changes before dephasing. Suppose a known $4\le k\le q$ of polylogarithmic size guarantees that **full** column pattern counts identify every ordered $k$-panel up to square-affine symmetry. Define $r_s$ as in [the local search](local-counts.md), put $L=r_2$, $\rho=r_3$, and set
$$
                    A=2L\prod_{s=3}^{k-1} r_s .
$$
Use the [triple decoder](decoder.md) through length $k$, retaining every surviving candidate. The initial two orientations and first lists give at most $2L$ triples. Each prefix of length $s$ has at most $r_s$ children even if the prefix is wrong. Thus there are at most $A$ prefixes at any level since $r_s\ge1$. Preparing the filtered lists costs $\widetilde O(q+L^2)=\widetilde O(q)$ by the first-list bound. Extending each prefix tries at most $\rho$ labels. Apply the batch comparison to the survivors. Exactly one normalized assignment passes. The total cost is
$$
              \widetilde O\big(q+ A(\rho+2^k)\big)
$$
whenever the second term is polynomially bounded. The parameters bound the computation and need not be measured by the algorithm. When this cost is near-linear, [deterministic completion](completion.md) and the [sign-circuit theorem](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) give the HS mask for the family in $\widetilde O(md)$, including the border and both permutations. Indeed the full identification hypothesis makes the extension profiles injective after $k-2$ aligned anchors.

Two sufficient growth regimes illustrate the distinction between panel size and branching.

* If $k=O(\log\log q)$ and $\rho=\operatorname{polylog} q$, then $2^k$ is polylogarithmic and $\prod r_s\le \rho^{k-3}=\exp(O((\log\log q)^2))=q^{o(1)}$. The first-list bound gives $A(\rho+2^k)\le q^{1/2+o(1)}$. The same conclusion holds for constant $k$ and $\rho=q^{o(1)}$.
* If $\rho\le C$ for a constant $C\ge1$, even $k\le\log_2(q)/(2\log_2(2C))$ suffices since $(2C)^k\le\sqrt q$. A separate bound on the later $r_s$ can improve this sufficient condition.

Neither regime follows from three finite thresholds. In particular a small full-panel threshold alone gives no estimate here for the number of candidate labels surviving triple tests.

## Exact fixtures

Run `python3 -B artifacts/h-paley/batch.py`. The [replay](batch.py) shuffles columns with fixed seeds. It uses direct sparse sums for the transpose, exact integer remainders instead of the tree, and checks every decision against a separate full-pattern counter. Each example gives two candidates by triples. In the order shown, the full histogram retains one, two, two and one. The two genuine ties test that the comparison does not silently select one labeling. The Python replay tests the identities and decisions. It is not a timing of the asymptotic algorithm.
