# Learning under a partition at a reachable obstruction

A polylogarithmic positive index bound for the [gradient retry procedure](inertia.md) can already fail at the **second state**, for every choice of the first signs. The issue is that many small independent pieces each have some positive index. There is a way to tolerate them without knowing their locations. This gives another sufficient condition for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with charged acquisition.

## A large index after any first signing

Use Walsh at large dyadic $d$, and let $m=\lfloor\sqrt d\rfloor$. Choose $m$ disjoint four-element cosets $S_i$ of a fixed two-dimensional binary subspace of column labels. Choose another column outside all the cosets. For input $i$ take $1/\lambda$ on $S_i$, $\sqrt{1-4/\lambda^2}$ on the extra column, zero elsewhere, with $\lambda=\sqrt{2\ln(4md)}$. These are unit vectors. The extra coefficient is discarded by the [relative walk](converse.md#spending-the-products) since $\lambda\sqrt{1-4/\lambda^2}\ge2$. On the four remaining coordinates put $t=\tanh 1$.

Consider the original first procedure in the gradient argument with its one full direction at the first state. Initially $Q=0$ and every sign word $z$ is legal for the requested bank, since $4t/C<1$. The product tolerance ensures acceptance. There are no exceptional coordinates, so the direction is $2z$. For either orientation the next fractional state is $s=\pm2hz$ with $h$ the step size. Write $Z_i=\prod_{j\in S_i}z_j$.

For an off-diagonal entry $j,l$ inside $S_i$, multiplying $W_r$ by $c_j c_l$ cancels just those two factors in the product defining $W_r$. In the remaining expansion the constant term vanishes on averaging against the two different Walsh columns and the odd terms vanish on averaging orientations. The four columns in $S_i$ multiply to the constant one. The last term therefore contributes exactly
$(1-4h^2)^2 t^4\,4h^2 Z_i z_j z_l$
after averaging over $p,\sigma$. Likewise $W_r$ averages to $1+16h^4t^4 Z_i$. There are no off-block entries. Hence for $Q$ at this state,
$$
 Q_{S_i S_i}=\alpha Z_i (z_{S_i} z_{S_i}^\top-I_4),\qquad
 \alpha=\frac{(1-4h^2)^2 t^4\,4h^2}
              {C^2\sum_i(1+16h^4t^4 Z_i)} .
$$
Every block has a positive eigenvalue at least $\alpha\gg\theta=\epsilon/(4d)$, since $h^{-1}$ and $C$ are polylogarithmic. Thus $b(Q)\ge m$. Yet the sum of absolute entries is $12m\alpha=O(h^2/C^2)=o(\epsilon)$ and **any** next sign word has excess below the acceptance threshold. The large index costs no retries here.

## Even one input

Take $d=n^8$ for large dyadic $n$. On columns $0,1$ take $u_j=1/\lambda$, on $S=\{2,\ldots,n+1\}$ take $1/(\lambda n^3)$, and put the remaining norm on one extra column. The retained coefficients are $a=\tanh 1$ and $b=\tanh(n^{-3})$ on the two respective groups. Again every first choice is legal since $(2a+nb)/C<1$. Use the same first proposal and cancellation.

For $j\ne l$ in $S$, the surviving subsets of the remaining factors have even size at least two and binary sum $j\oplus l$. The two anchors alone give $(2h)^2 a^2 z_0z_1$ if $j\oplus l=1$, and zero otherwise. The magnitude of all terms containing a tiny coefficient is bounded by
$$
 (2h)^2(1+a)^2((1+b)^n-1)=O(h^2/n^2).
$$
Let $P$ permute the labels of $S$ by $j\mapsto j\oplus1$ and put $\bar W=\mathbb E_{p,\sigma}W_{p,\sigma}$. Then
$$
 Q_{SS}=\frac{(1-4h^2)^2 b^2 (2h)^2}{C^2\bar W}
           (a^2 z_0 z_1 P+E),\qquad \|E\|_{\rm op}=O(1/n)
$$
by row sums. Here $\bar W=1+O(h^2)$ by expanding the product and using $\sum_j |t_j|\le3$. The permutation has $n/2$ eigenvalues of each sign. Since $b^2 h^2/C^2\gg \epsilon/d$, this compression alone gives $b(Q)\ge n/2$. The notation $b(Q)$ here denotes the shifted index, separate from the small coefficient $b$. For all distinct $j,l$, the same cancellation bounds $|Q_{jl}|$ by $O(h^2 |t_jt_l|/C^2)$. Again every next sign word passes the excess comparison for sufficiently large $d$.

Both examples concern the **uncut first procedure** evaluating all affine tests. They make no assertion for a walk splitting off heavy coordinates in advance. These input banks are easy even by the triangle bound. They establish that a cap on the index throughout the original walk is too strong, even on a single easy input.

## A charged sufficient condition

Return to arbitrary banks and raw tables. Assume the ordinary loose selector and two directions of bounded products of [the first retry theorem](inertia.md#a-sufficient-condition-in-charged-time). Use the same normalized $Q,\theta,\epsilon$. Use a scan at bounded widths and omit empty groups. Let $R$ be a known positive polylogarithmic integer bound, $M=B(2+\sqrt R)$, and
$$
                  \eta=\epsilon/(100(R+1)M^2).
$$
At each reached state suppose the actual matrix can be written
$$
                Q=L+E,\qquad b(L)\le R                              \tag{1}
$$
with both terms symmetric, using the same shift $\theta$ as for $Q$. Suppose we can generate a list of polylogarithmically many partitions with polylogarithmically many groups each. For at least one partition require
$$
  \sum_J e_J\le\eta,\qquad
  e_J=\max_{x,y\in[-1,1]^J}|x^\top E_{JJ} y|.                         \tag{2}
$$
Allow $\widetilde O(md)$ work to generate the list, including observations. Neither the decomposition nor the good partition or the individual tolerances $e_J$ need be known. In particular the following special case is sufficient with **no list hypothesis**.
$$
          E_{jj}=0,\qquad \sum_{j,l}|E_{jl}|\le K
                  \quad\text{for a known polylogarithmic }K\ge1 .    \tag{3}
$$
Indeed take residue classes modulo each of the first $\lceil 2K\log_2(2d)/\eta\rceil$ primes in turn. Each ordered off-diagonal pair is retained at most $\log_2(2d)$ times. Average the entrywise bound on $e_J$ over primes. As in [the partition construction](partition.md#a-count-free-source-of-partitions), this takes $\widetilde O(d)$ time. One can alternatively charge probes alone with unrestricted computation if the access and list costs hold only in probes.

**Result.** These assumptions suffice for deterministic sharp HS at $\widetilde O(md)$ cost in the corresponding model. The procedure also works without knowing whether the hypothesis is met, provided one allows a reported failure at a state where the given partitions do not suffice.

Run the [gradient procedure](inertia.md#a-failed-proposal-buys-positive-index) independently on each group $J$ of a partition, keeping all weights global. Restrict bank vectors to $J$ by zero extension. Use a separate learned space inside each group. As there, each proposal $v$ is the projection of the new group signs off the learned space and is within $B\sqrt R$ of those signs. It has norm at most $\sqrt{|J|}$. Coordinates and projections against each affine test have absolute value at most $M$. Compute $g$ approximating $(Qv)_J$ to norm error $d^{-6}$ and put
$$
             \rho(v)=v^\top (g-\theta v).
$$
Keep proposing until $R+1$ trials have run or $\rho(v)\le0$. For each next proposal enlarge the learned space by $g-\theta v$ in this group. Return a proposal of **least** reported $\rho$ for the group. All reports differ from the true shifted scores by at most $a=d^{-11/2}$.

Claim that if (1) holds, the returned proposal obeys
$$
                      \rho(v)\le (R+1)(a+M^2 e_J).
$$
Otherwise all $R+1$ trials took place. The Gram of the proposals for the form $L-\theta I$ has off-diagonal entries bounded in absolute value by $a+M^2 e_J$, using orthogonality to prior computed vectors and (2)'s definition. Every diagonal exceeds $R$ times that bound. This gives a positive definite matrix, violating (1). The argument concerns a principal restriction. A positive space there is also positive in the ambient space by zero extension.

For a good partition the sum of reported shifted scores is thus at most $(R+1)(da+M^2\eta)<\epsilon/8$. Choose any partition passing this test. Even for a different decomposition or a different completion consistent with the observations, the **actual** sum of unshifted $v^\top Qv$ is at most
$$
                 \epsilon/8+da+\theta d<\epsilon/2 .
$$
Take one direction $2v$ per group and a unit direction at every coordinate with $|v_j|<1/2$ in its group. There are at most $4 B^2 R$ of these per group. Multiply all directions by the square root of the list length. This gives mean squares at least one on all coordinates and mean excess below $2\epsilon$, since the added directions have zero excess. A known polylogarithmic bound on these list lengths, projections and coordinate magnitudes fixes the global step size as in the first procedure. All calls including tests fit the budget.

The family of primes can also be used just after a failed unpartitioned trial at the same fixed state. Including that first trial's partition in the list does no harm. A useful unconditional alternative at a state is that failure of the entire prime list implies
$$
  \#\{\text{eigenvalues of }Q-E\text{ above }\theta\}>R
$$
for **every** symmetric zero-diagonal $E$ of entrywise absolute sum at most $K$. Such a failure concerns one sufficient method of selecting directions. It does not certify a high value of $D_X$.

## Examples of the criterion

* Both large-index cases above meet (3) at the displayed state with $L=0$. For the disjoint planes the entire walk has $\sum|Q_{jl}|\le4$ by the support size and the test norm bound. For the one-input example this sum is bounded by the square of $\|u\|_1=O(1)$. These last bounds do not need Walsh.
* In any state suppose $G=G_0+G_1$ with the centered part of $G_0$ having shifted index at most $R$, for example a diagonal plus a positive semidefinite matrix of rank $R$. If $G_1$ is a sum of terms $w_r a_r a_r^\top$ with $\sum w_r\|a_r\|_1^2\le K$, its off-diagonal part meets (3). The exceptional directions and the tests to charge this way can change completely at each state.

* In probes, allow $E$ with zero diagonal, $\|E\|_{\rm op}\le K/d$, and $\widetilde O(d)$ log many choices over the current remaining family, with $K$ polylogarithmic. Use [the random partition bound](partition.md#a-partition-insensitive-to-internal-signs) on $(I+dE/K)/2$ with $\alpha=\eta/(8K)$. Its estimate bounds the maximum absolute sum of within-group sign quadratics for $E$ by $\alpha K$. In one group the absolute quadratic maximum over the cube occurs on signs because the diagonal vanishes. Polarization bounds $e_J$ by twice this group maximum. The sum of the group maxima is at most twice the maximum absolute total, since the sign quadratics in each group have mean zero and the choices in different groups are independent. Thus (2) holds for some partition on the common list. Only the diffuse remainder needs a count bound. This version uses arbitrary computation to find the list.

**Open problem.** Can one get (2) on the states that matter, or pay directly for repeated violations? A bound on the number of positive directions alone would miss the two examples. Conversely there is no proof that an arbitrary failure has little sensitivity to a different direction list. The work to obtain even an ordinary loose signing and bounded products is still part of unrestricted HS.
