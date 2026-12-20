# Every mask fails on a completion of one matched probe per row

The [two-panel example](panel-repair.md) fixes both a mask and a collection of proposed rows. Drop the proposed rows and keep all the probe replies. Then **every** mask fails on at least one completion of those replies, even among dephased copies of the original table. Here the completion may depend on the mask.

Let $A$ be a sign Hadamard of order $d\ge64$ with positive row and column zero. Observe $A[x,\phi(x)]$ for every $x$, where $\phi$ is a permutation fixing zero. The order-256 probe $x\mapsto x\mathbin{\mathrm{XOR}}16(x\bmod4)$ is such a permutation, being an involution. Fix a nonzero physical row $t$. Any balanced sign word $w$ satisfying $w_0=1$ and $w_{\phi(t)}=A[t,\phi(t)]$ can occur at $t$ after row and column permutations preserving these replies and both anchors.

First permute columns other than zero to put $w$ at row $t$. Let $J$ be the columns other than $0,\phi(t)$ and $R$ the rows other than $0,t$. Join each $j\in J$ to rows in $R$ whose sign in that column equals the requested reply at $\phi^{-1}(j)$. A perfect matching lets us permute those rows into the requested positions.

Each column has at least $d/2-2$ neighbors. Two columns together have at least $3d/4-2$ because every sign pair appears $d/4$ times by balance and orthogonality. This proves Hall's inequality for sets smaller than $d/2$. A set of at least $d/2$ columns misses at most one row. Two missed rows would agree on this set and at column zero, exceeding $d/2$ agreements. Thus all proper subsets satisfy Hall's inequality.

If one row is missed by the full set, swap two columns of $J$ with equal $w$ and opposite signs at that row. Such columns exist by the same pair counts on this row and $t$. This creates neighbors for the missed row. Every other row of $R$ previously had at least $d/2-2$ neighbors because it differed from the missed row on at least that many columns of $J$. Losing two cannot isolate it. The estimates for proper subsets still hold after the swap. Hall's theorem now gives the matching.

For the all-ones input take any mask $s$ and $L=\sqrt{2d\ln(4d)}$, the unnormalized [H1 threshold](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). If $A$ passes, $|\sum s_j|\le L$ by row zero. Impose the two specified signs on $s$ by at most two flips. Restore balance by flipping at most $L/2+2$ majority signs away from the two fixed positions. There are enough since the target count of each sign is $d/2$. Then
$$
 w\cdot s\ge d-L-8>L.
$$
Indeed $1-8/d$ increases while $2\sqrt{2\ln(4d)/d}$ decreases and the strict inequality holds at 64. At 256 the original imbalance is even and at most 58, so the score is at least 190. If $A$ already fails, it is itself a witness.

The proof only handles the specified permutation of observations. Even the earlier [fixed-batch lower bound](hidden.md) covers much larger probe budgets under its hypotheses. This argument explains the exact freedom left by the small example. It does not give a general adaptive lower bound.
