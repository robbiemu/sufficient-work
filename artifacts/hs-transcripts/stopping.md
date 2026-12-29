# Paying only for rows still at risk

For the [transcript question](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md), let every unread sign be free. This gives an outer approximation to the possible rows. We give a deterministic algorithm that **buys the certificate as it signs**, charging separately for the coordinates still needed at each output. It works on any sign table. The flat-input lower bound below explains why improving this to unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) requires more information about completions.

Put $u_i=x_i/\|x_i\|_2$, $w_{ij}=|u_{ij}|$ for each nonzero bank member. Retain the original bank size $m$ in $\lambda=\sqrt{2\ln(4md)}$. Fix a common order of the physical coordinates. In member $i$ skip zeros, giving $n_i$ positions in this order. Index these locally in formulas for one member. The mask always uses the common physical coordinates.

For physical row $p$, after observing the first $k$ entries on this support and fixing the corresponding mask signs, put
$$
 c_{ipk}=\sum_{j\le k} A_{pj}u_{ij}s_j,\qquad R_{ik}=\sum_{j>k}w_{ij}.
$$
All remaining signs and completions pass this test if
$$
 |c_{ipk}|+R_{ik}\le\lambda. \tag{1}
$$
For free entries this is exact even for a fixed final mask. When (1) fails, choose the free entries to reinforce the current sum. A genuine Hadamard completion need not realize such a choice. To certify an upper bound one may forget other information.

## A profile computed from the bank alone

Take checkpoints $0=k_0<k_1<\cdots<k_b=n_i$ at powers of two and the final size, without duplication. Skip members already passing at zero. At each checkpoint $k<n_i$ choose any nonnegative tilt $a=a_{ik}$ before signing and use
$$
 P_{ik}=\min\left(1,\ 2e^{-a(\lambda-R_{ik})}\prod_{j\le k}\cosh(a w_{ij})\right).
$$
This bounds the probability of still failing (1) with independent fair mask signs. For $\lambda>R_{ik}$ and $k>0$, choosing $a=(\lambda-R_{ik})/\sum_{j\le k}w_{ij}^2$ gives at most the Gaussian bound $2\exp(-(\lambda-R_{ik})^2/(2\sum_{j\le k}w_{ij}^2))$. The product can be much smaller. Take the best of any tested tilts.

Put
$$
 C=d\sum_i\sum_{\ell<b}(k_{\ell+1}-k_\ell)P_{i,k_\ell}. \tag{2}
$$
The checkpoints may depend on $i$. A deterministic algorithm certifies the HS bound with **at most $3C$ scalar probes** and $O((md+C)\log(2d))$ work in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) given the order and a constant number of candidate tilts per checkpoint. This includes computing (2). With $C=0$ return all positive signs. One can minimize (2) over a short list of orders, paying for each evaluation.

## The potential

Each remaining row and member starts live. Charge one unit whenever a live pair uses the next nonzero coordinate. This upper-bounds probes even if two members request the same sign. A pair that passes (1) at a checkpoint retires immediately.

For a checkpoint $k$ still ahead of this pair, reserve its next block length times the following forecast after $j\le k$ coordinates.
$$
 \begin{cases}
 1 &\text{if the minimum in }P_{ik}\text{ chose }1,\\
 2e^{-a(\lambda-R_{ik})}\cosh(a c_{ipj})
          \prod_{j<h\le k}\cosh(a w_{ih}) &\text{otherwise.}
 \end{cases} \tag{3}
$$
At $k$, this forecast is at least one if the pair must continue. At zero charge the first block directly. At each subsequent checkpoint replace the corresponding reserve by the cost of the next block if continuing. On retirement drop that reserve and every later one. These replacements never increase the total. The sum of paid costs, including any prepaid unfinished blocks, and outstanding reserves starts at $C$.

Separately protect final feasibility for every live pair by
$$
 F_{ipj}=2e^{-\lambda^2}\cosh(\lambda c_{ipj})
             \prod_{j<h\le n_i}\cosh(\lambda w_{ih}).
$$
Its sum starts at most $1/2$ since $\cosh z\le e^{z^2/2}$ and $\|u_i\|_2=1$. A terminal failure contributes more than one. Drop this term only on a pass.

Use the sum of the feasibility terms plus the cost account divided by $4C$. At each physical coordinate probe just the live entries needed there. For either form of (3) and for $F$, the mean after proposing the two signs equals the old value by the addition formula for $\cosh$. This holds separately for every pair and requires no independence between their choices. Select the sign with smaller sum before checkpoint replacements. The potential never exceeds $3/4$. Thus every test passes, and actual cost is at most $3C$. The induction uses only observations along this path.

Store active row lists per member with constant-time deletion and the lists of members using each physical coordinate. Update the total by differences, ignoring unchanged terms. Initialize products by a forward pass and remove a factor by division when its position is reached. There are $O(\log(2d))$ forecasts per pair. Iteration and update counts are covered by (2) and the initial $md$ terms. All indices are ordinary small integers. No operation on a completion set occurs.

## Equal magnitudes, sharp up to a constant on disjoint supports

For a member flat in magnitude on $n_i$ positions, put
$$
 h_i=\max(0,\lceil(n_i-\lambda\sqrt{n_i})/2\rceil).
$$
The exact stopping criterion is that each sign of the observed signed summands has appeared at least $h_i$ times. This applies also to arbitrary observation sets. A pair needs at least $2h_i$ observations in any certificate using free entries. Thus $2d\max_i h_i$ probes are necessary in this class, and $2d\sum_i h_i$ for disjoint supports.

Charge one probe per live pair per step. Replace all its cost forecasts by **twice the sum of its two remaining positive deficits**. While live, one or both are positive, so the average drop for the two choices is at least one. The sum of the paid cost and forecast therefore does not increase on average. The same combined potential with $C'=4d\sum_i h_i$ replacing $C$ gives at most $12d\sum_i h_i$ probes and $O(md+d\sum_i h_i)$ time. One may test whether to retire using (1), without evaluating a ceiling. To compute the scale $C'$ use ordinary binary searches in $[0,d]$ once per member. For $d=1$ everything passes without probes.

For one input with $n=\lfloor\lambda^2\rfloor+1$, all-positive signed summands would defeat an unchecked mask on the active support. Here $h=1$, so the algorithm needs only $O(d)$ work. In contrast the flat input on $d$ coordinates requires $d(d-\lambda\sqrt d)$ reads in this certificate class. This last limitation holds even on an actual Walsh table. It says nothing about proof systems exploiting the identities of a Hadamard. The [quadratic Gram obstruction](../kh-sprint-2026-12-19/h1/joint_gram.md) is a different result which covers a more powerful relaxation on particular tables.

## A dense example with linear work

Take $m=1$, $d=2^k$ large. Give $k$ coordinates weight one, the rest weight
$$
 b=\frac{\lambda\sqrt k-k+1}{d-k}>0.
$$
Write $N=\sqrt{k+(d-k)b^2}$. In raw units the available cancellation is
$$
 k+(d-k)b-\lambda N=1-\lambda(N-\sqrt k)=1-o(1).
$$
Consequently a row retires during the first $k$ coordinates precisely when both signs have appeared. At a live row after $j\ge1$ top coordinates replace (3) by the exact conditional expected number of remaining reads under fair signs, budgeting the **entire** tail for every survivor. This is
$$
 G_j=\sum_{a=0}^{k-j-1}2^{-a}+2^{j-k}(d-k).
$$
Indeed $G_k=d-k$ and $G_j=1+G_{j+1}/2$ for $1\le j<k$. At zero the forecast is $1+G_1<5$. Debit one unit for the next read, with immediate retirement on disagreement. At $k$ prepay the tail for each survivor. Use $F$ as above throughout. With $C'=5d$ replacing $C$ the same proof gives **at most $15d$ reads and linear time**, including computing the forecasts. Only constantly many physical rows reach the tail. Every row must be inspected at least once for a free-entry certificate.

A shorter rule uses **fewer than $5d$ probes on every sign table**. Make the first mask sign positive. At each further top coordinate read all surviving entries and choose the sign retaining fewer constant patterns, breaking ties positively. Each live row survives exactly one of the two choices. Thus fewer than $3d$ head probes leave at most two survivors. If none survive, fill the tail arbitrarily. Otherwise read the surviving tails. Group tail coordinates by agreement or disagreement of the two rows (duplicate a single survivor). In each group choose the mask sign to oppose the first row's running group sum. The absolute contribution per group on either row stays at most $b$. Thus both final absolute sums are at most $k+2b<\lambda N$ for large $k$. This proof works with nonuniform tail entries of the same total, replacing $b$ in the final test by their maximum. The forecast variant above is the one exercised by the general potential replay.

Why must the algorithm sometimes refine? Place the $k$ top coordinates on independent labels of a Walsh table. For **every** mask, two rows align perfectly up to global sign on these columns. Charging the full tail against the worst top sum would reject every mask. For the free-entry certificate each such row needs $\Omega(1/b)=\Omega(d/k)$ further signs, since each can reduce the worst peak by at most $2b$. The algorithm can pay for these exceptional rows. This example separates a single uniform error allowance from row-dependent adaptive work.

There can also be many genuinely different completions. On any given Hadamard execution the terminal transcript has at most $15d$ observed signs. Over the $d!$ row permutations of any one table some leaf contains at least $d!/2^{15d}$ distinct tables. These permutations alone would contribute identical row sets. One can instead take all $d!$ column permutations. At most $d^{1+\log_2 d}$ can give the same set of rows up to sign when the starting table is Walsh. Indeed each permuted coordinate character must be a signed character, so the permutation is an invertible affine map. Thus some leaf leaves $\exp(\Omega(d\log d))$ distinct projective row sets. Identifying even that set on this promise requires $\Omega(d\log d)$ worst-case probes.
