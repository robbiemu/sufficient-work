# One shared permutation restores the exact threshold

Let $T$ be supplied by the first column of a real orthogonal circulant. Assume
$$
 |b_{pj}|=|d T_{pj}^2-1|\le\delta,\qquad \delta=1/1024.
$$
For any $m\ge1$ input vectors of length $d$, deterministic $\widetilde O(md)$ time in the [exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) suffices to choose a single permutation matrix $\Pi$ and a single sign diagonal $D_s$ such that for every $i$
$$
 \|T D_s \Pi x_i\|_\infty\le
 \left(\lambda-\frac1{4\lambda}\right)\frac{\|x_i\|_2}{\sqrt d},
 \qquad \lambda=\sqrt{2\ln(4md)}.
$$
The composite is exactly orthogonal. This applies eventually to [the conditional all-length construction](phase.md). Here the order of the columns can depend on the bank. [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) specifies a fixed supplied transform and only allows signs. For the slightly uneven entries here even [one input can need more freedom](fixed.md).

We will enforce [condition (2) of the selector](selector.md#a-second-data-dependent-criterion). The main device is to split the **input labels** into equal or almost equal groups. The squared differences of their mean weights pay for choosing which output slots will receive each group. These costs telescope regardless of which slots were chosen at earlier splits.

## Simultaneous two-way choices

Use $L=\lceil\log_2(8md)\rceil$, $\tau=2^{-16L}$. Here is the rounding step. Let $G$ and $U$ be rational matrices with $md$ rows and at most $d$ columns, given by linear circuits with known common denominators of polylogarithmic bit length. Assume
$$
 |G_{rj}|\le\alpha_{rj}\le1/8,\qquad U_{rj}=\alpha_{rj}^2,\qquad
 \sum_j U_{rj}\le L^2 .
$$
For nonnegative weights $W$ there is a deterministic sign choice $\rho$ with
$$
 \sum_r W_r e^{(G\rho)_r}\le e^{2\tau}\sum_r W_r e^{4\sum_j U_{rj}}. \tag{1}
$$
It costs $\widetilde O(md+S_G+S_U)$, counting circuit setup separately.

To prove (1), take $D$ from the [direction operation](balance.md#the-direction-operation) with $4md$ padded rows, and $\gamma=1/(128DL^3)$. Use just that operation, which scales with row count as explained in [the selector](selector.md#generate-a-direction-circuit-without-expanding-the-rows). Let $P_0$ be the sum on the right of (1) before the factor $e^{2\tau}$. For $P_0=0$ any signs work. Otherwise start at $z=0$ with potential
$$
 \sum_r H_r(z)+\frac{\tau P_0}{d}(1-\gamma^2/2)^{-t}\sum_j\sqrt{1-z_j^2},
 \qquad H_r(z)= W_r\exp\left((Gz)_r+4\sum_j U_{rj}(1-z_j^2)\right).
$$
Put $c_j=\min(1,(1-|z_j|)/\gamma)$ and move by $\pm\gamma(c_j\rho_j)_j$. Define
$$
 F_{rj}=(G_{rj}-8U_{rj}z_j)c_j,\qquad q_r=4\sum_j U_{rj}c_j^2.
$$
Then $\|F_{r,:}\|_2^2\le q_r\le4L^2$ since $8\alpha_{rj}\le1$. Use the direction operation on $F/(2L)$ with weights $H_r(z)e^{-\gamma^2q_r}$. Its circuit uses the two given maps and diagonal operations. The coordinates of $z$ remain multiples of $\gamma$.

The average new row term is $H_r(z)e^{-\gamma^2 q_r}\cosh(\gamma(F\rho)_r)$. The cosh argument has magnitude at most $2\gamma LD\le1$. Using $\cosh u\le1+u^2$ there, and $1+\gamma^2 q_r\le e^{\gamma^2q_r}$, the average increase is at most
$$
 \gamma^2 H_r(z)e^{-\gamma^2q_r}\big((F\rho)_r^2-q_r\big).
$$
The sum is nonpositive by the weighted direction bound. The square-root term has nonincreasing average by [the same two boundary cases](balance.md#finish-without-a-large-boundary-error). Always use the better orientation. After $128L/\gamma^2$ steps the sum of square roots is at most $d(1+\tau)e^{-64L}/\tau<\tau$. Rounding to nearest endpoints increases any linear form by at most $\tau$. Its remaining variance term is nonnegative, so $e^\tau(1+\tau)\le e^{2\tau}$ proves (1).

## The permutation

Use the weights $w_{ij}$ and reserve $A_i$ of [the selector](selector.md). Round $\min(w_{ij},1)$ and $b_{pj}$ toward zero to multiples of $\tau$, obtaining $u_{ij}$ and $\beta_{pj}$. Then
$$
 0\le u_{ij}\le1,\quad \sum_j u_{ij}^2\le A_i\le\lambda^2,\quad
 |\beta_{pj}|\le\delta,\quad \left|\sum_j\beta_{pj}\right|\le d\tau .
$$
The last inequality uses $\sum_j b_{pj}=0$. We arrange these **same labels for all banks** in the $d$ slots. Initially every slot holds the global mean of the vectors $u_{:,j}$. At a given level, each group of $n$ input labels owns $n$ slots, each holding the group's mean. Split non-singletons by input index into children of sizes $\lfloor n/2\rfloor,\lceil n/2\rceil$. If their means for input $i$ are $a_i,c_i$ and the left proportion is $t$, the slot value is $c_i+t(a_i-c_i)$. We round the fraction in each slot to zero or one, keeping the exact left count in each group. The final singleton slots specify $\Pi$.

For a level, first approximate each $t$ by multiples of $\tau$ in its slots, using floors and enough ceilings to preserve the integer sum. Each changes by at most $\tau$. For $k=16L,16L-1,\ldots,1$, pair the slots with odd numerators at denominator $2^k$ within each group. Their number is even. Increase one member by $2^{-k}$ and decrease the other by $2^{-k}$. Both orientations preserve the interval and permit the next denominator. Pair in slot index order. Round all groups at this bit position together.

For current slot values $v_{ij}$ track
$$
 S_{ip}=\frac12\sum_j \beta_{pj}v_{ij}.
$$
The increment for a pair of slots $j,j'$ in one group is a sign times
$$
 G_{(i,p),(j,j')}=\tfrac12\,2^{-k}(a_i-c_i)(\beta_{pj}-\beta_{pj'}).
$$
Use $\alpha_{(i,p),(j,j')}=2^{-k}\delta|a_i-c_i|$ in (1). Keep a spent amount $B_{ip}$ initially zero. For each choice add $4\sum_{\rm pairs}\alpha^2$ to it, even if some matrix entries are smaller than their bounds. With $W_{ip}=\exp(S_{ip}-B_{ip}^{\rm new})$ using the pre-move $S$, (1) says that $\sum_{i,p}\exp(S_{ip}-B_{ip})$ grows by at most the factor $e^{2\tau}$ at this step.

For one group the total charge for a fixed row across all bit positions is at most
$$
 4\delta^2(n/2)(a_i-c_i)^2\sum_{k\ge1}4^{-k}
 =\tfrac23\delta^2 n(a_i-c_i)^2.
$$
The increase in the sum of squared slot means at this split is $nt(1-t)(a_i-c_i)^2$, with $t(1-t)\ge2/9$. Telescoping down the tree gives $B_{ip}\le3\delta^2 A_i$. This bound also verifies $\sum U_{rj}\le L^2$ in every invocation, since $A_i\le\lambda^2\le2L$.

The rational circuits are short. For $G$, scatter the scaled pair inputs to their two slots with opposite signs, then convolve with the single rounded generator of $\beta$. For $U$ sum once per input and broadcast over the $d$ output positions. Each costs $\widetilde O(md)$ including setup. At one level all group sizes differ by at most one, so there are at most four positive child sizes. Their product times the grid denominator suffices for the child means. The extra scalings and squares have common denominators with $O(L)$ bits. The current $S$ can be updated or recomputed by convolution and all orientation tests include those charges. There are at most $L$ levels and $16L$ rounding calls per level.

## Transfer to the real inputs

Initially $S_{ip}\le d\tau/2$. The initial fraction approximation at each level costs at most $d\tau/2$ in this exponent. At the end restoring the two scalar grids for the clipped weights costs at most $d\tau$ per exponent. Restoring $w_{ij}$ above one costs at most $\delta A_i/2$ since $\sum_j(w_{ij}-1)_+\le A_i$. As
$$
 3\delta^2+\delta/2<1/384,
$$
the reserve in the selector absorbs all charges and the clipping cost. The left side of its condition (2), evaluated on $\Pi x_i$, is at most
$$
 \exp\big((L+3)d\tau+32L^2\tau\big)<5/4 .
$$
Apply that selector. Together the two algorithms meet the claimed cost and threshold. A transformed dot product is unchanged when both operands use the same $T D_s\Pi$.

For a four-slot example take one clipped vector $(1,1,0,0)$ before grid rounding. The starting means are all $1/2$. Split into two positive labels and two zero labels. The sum of squares rises from one to two, and there is no further charge from splitting either constant pair. If $\sin\theta=1/4096$, the circulant with first column $(1+\sin\theta,\cos\theta,1-\sin\theta,-\cos\theta)/2$ meets the hypothesis. Its eigenvalues are $1,\sin\theta-i\cos\theta,1,\sin\theta+i\cos\theta$. Which two slots receive the positive labels matters to individual rows. The increase of one used to pay for rounding is independent of that assignment.
