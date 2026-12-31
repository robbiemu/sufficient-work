# What interval replies alone cost

ChatGPT 6.3 Pro proposed the following round obstruction in [§3 of the independent assessment](../../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md). It matches the order of [the robust coded decoder](../hs-actions/code.md#getting-the-integers-from-coarse-tests) in their common error regime. It concerns the number of separately protected **batches of bits**, distinct from [rounds of matrix reads](rounds.md). We include a small extension to every dyadic order at least four.

## Interface

Each batch specifies arbitrary interval predicates on linear forms of $A\mathbf1$, including offsets. Thresholds and the number of predicates in the batch can depend on earlier replies. Allow corruption of up to a fixed fraction $0<\delta<1/2$ of each batch, with the obvious integer convention. The argument also applies if there are gray bands permitting one such fixed interval rule. The decoder is deterministic and must recover all sums exactly. It gets **no other access** to the table.

At order $d=2^k\ge4$ this requires $\Omega_\delta(\log d)$ batches. It suffices to use Walsh with the first column negated and then arbitrary row signs. The sums before choosing signs are $d-2,-2,\ldots,-2$, all nonzero. Thus all sign strings give distinct answers. Every permitted test on any subcube is an interval on an affine form of its free signs. At square dyadic orders one can instead use a regular sign Hadamard with independent row signs as in the assessment. One known column read in full trivially solves these examples under raw access.

## A step in the cube

On an $m$-cube a halfspace changes on at most $1/\sqrt m$ of uniform edges. Orient the axes for monotonicity. For the sign-valued indicator $h$, the sum of its influences is $\mathbb E h(x)\sum_i x_i$, by conditioning on all coordinates but one. Cauchy–Schwarz bounds this by $\sqrt m$. An interval costs at most twice that.

If $t$ uniform distinct coordinates are independently resampled, the interval disagreement probability is at most $2/\sqrt{\lfloor m/t\rfloor}$. Form a uniform ordered partition into blocks of size $t$ and a remainder. Choose independent fair baseline signs and independently mark each coordinate with probability $1/2$. Multiply the marked signs in each block by one common fair control sign for the block, independent across blocks. Conditional on partition, baselines and marks, flipping one uniform control is a cube edge for an interval on the controls. Unconditionally the initial string is uniform independently of the partition and marks. The flip toggles an independent fair subset of the chosen block, giving exactly the resampling law.

This already costs at least $\delta\sqrt d/2$ batches when all are fixed before any replies. A smaller list has an edge on which every batch changes in at most a $\delta$ fraction, by Markov and a union bound. The same transcript works for both endpoints.

## Surviving adaptive batches

Put $\alpha=(\delta/128)^2$. Suppose $T$ batches suffice with $d\ge(2/\alpha)^T$. Pad and extend any partial decision rules as needed, using dummy constant tests after termination. Start with the full cube $C_1$ of dimension $m_1=d$. At step $i$ let $F_i$ be the specified list. Choose a fresh uniform $s_i$ in $C_i$ and return $F_i(s_i)$. When $i<T$, retain a uniform $m_{i+1}=\lfloor\alpha m_i\rfloor$ of the free axes and freeze the others at $s_i$ to obtain $C_{i+1}$. At the last step take $s_{T+1}$ by flipping one uniform free axis of $s_T$. We have $m_T\ge1/\alpha$ by the factor-two allowance.

For $i\le j\le T$, consider the transition $s_j\to s_{j+1}$ measured in the **old** list $F_i$. Given the history before $s_i$, this pair has the uniform resampling law on $C_i$ with $t=m_{j+1}$, or the uniform edge law for $j=T$. Indeed the retained axes are chosen independently of the replies and the last assignment of each axis is fair and independent given those choices. This conditioning does not fix the later tests.

Call a change in more than a $\delta 2^{-l}$ fraction of the old list bad, $l=j-i+1$. By the step estimate and Markov its conditional probability is at most
$$
               p_l=2\sqrt2\,\alpha^{l/2}2^l/\delta .
$$
Use $m_{j+1}/m_i\le\alpha^l$ and $\lfloor x\rfloor\ge x/2$ for $x\ge1$. For the edge use $1/m_i\le\alpha^l$.

Let $G_j$ mean no bad transition through step $j$, with $G_{-1},G_0$ certain. The event $G_{i-2}$ is known before drawing $s_i$. Thus
$$
 \Pr(G_j)\ge\Pr(G_{j-1})-\sum_{i=1}^j p_{j-i+1}\Pr(G_{i-2}).
$$
Since $\sum_{l\ge1}2^l p_l=2\sqrt2/(32-\delta)<1/2$, induction gives $\Pr(G_j)\ge\Pr(G_{j-1})/2>0$. This step avoids assuming survival leaves the retained subcube uniform. Take a surviving path. For each $i$, summing the subsequent changes in $F_i$ by the triangle inequality shows that the recorded replies are legal both for $s_T$ and its distinct neighbor $s_{T+1}$. This contradicts exact recovery.

Run `python3 -B artifacts/hs-flags/intervals_check.py` for the finite distribution identities. With $m=4$ and exactly one axis flipped the final pair has 64 equally likely possibilities. Allowing the bit to be resampled instead would give positive mass to equality, which cannot give the final contradiction.
