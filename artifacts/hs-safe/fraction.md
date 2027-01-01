# A few correct estimates can cost as much as all the sums

ChatGPT 6.3 Pro asked about **99% of the exact row sums**, with the algorithm choosing the erasures. Even much weaker reporting tasks have the same near-linear feasibility in deterministic scalar probes. This is a reduction between problems at different dyadic orders.

Let $P(t)$ be the optimal worst-case depth for all exact row sums of a labelled order-$t$ sign Hadamard. Let $R_{\rho,E}(n)$ ask for one real guess per row of which at least $\rho n$ must have absolute error at most $E$. Omissions are misses. The algorithm need not know which guesses succeed.

**Theorem.** Fix $0<\rho\le1$, $0<\epsilon\le1/2$. The following are equivalent with unrestricted computation between probes.

* Exact row sums cost $\widetilde O(t)$.
* Reporting any fixed positive fraction $\rho$ correctly to error $n^{1/2-\epsilon}$ costs $\widetilde O(n)$.
* Reporting 99% of the sums exactly, with the algorithm choosing which 1% to omit, costs $\widetilde O(n)$.

The same equivalence holds for any fixed constant error, including zero. Consequently a lower bound $\Omega(t^{1+\delta})$ on exact sums would imply $\widetilde\Omega(n^{1+\epsilon\delta})$ on the weak reporting problem along the corresponding widths, including exponent $1+\delta/2$ for 99% exact. The [unconditional bound](report.md) for weak reporting still permits near-linear work. This result does not supply a fast reporter.

## One call and one matching

Use $B$ independent unknown order-$t$ tables $A_b$ and public permutations of their output rows. At order $n=Bt$ make the reporting call on
$$
        M[(a,y),(b,j)] = W_B[a,b]\,A_b[\pi_b(y),j],
$$
with raw Walsh $W_B$. This is a sign Hadamard. Each read costs one private scalar probe. The output at $(a,y)$ is a Walsh sum over private row sums at positions $\pi_b(y)$. At every fixed transcript, including across calls with different permutations, the surviving private tables form a Cartesian product. The path specifies individual entries and all public choices are fixed by that path.

At the end of a call mark edge $(b,y)$ when the sum at $\pi_b(y)$ is still variable over the survivors. Take a maximal set of marked edges of degree at most one on each block and at most $h$ on each position, where
$$
                  h=\left\lceil 64(E+1)^2/\rho^2\right\rceil .
$$
Let $Y$ consist of positions of degree exactly $h$ in this packing.

For each matched block independently pick with equal probability one of two surviving tables differing in sum at its matched position. Fix all unmatched blocks. At $y\in Y$ condition on the choices of all blocks except its $h$ partners. Each of its $B$ outputs is then a constant plus a sum of $h$ independent fair signed numbers of modulus at least one, by even spacing of row sums.

The probability of landing in any fixed interval of radius $E$ is at most
$$
  (\lfloor E\rfloor+1)\binom h{\lfloor h/2\rfloor}2^{-h}
       \le 2(E+1)/\sqrt h\le \rho/2 .
$$
Indeed orient each summand positively and view the plus choices as a subset. Along an inclusion chain each step increases the sum by at least two. A uniform maximal chain contains each subset of size $j$ with probability $1/\binom hj$. Count hits along the chain and use the central binomial bound.

Every choice is compatible with the **same** guesses. Every completion must hit at least $\rho Bt$ coordinates. By expectation, allowing all coordinates elsewhere to hit,
$$
               |Y|\le t(1-\rho)/(1-\rho/2)\le(1-\rho/2)t.            \tag{1}
$$
By maximality every remaining variable row in an unmatched block lies over $Y$. At most $ht$ blocks are matched.

## Spread the unresolved rows

This uses the opposite layout to [putting uncertain outputs first](align.md#repeat-on-the-unresolved-rows). The mask transfer has a bound at **each** position. Here only the total number of correct answers is constrained. Balance the **fraction** of each problem still at risk.

Before a new call let $r_b$ be the remaining number of variable sums of block $b$ and $A$ the number of blocks with $r_b>0$. Start loads at zero for each call. For each such block place its $r_b$ rows at the $r_b$ currently least loaded distinct positions $y$, adding weight $1/r_b$ at each. Complete every permutation arbitrarily. The spread in loads stays at most one since equal increments at most one go to the lowest positions. Hence each load is at most $A/t+1$.

Write $r'_b$ for the counts after the call. They can only decrease. If $A\ge B/2$ and $B\ge8(h+1)t/\rho$, (1) gives
$$
 \sum_{b:r_b>0}\frac{r'_b}{r_b}
   \le ht+(1-\rho/2)t(A/t+1)
   \le (1-\rho/4)A.                                                   \tag{2}
$$
The first term allows every matched block to keep all of its uncertainty. The second pays only for loads at saturated positions. This avoids assuming that variable outputs within the same block can vary independently.

With $H_j=\sum_{i=1}^j1/i$ and $H_0=0$, the potential $\sum_b H_{r_b}$ starts at most $B H_t$ and drops by at least $\sum_{r_b>0}(1-r'_b/r_b)\ge\rho B/8$ on each such call. In at most $\lceil 8 H_t/\rho\rceil+1$ calls at least half the blocks are solved. All decisions about which rows vary can use exhaustive enumeration.

For each block use the remaining-depth adversary for the **exact** private problem. Some answer decreases its optimal remaining depth by at most one. Each solved block has paid at least $P(t)$. This gives
$$
       BP(t)/2\ \le\ (\lceil 8H_t/\rho\rceil+1)\,R_{\rho,E}(Bt).       \tag{3}
$$
For constant $E$ take $B$ a sufficiently large constant times $t$, rounded up to a power of two. For $E=n^{1/2-\epsilon}$ the size condition holds once $n^{2\epsilon}\ge C_\rho t^2$. Take $n$ dyadic of order $t^{1/\epsilon}$ with sufficiently large constant. This proves the nontrivial implications. The converses just report every sum. A charged-time reporter on the enlarged instance does not automatically yield one of comparable charged time on a single private instance.

## Examples and boundaries

With four inner positions, unresolved counts $4,2,2,1$ can have normalized loads
$$
  (1/4,1/4,1/4,1/4)\to(3/4,3/4,1/4,1/4)
  \to(3/4,3/4,3/4,3/4)\to(7/4,3/4,3/4,3/4).
$$
Consider exact guesses. For each of two positions pick a different block that can change its sum there. The two independent coins make each outer coordinate over either position correct with probability at most one half, conditioning on the other coin. The expected hit fraction is at most $3/4$. Thus 99% success excludes this pair of edges. Two variable positions in the **same** block need not supply two independent coins.

**Subset parity.** For [the negative-count bit](align.md#what-one-call-already-implies) on a prescribed half, repeat that half in each block, relabelling columns to the prescribed enlarged half. A Walsh minus sign adds just the known parity of the subset size. With any positive fraction of *named* correct replies, every reported position has all private bits fixed. For unmarked correctness $\rho>1/2$, use capacity $h=1$. Each packed position has hit probability at most $1/2$ by toggling its matched block. Thus $|Y|\le2(1-\rho)t$. Repeat (2) with gap $2\rho-1$ in place of $\rho/2$ and $B$ a sufficiently large constant times $t$. This gives the same near-linear equivalence to finding all those bits. Without a majority guarantee, guessing opposite answers on two public copies of each bit would already suffice on the repeated layout after correcting public offsets. This argument does not turn the parity task into exact integer products.

At error $C\sqrt n$ with $C>1$, guessing zero already hits fraction at least $1-C^{-2}$ by orthogonality. The proof gives no equivalence at arbitrary subpolynomial improvements over this scale. Nor does it fix target products if a reporting call gets to choose a new input sign word each time. The [exact-product consequence for HS](align.md) fixes its target by signed binary expansion.
