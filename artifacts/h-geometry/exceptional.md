# Arbitrary data on a set of blocks

Combine [the flat construction](blocks.md) with the [charged circuit selector](../../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md). Under the same grid and single-group assumption, allow a common set $E$ of $e$ column blocks with **arbitrary real entries in every bank vector**. On the other blocks assume $x_{i,b,v}=\gamma_{b,v}\beta_{i,b}$ with common signs $\gamma$. Put $\beta_{i,b}=0$ on $E$. As before $d=t^2$, $m\ge1$.

**Claim.** If
$$
 t\max_b\beta_{i,b}^2\le3\sum_b\beta_{i,b}^2 \tag{1}
$$
for every $i$, we can achieve the [HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) deterministically in $\widetilde O((m+e)d)$ time including all probes and preprocessing. This is near-linear in bank size for $e=O(m)$ or a polylogarithmic relaxation. In particular for $m\ge t$ we can take all blocks as exceptions and allow **arbitrary inputs** on this class of tables. The algorithm uses the repository's [exact-real cost convention](../kh-sprint-2026-12-19/h1/scan.md#statement), including unit-cost operations on long registers. It selects signs. Exact transforms for all inputs have a separate cost.

The exceptional set can be given or chosen to minimize $e$ under (1). Start with the set $S$ of all blocks passing the common-sign test. Test each block using the first nonzero bank vector there as a sign template after checking constant magnitude. A block of all zeros has an arbitrary template. If some $b\in S$ and $i$ have $t\beta_{i,b}^2>3\sum_{c\in S}\beta_{i,c}^2$, remove $b$. No feasible subset of $S$ can contain it, since the sum could only decrease. Repeat to get the unique largest retained set satisfying (1). The initial test and at most $t+1$ passes over $mt$ amplitudes cost $O(md)$. For example with $t=4$ and amplitudes $(5,1,1,1)$ and $(2,2,0,0)$, the first input forces out block 0, then the second forces out block 1. The rule need not optimize the more general test below.

## Fixed contributions and a short circuit

Normalize $u_i=x_i/\|x_i\|_2$ for nonzero inputs and take $u_i=0$ otherwise. Use the representative mask times $\gamma$ off $E$. Denote by $c_{ip}$ the resulting raw response from these fixed entries alone. With $y_b$ the class assigned to block $b$, the response in that class has magnitude
$$
 a_{ib}=t|\beta_{i,b}|/\|x_i\|_2
$$
for nonzero inputs and zero otherwise. Its sign follows from $\beta_{i,b}$ and comparing one entry of the row on that block with the same entry of its representative. The other blocks contribute zero. Thus $O(d)$ probes after discovery suffice to prepare the comparisons, and $O(md)$ operations give every $c_{ip}$. In particular
$$
 \rho_i^2=\frac1t\sum_b a_{ib}^2=\sum_{j\ \mathrm{fixed}}u_{ij}^2 .
$$

Construct a sign matrix $B$ equal to $A$ on the free columns and $+1$ elsewhere. For each free block read the strip of length $t$ on one representative of every class and one column of that block on every physical row. These determine that block. Multiply by taking $t$ length-$t$ inner products with the representative strips and distributing those answers with the recovered row signs. Sum the contributions over blocks and add the same sum of the fixed-coordinate arguments at every output. This gives a circuit of size $O((1+e)d)$ with the same preparation cost. We use zero input coefficients on the artificial columns. Orthogonality of $B$ is unnecessary.

## Paying for the fixed response

Put $\lambda=\sqrt{2\ln(4md)}$, $M=2md$. Define a positive initial weight for every $r=(i,p,\sigma)$ with $\sigma=\pm1$ by
$$
 q_r=\exp(\lambda\sigma c_{ip}-\lambda^2\rho_i^2/2),\qquad
 F_0=M^{-1}\sum_r q_r .
$$
For each input the average over $p,\sigma$ equals
$$
 e^{-\lambda^2\rho_i^2/2}\frac1t\sum_b\cosh(\lambda a_{ib}).
$$
Under (1) we have $\max_b a_{ib}^2\le3\rho_i^2$. For every integer $\ell\ge1$ the mean $2\ell$-th power is at most $3^{\ell-1}\rho_i^{2\ell}\le(2\ell-1)!!\,\rho_i^{2\ell}$. Comparing the two absolutely convergent power series gives $F_0\le1$. This includes zero inputs. One can use the directly computed condition $F_0\le4/3$ instead of (1).

Run the [scan walk, Section 3](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions) on $B$ with only the free part of each normalized input, **without renormalizing it**. Start at $W_r=q_r/(M F_0)$ and multiply these starting weights into the product invariant. To see that this change works, the derivative bounds use only the input norm upper bound one. Each step uses the current positive weights normalized by their sum for the direction inequality. The multiplicative Taylor bounds are rowwise and the survival term is unchanged. The total starting weight is still one. Consequently the same potential estimate gives $\sum W_r<1.5$ at termination, with
$$
 W_r \ge \frac{q_r}{M F_0}
 \prod_{j\ \mathrm{free}}(1+\sigma A_{pj}\,t_{ij}s_j),\qquad
 t_{ij}=\tanh(\lambda u_{ij})1_{\{|\lambda u_{ij}|<2\}} .
$$
The walk's dummy signs on fixed columns have no effect. Restore the prescribed mask there. For the resulting full raw response $z_{ip}$ the exponential bound on the free coordinates gives
$$
 e^{\lambda\sigma z_{ip}}
 \le e^{\lambda^2/2} M F_0 W_r
 < e^{\lambda^2/2}(2md)\,(4/3)(3/2)
 =e^{\lambda^2}.
$$
Here the squared norm on the free part is at most $1-\rho_i^2$. This proves the required peak. The starting weights only enter row operations and comparisons, so the [circuit accounting](../kh-sprint-2026-12-19/h1/circuit.md) is unchanged. This weighted modification has a written proof. The prior Lean theorem checks the original selector.

## Small example and limit

At $t=4$, make one block free. Let the other amplitudes be $1,1,0$. Then $4\le3(1+1)$ and the free block can be any real four-vector. If instead only one amplitude is nonzero, (1) fails. The fourth moment comparison itself can fail there, since the ratio of the fourth moment to the squared second moment is four. This does not force a peak violation at this small width.

Run `python3 -B artifacts/h-geometry/offsets.py`. With seed $20261228+t$, supplied class labels and representatives and a three-vector bank including a zero row, the test checks the fixed contributions, every circuit column, and the final peak inequalities. At $t=4$ with one free block the raw peaks were 10, 8 and 0. At $t=16$ with three free blocks the first input has squared norm 640. Its raw peak with positive free signs was 160, above the threshold $\sqrt{1280\ln(3072)}$. The signed bank gave peaks 52, 52 and 0. The test counts 1,952 table probes after the supplied information. It uses dense conditional expectations with 60-digit decimal arithmetic and independent integer peak checks. It does not execute the packed walk.

A bank with unrelated within-block shapes can force all $t$ blocks to be free. For $m=1$ this construction then pays $O(d^{3/2})$ up to logarithms. It leaves the small-bank question unresolved even on grids.
