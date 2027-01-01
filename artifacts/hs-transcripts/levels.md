# A gap between input quantiles forces exact products

Consider arbitrary supplied raw sign Hadamards at dyadic width $d$. The input $u$ is fixed, real, of norm one. It can also be a single normalized member of a bank. Permit peak $\Lambda\ge1$ in raw units, including $\Lambda=\sqrt{2\ln(4md)}$ for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Sort the magnitudes $v_1\ge\cdots\ge v_d$. For any $1\le s\le d/2$ put
$$
        \xi=v_s-v_{d+1-s},\qquad G=s\xi/\Lambda .
$$
This measures how much a choice between two populations of physical positions can matter at the requested scale. All statements are about scalar probes including setup, with unrestricted computation between them.

* If $G$ grows without bound, reaching a transcript supporting **any one** mask at this peak on all compatible tables costs
$$
                \Omega\left(s\,\frac{\log^2 G}{\log\log G}\right)       \tag{1}
$$
worst-case deterministic probes. No repeated value, zero or arithmetic condition on the input is required.
* Suppose at every sufficiently large dyadic $d$ there is **one** such input with $s=\Omega(d)$ and $G\ge d^\gamma$ for a fixed $\gamma>0$. A deterministic $\widetilde O(d)$ depth bound on these inputs alone implies deterministic $\widetilde O(t)$ probes for **exact products with every polynomially bounded integer vector** on arbitrary supplied raw sign Hadamards at dyadic orders $t$.

For example $d/2$ entries $1$ and $d/2$ entries $1+d^{-1/2+\alpha}$ before normalization, with fixed $0<\alpha<1/2$, give $G=\Theta(d^\alpha/\Lambda)$. Both conclusions apply at the one-vector HS threshold.

## Replacing a pair of real levels

Let $0\le a<b$ with $b-a\ge\xi>0$. For any positive integer $t$ there are coprime integers $0\le a'<b'\le2t$ such that, for all integers $|k|,|\ell|\le2t$,
$$
       |ka+\ell b|\le \xi/(8t)\quad\Longrightarrow\quad ka'+\ell b'=0.
                                                                    \tag{2}
$$
Indeed two independent relations this close imply $b\le 4t\,\xi/(8t)=\xi/2$, by elimination with nonzero integer determinant. Any nonzero such pair has $k\ne0$ and $|\ell|<|k|$ with $k\ell\le0$, since $b-a\ge\xi$. Reduce $(|\ell|,|k|)$ by their gcd. If there is no nonzero relation use $(0,1)$.

Take $t$ actual magnitudes each within $\xi/(64t^2)$ of its assigned level $a$ or $b$. Consider two sign patterns on these entries. A difference between their sums on the integer replacements implies an absolute difference **greater than** $\xi/(16t)$ on the actual magnitudes. In fact (2) applies to the differences of the two sums of signs within each level, and the total perturbation is at most $2t\,\xi/(64t^2)$.

## Independent blocks under the same physical input

Take any dyadic $t$ with $1024t^3\le G$. Bin the largest $s$ and the smallest $s$ entries separately in intervals of length $\xi/(64t^2)$. Split each bin into groups of size $t$, discarding the remainder from grouping. On each side at most $(1+64t^2/\xi)t\le65t^3/\xi$ entries are discarded, since all magnitudes lie in $[0,1]$. Pair high and low groups to obtain $J\ge s/(2t)$ pairs. In each pair use an actual member of each group for the two centers in (2).

Use the [padded direct sum](universal-leaf.md#a-necessary-condition-even-for-very-loose-signing-from-scratch) with outer Walsh of order $d/(2t)$ and inner blocks of size $2t$. The $J$ paired groups fit because $2Jt\le d$. Each paired block is
$$
                      \begin{pmatrix} A_j&P\\ A_j&-P\end{pmatrix}
$$
with private arbitrary order-$t$ raw Hadamard $A_j$ and public $P=W_t$. All remaining positions fill public blocks. Each inner block is a raw Hadamard and multiplying the blocks along a fixed inner output coordinate by the outer Walsh gives a raw order-$d$ Hadamard by orthogonality.

For **any** $S_j\subseteq[t]$, place the high group on the private positions $S_j$ and the low group on the other private positions. The $t$ members left over fill the public half of this block. This is just a public permutation of the table columns. The original physical input stays fixed. Absorb the signs of its nonzero entries into the selected mask for the calculation. Each scalar observation costs at most one private probe. At any transcript in this family the surviving private tables form a Cartesian product.

Suppose a common mask exists. Fix one such mask. In block $j$ let $w_j$ have its resulting private signs and the replacement levels $b'_j$ on $S_j$, $a'_j$ elsewhere. Call a block variable if $A_jw_j$ varies over its survivors. For each such block some inner row has true range wider than $\xi/(16t)$ by (2), applying the two sign patterns from the mask times that physical row under two completions. At the outer all-positive row the private ranges of the true terms add, independently at each fixed inner row. Public contributions are fixed. Each sum of widths is at most $2\Lambda$. Summing over the $t$ inner rows in the top half bounds the number of variable blocks by
$$
                          32t^2\Lambda/\xi\le J/2.                      \tag{3}
$$

## Two uses of the fixed products

For (1), take $t=2^{8D}$ largest under the cutoff and let each $S_j$ have size $t/2$. Then $\log t=\Theta(\log G)$. Use the independent distributions of the [two-level product lemma](two-values.md). Among the $J$ blocks at least $L=\lceil J/2\rceil$ have their exact products fixed for the selected signing. In the probe model one can search all tables and masks, including when the strategy only reaches a feasible transcript.

For a specified collection of $L$ blocks, simulate all other blocks as independent auxiliary randomness. On any leaf with these $L$ products fixed, return their signs and products. Fill missing outputs arbitrarily elsewhere. By that lemma, with a sufficiently small absolute constant on the budget $Jt F(t)$, $F(t)=\log^2 t/\log\log t$, the probability of such a leaf is at most $2^{-\Omega(Jt\log t)}$. A union over at most $2^J$ collections leaves the same form of bound. Thus there is even a distribution on which reaching a robust leaf within a sufficiently small multiple of (1) has probability at most $2^{-\Omega(s\log G)}$. This statement concerns **common masks**. Success only on the realized matrix, with permission to err elsewhere on that leaf, is a different event.

For the second conclusion take an arbitrary large dyadic $t$ and take $d$ the least sufficiently large dyadic width with $d^\gamma\ge1024t^3$. Thus $\log d=O_\gamma(\log t)$. Let $q_j(S)$ be the optimal worst-case depth to choose signs and return the exact private product with the two replacement levels of block $j$ and high set $S$. Choose $S_j$ maximizing this depth separately for each block. These choices are available independently of the mask tree. Each block adversary answers to preserve its optimal remaining depth up to a decrement of one per private probe. This is possible by the definition of optimal depth. A block requiring positive remaining depth cannot have any single signing with fixed product.

Consequently by (3) the proposed depth $Q_d$ satisfies
$$
                  Q_d\ge (J/2)\min_j\max_S q_j(S).
$$
As $J=\Omega(d/t)$, **one** fixed pair of coprime replacement levels admits $\widetilde O(t)$ probes for every choice of $S$. Neither a good pair nor its decision trees need be found in charged near-linear time for this implication.

## Removing the signs even when both levels are odd

Fix this pair $a',b'$ and any order-$t$ table $A$. If $a'>0$ use modulus $q=b'\ge2$ and take $c$ inverse to $a'$ modulo $q$. For a desired indicator $v=1_H$, choose high set $[t]\setminus H$. The returned vector $w$ then has $cw$ congruent to the chosen signs on $H$ and zero off $H$. If $a'=0$, we have $b'=1$. Use $q=2$, $c=1$ and high set $H$ instead.

Choose a global sign $\sigma$ agreeing with at least half the signs on $H$, and let $H'$ contain the disagreements. Then
$$
                     1_H\equiv\sigma c w+2\,1_{H'}\pmod q .
$$
Recurse only on $H'$. Its size at least halves every time. In $O(1+\log t)$ calls we know an integer combination of returned vectors congruent to $1_H$ along with its exact product by $A$. This also works at composite moduli. For example with levels $1,3$ and target $(1,1,1,0)$ a first signed return $(1,-1,1,3)$ leaves twice the second unit vector to handle modulo three.

For arbitrary integer input $z_0$ of norm $\|z_0\|_\infty\le U=t^{O(1)}$, decompose the current $z_i$ modulo $q$ into ordinary binary digits of the least nonnegative residues. Use the preceding step on each bit to form $y_i\equiv z_i\bmod q$ with known $Ay_i$. Set $z_{i+1}=(z_i-y_i)/q$. Stop at the least $k$ with $q^k>2tU$. Recover $Az_0$ from
$$
                         \sum_{i<k}q^i A y_i\pmod {q^k}
$$
by the bound $tU$ on each output. Since $q\le2t$, $k\lceil\log q\rceil=O(\log t)$ and the total number of signed calls is $O(\log^2 t)$. This proves the integer product implication.

**Limits and replay.** A perfectly flat input gives $G=0$. Tiny exceptional sets can also make (1) weak. The bound remains within the allowed polylogarithmic overhead. The product implication concerns decision trees and does not pay for enumerating them. To exercise the algebra, run `python3 -B artifacts/hs-transcripts/levels_check.py`. It checks modular recovery against three signing policies, integer grids of close relations including the threshold and padded row ranges on four completions.
