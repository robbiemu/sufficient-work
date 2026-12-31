# Let the selector pick the block as well

For a single fully flat input, suppose we even let the algorithm decide **which** $k=\lfloor d/(8L^5)\rfloor$ sites to sign first, as well as their signs, after seeing the paid anchor and any additional probes. Retain the rounded budget, notation and hypotheses of [the first block](first.md). The rest of the columns can still be partitioned as required by the construction. A common action fixes both the set and the signs on the entire surviving family.

**Result.** On a path of any deterministic strategy taking at most $d/2$ more scalar probes, the smallest number of compatible tables ruling out every common action still has natural logarithm $(1+o(1))L^6$. The lower estimate holds after any transcript since it applies even to one prescribed set. The stronger lower bound on the **probe count** for a prescribed set in the previous argument need not transfer via that proof. Here we establish the linear probe obstruction and the sharp size of a witnessing family with the freedom to choose the block.

## Leave one independent sign at every ordinary site

Use the [two-half construction](rows.md#the-first-nontrivial-certificate) with $n=d/2$ and raw Walsh $W$ of order $n$,
$$
                        A=\begin{pmatrix} W&W D\\ V&-V D\end{pmatrix}.
$$
Take $V=W\operatorname{diag}(\eta)$ and $D=\operatorname{diag}(\xi)$, with $\eta_0=\xi_0=1$ and all other signs independently fair. Fix the anchor to be the first column on the left. It has the same value on every row. Defer the remaining row and column permutations.

For new probes other than the anchor, assign newly touched rows to distinct top slots, and newly touched columns first to the $n-1$ remaining left slots and then to the anchor's right partner. All these entries are independent of the random signs. Up to $n$ adaptive probes fit, including off-support probes. Freeze the assignments and complete the two orders in any fixed way. Every sign choice gives a compatible Hadamard. The first bottom row contains pairs
$$
                       (\eta_j,-\eta_j\xi_j).
$$
For $j\ne0$ the two signs in each pair are independent fair signs, and these pairs are independent across $j$. This construction emerged in the independent review of an earlier version that retained many matchings and used just one random sign per pair.

## One word at a time

Fix any action $(S,z)$. Discard the partner of the anchor if selected. The other $s\in\{k-1,k\}$ active terms in the first bottom row, before scaling by $c$, are independent fair signs. Choose a direction agreeing with the combined contribution of the anchor and its possible partner, breaking a tie arbitrarily. Force the signed subtotal from the $s$ positions in that direction to equal the least integer of parity $s$ above $(\ln d+3)/c$. A single term in the real score then exceeds $1.65d$, since $w=1-o(1)$ and $w G(\ln d+3)\ge w e^{3-a}d/2$. Thus the actual rounded packet fails.

The chosen integer divided by $s$ is $x=(1+o(1))\ln d/(ck)=o(1)$. The binomial estimate in [the leading constant](first.md#leading-constant-in-the-logarithm) gives failure probability at least
$$
        \frac{1}{s+1} e^{-sI(x)}
                =\exp(-(1+o(1))L^6).
$$
Indeed $s I(x)\sim d(\ln d)^2/(2k\lambda^2)\sim L^6$. Take $p$ the minimum of these two lower bounds. There are at most $3^d$ actions. Taking $\lceil 2d/p\rceil$ independent compatible tables, the probability of missing some action is at most $3^d e^{-2d}<1$. This proves the upper estimate on the logarithm since $\ln d=o(L^6)$.

The extra column signs matter. With $D=I$ and a known fixed matching, a selector at even $k$ could take whole pairs with the same sign on both sites, cancelling every unknown bottom entry. Here even that strategy must face an independent sign at every ordinary site in the first bottom row.
