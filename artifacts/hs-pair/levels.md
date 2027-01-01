# How close can a single positive input be to flat?

For every fixed $0<\gamma<1/2$, we get a **second equivalence** to exact arbitrary row sums. It uses a single positive unit vector with two levels whose ratio tends to one. The lower direction comes from §4 of the [supplied handoff](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md). The algorithmic direction uses the exact value on the copied row and a square bound on every other row.

Take large dyadic $d=Bt$ in the [aligned family](profile.md) with the partition known. Put $L_0=\lceil\ln(128d^2)\rceil$ and $t$ the largest dyadic at most $\min(\sqrt d,d^{1-2\gamma})/(C L_0^3)$ for a fixed $C\ge1$. For $\gamma\le1/4$ this is the full comparison scale of the assessment. We may supply the block names as well. Otherwise the four-sign test on one site per known block costs $O(B\log(2B))=O(d)$ reads on this scale. Let $p=\lceil d^{1/2-\gamma}\rceil$ and fix half the sites of **each block** at level $p+1$, the rest at level $p$, before unit normalization. The positions within each block are public and stay fixed.

The problem of meeting the sharp HS peak on this family has near-linear deterministic probe complexity across dyadic orders **if and only if** exact row sums on arbitrary dyadic sign Hadamards do. This equivalence is across orders with unrestricted computation between reads. The conditional construction also works with charged row sums. The same histogram in whole blocks costs $O(d)$ probes unconditionally. For that arrangement copy exactly $B/(2t)$ blocks of each level onto each inner row. Each row then has total squared coefficient one after normalization, and the shared Walsh algorithm finishes.

## Why the true mean matters

First work with any even dyadic inner width $t\mid B$ and two positive levels $1,1+\epsilon$ in equal numbers in each block. Use any balanced assignment $Y_b$ of $B/t$ blocks to each inner row. Let $A_b$ denote the restriction to outer address zero. Copy $A_b[Y_b,:]$ locally, leaving one sign per block. At inner output $Y_b$ the actual unscaled coefficient is $t(1+\epsilon/2)$. Everywhere else it has magnitude at most $t\epsilon/2$. Its residual is the product of $A_b$ on the signed high sites times $\epsilon$. This takes two exact row sums with appropriate column signs. Divide by $\sqrt{d(1+\epsilon+\epsilon^2/2)}$. Each vector of coefficients across the blocks has squared norm at most
$$
 \frac{(1+\epsilon/2)^2+(t-1)\epsilon^2/4}{1+\epsilon+\epsilon^2/2}
 \ \le\ 1+t\epsilon^2/4 .
$$
The [Walsh selector](../../drafts/deterministic-walsh-sign-selection.tex) on $t$ vectors of length $B$ has squared peak parameter $2\ln(2d)$. Thus $t\epsilon^2/4\le\ln2/\ln(2d)$ suffices. It holds for $\epsilon=1/p$ at the claimed widths throughout $0<\gamma<1/2$. With a charged row-sum algorithm at cost $R(t)$ this takes $O(d\log(2d)+B R(t))$ including all access. An unknown permutation of the columns can be handled with the label reads whenever the block counts have the stated promise.

## Recover the target by parity

For any dyadic $r$ with $2r\mid t$, refine every public block of width $t$ into $t/(2r)$ groups of size $2r$ with $r$ sites of each level in each. This is a single fixed arrangement. Use an additional Walsh factor of order $t/(2r)$ inside the block, so the combined outer transform is Walsh up to bit order. We get $N=d/(2r)$ independently wired groups. Inside each use
$$
       \begin{pmatrix}P_bD_b&W_r\\P_bD_b&-W_r\end{pmatrix},
$$
where $D_b$ is an arbitrary unknown order-$r$ sign Hadamard and $P_b$ a public row permutation. Each group may permute columns internally. At the required word the raw peak on the unnormalized bank is bounded by
$$
           R=\sqrt{2\ln(4d)}\sqrt{d(p^2+(p+1)^2)/2}.
$$
Let $Q$ be the signing depth and put $J=1+\log_2 r$, $\ell=\lceil\log_2(2r+1)\rceil$. Then
$$
             (N-2J\ell R)\,P_{\rm sums}(r)\le J\ell Q.               \tag{1}
$$

In each group start with $v_0=\mathbf1$. Place each private site at the physical level matching the parity of its target $v_i$, using public sites for the rest. Given the returned signed private levels $u_i$, the update $v_{i+1}=(v_i-u_i)/2$ stays integral, even with negative targets or fresh signs. The digit products determine the original product modulo $2^\ell$, hence exactly since its entries lie in $[-r,r]$. This needs no bound on the sizes of the intervening targets for the probe model.

At outer row zero the widths of the private contributions add within any leaf. The public contributions are fixed, and any variable digit product costs width at least two by parity. Thus at most $R$ groups vary per output position in a call, and at most $\ell R$ per position on the original target after a pass with fixed permutations. [Realign the unresolved rows](../hs-safe/align.md#repeat-on-the-unresolved-rows) into a common prefix, discard groups retaining more than half the current prefix length and halve the length. At most $2\ell R$ groups are discarded at each of $J$ passes. Every surviving one has to pay the optimal row-sum depth under the independent remaining-depth adversary. This proves (1), even though determining the unresolved positions by exhaustive computation need not be fast.

Write $\theta=\min(\gamma,1-2\gamma)>0$. For any desired large dyadic $r$ choose the first dyadic $d$ with $d^\theta/L_0^3\ge 8Cr$ in the eventually increasing range. Then $2r\mid t$, $\log d=O_{\gamma,C}(\log r)$ and $r=\Theta_{\gamma,C}(d^\theta/L_0^3)$. Since $R=O(d^{1-\gamma}\sqrt{L_0})$, $J\ell R/N=O(L_0^{-1/2})$. This proves the reverse direction. A hypothetical $\Omega(r^{1+\delta})$ lower bound for row sums would give $\widetilde\Omega(d^{1+\theta\delta})$ here. Without imposing the upper algorithm's block-size restriction one can use the original coarser scale $\sqrt d/(C L_0^3)$ and take $\theta=\gamma$ in the lower direction for $0<\gamma\le1/2$.

## Unconditional separation

The following argument works at either scale with $0<\gamma<1/2$. Choose $r$ a power $2^{8D}$ growing polynomially in $d$ small enough that $2r\mid t$ and $rR\le N/2$. For instance take the largest such power below $d^{\theta/4}$ for sufficiently large $d$. In a **single** call arrange both halves of each group to have half of each level. At most $rR$ groups have any variable signed private output, counting all $r$ output positions. In every other group the particular signs and their exact product are a common permissible report. Independently charge the [two-level reporting bound](../hs-transcripts/two-values.md) by the remaining-depth argument, now for reporting. It costs $\Omega(r\log^2 r/\log\log r)$ per finished group and thus $\Omega_{\gamma,C}(d\log^2 d/\log\log d)$ in total. The same proof at the coarser scale includes $\gamma=1/2$ using $\theta=\gamma$.

## Which bit is actually available?

For target $(1,0)$ with $p=2$ place levels $(3,2)$ on the private sites. If the chosen digits are $(-3,2)$ then the next target is $(2,-1)$. The algorithm has not learned the signed *high sites alone*. For example, on signed levels $(1,1,-2,2)$ the two private sign rows $(1,1,1,1)$ and $(-1,-1,-1,1)$ both give 2, yet the high-only signed-indicator products are 0 and 2, respectively (0 and 4 if retaining magnitude two). Both rows can occur in column-signed Walsh tables. Using the whole level matching parity avoids any need to infer that high-only product.

For the genuine small-gap variant in the assessment, give the higher level $1+\epsilon$ to odd target sites and use just their signs as digits. A private difference in raw sums is $2(k+l+\epsilon l)$ with $k,l$ integers and $|l|\le r$. If $l\ne0$ and $0<\epsilon\le1/(4r)$, its magnitude is at least $2\epsilon$. In (1) replace $R$ by $\sqrt{2\ln(4d)}\sqrt{d(1+(1+\epsilon)^2)/2}/\epsilon$. This gives the same probe equivalence without rationality for $\epsilon=d^{-1/2+\gamma}$ on the coarser scale for $0<\gamma\le1/4$ with $r=\Theta(d^\gamma/L_0^3)$. In this last upper direction the arbitrary known real scalar multiplies a signed-indicator product, so no rounding of the levels is needed.

The characterization still leaves the cost of exact row sums open. It shows that one need not start with a shared bank to encounter that cost. The difference from the whole-block example is meaningful only under the fixed layout promise.
