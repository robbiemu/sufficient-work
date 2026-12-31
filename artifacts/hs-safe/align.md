# Move unresolved outputs to the same positions

Let $t,B$ be powers of two and $d=2Bt$. All matrices are labelled raw sign Hadamards. Let $Q_s(d)$ be the deterministic worst-case scalar depth to supply **just a mask** at peak $\lambda=\sqrt{2\ln(4d)}$ on the normalized indicator of one prescribed set of $Bs$ positions, $1\le s\le t$. Thus $Q_t$ is the prescribed-half problem. Write $P(t,s,M)$ for the maximum deterministic depth of computing $Av$ **exactly** on one arbitrary order-$t$ table for fixed integer $v$ of support at most $s$ and $\|v\|_\infty\le M$, $M\ge1$. All reads count, with free computation between reads.

## Exact products at smaller amplification

Put $J=1+\log_2 t$, $\ell=\lceil\log_2(2sM+1)\rceil$. Then

$$
 \left(B-2J\ell\lambda\sqrt{Bs}\right) P(t,s,M)
 \ \le\ J\ell Q_s(2Bt).                                                   \tag{1}
$$

In particular, $B\ge16J^2\ell^2\lambda^2 s$ suffices for coefficient at least $B/2$. For polynomial $M$ take $B$ dyadic of order $s\log^5(2t)$ with sufficiently large constant. The dependence of $\lambda$ on $B$ causes no difficulty since $\ln d=O(\log(2t))$ there.

**Consequence.** A hypothetical $\Omega(t^{1+\delta})$ bound for exact row sums, $0<\delta\le1$, forces $\widetilde\Omega(d^{1+\delta/2})$ for single prescribed-half masks. This holds along the corresponding hard widths. It needs no hardness with erasures. More generally a lower bound for products of support at most $t^\alpha$ transfers with exponent $1+\delta/(1+\alpha)$ to the corresponding sparse indicator problem at $d=\widetilde\Theta(t^{1+\alpha})$ when using $s=\lfloor t^\alpha\rfloor$, $0\le\alpha\le1$. A scan already costs $O(ts)$ for these products. These are implications about probes, including when HS itself is priced in work. No fast simulation in arithmetic time is asserted.

The [original amplification](../h-geometry/amplification.md) charged each block with even one unknown row. In §1 of HS-lift-assessment.md ChatGPT 6.3 Pro proposed counting uncertain outputs and paying for them individually, or allowing named erasures. The new step here is to change the public layout and repeat on the same unknown tables. Each repetition may give unrelated words. We target the **fixed integer product** at every repetition.

## One mask

Take $B$ independent unknown tables $A_b$. Give each a public row permutation $P_b$, with a separate possibly different active column set $S_b$, $|S_b|\le s$. Use the raw Hadamards

$$
 D_b=\begin{pmatrix} P_b A_b&W_t\\ P_b A_b&-W_t\end{pmatrix},
 \qquad M_*=(W_B\otimes I_{2t})\operatorname{diag}_b(D_b),
$$

where $W$ denotes raw Walsh. Each entry is public or a single private sign times a known sign. Scaled orthogonality of both factors gives $M_*M_*^\top=dI$. Activate $S_b$ on the private side and $s-|S_b|$ public positions in each block. A known column permutation puts the union on the prescribed support.

At a leaf the mask supplies words $u_b$ equal to signs on $S_b$ and zero elsewhere. For each top-half position $y$ the possible values of $(P_b A_bu_b)_y$ have ranges whose widths sum to at most $2\lambda\sqrt{Bs}$. Indeed, in outer row zero all these contributions add and the public summands are fixed. The surviving families are a Cartesian product, so both endpoints of the sum are attainable. Each nonconstant integer range has width at least two by parity. Thus **at most $\lambda\sqrt{Bs}$ blocks can vary at each position**. This charge continues to hold after more observations.

The product property survives adaptive use of different layouts. At any fixed transcript the layouts are fixed, and following the path imposes only the individual entry equalities on each block. All computations, including tests of constancy by exhaustive enumeration, depend only on this information.

## One pass

Fix a maximizing input $v$ for $P(t,s,M)$. Use the same table family throughout a pass and keep $P_b$ fixed. Start each block with $v_{b,0}=v$. In call $i$ activate the odd entries of $v_{b,i}$ and update

$$
 v_{b,i+1}=(v_{b,i}-u_{b,i})/2 .
$$

These vectors remain integral with support contained in the original support, including for negative entries. At the end of $\ell$ calls,

$$
 P_b A_bv\equiv\sum_{i<\ell}2^i P_b A_bu_{b,i}\pmod {2^\ell}.
$$

The interval $[-sM,sM]$ contains at most one representative per residue. Therefore at each position at most $\ell\lambda\sqrt{Bs}$ blocks still have a variable target value. This uses a union bound, even though the signed words and some of the sets depended on the observations.

## Repeat on the unresolved rows

Initially retain all blocks and set $k=t$. At the start of a pass, for each retained block permute its still-variable target rows into positions $1,\ldots,k$. Fill any spare positions arbitrarily. In particular, **the rows placed there need not have the same original labels**. Run one pass from the original $v$, preserving all earlier reads. The discarded blocks may participate as usual.

At most $k\ell\lambda\sqrt{Bs}$ unresolved pairs remain in those positions. Rows outside cannot become variable again. Discard retained blocks with more than $k/2$ unresolved rows. At most $2\ell\lambda\sqrt{Bs}$ blocks are lost. Halve $k$ and continue through the pass at $k=1$. Every survivor then has an exact product.

For each private table use the optimal remaining deterministic depth for the *original* product. Each time a private entry is requested, choose a nonempty reply branch reducing that depth by at most one, as permitted by the decision-tree recurrence. Each solved block has paid at least $P(t,s,M)$ probes. All $J$ passes together cost at most $J\ell Q_s(d)$. This proves (1). In particular it is unnecessary to locate a cheap copy of a particular supplied table, and the adversary never needs to preserve the same erasures.

For a small example, suppose four blocks have respective unknown output sets $\{1,3\},\{2,4\},\{2,3\},\{1,4\}$. Without moving the rows a continuation could leave just row one in block one, row two in block two, row three in block three and row four in block four while charging at most one per position. If all four pairs occupy positions one and two, the same cap leaves only two uncertain pairs in total. This illustrates the counting step with a toy cap. At these small widths the asymptotic HS bound need not supply that cap.

## What one call already implies

Here is Pro's original count in the same notation. Let $q_h(t,S)$ be the cost of returning any signs supported exactly on $S$ and their exact product, with at most $h$ named erasures, $|S|\le s$. Put $R=t\lambda\sqrt{Bs}$. With all $S_b=S$, the single call leaves at most $R$ varying block-row pairs. Using the remaining-depth adversary for the indicated task **separately in each inequality** gives

$$
 Bq_0(t,S)\le Q_s(d)+|S|R,\qquad
 \left(B-R/(h+1)\right)q_h(t,S)\le Q_s(d).
$$

For the first, one can finish a block by reading its $|S|$ entries in each varying row, using that call's particular word. For the second, all blocks with at most $h$ varying outputs have already finished. Each reported row also reveals the bit

$$
 \#\{j\in S:A_{yj}=-1\}\bmod2
   =\frac{\sum_{j\in S}u_j-(Au)_y}{2}\bmod2
$$

because each active sign is odd. The full set alone is a poor parity test. For $4\mid t$ any two rows differ in $t/2$ places, so all full-set bits agree.

For $s=t$ the modular iteration on a single table costs at most $\ell\max_S q_0(t,S)$, or $\ell\max_S q_{\lfloor h/\ell\rfloor}(t,S)$ with $h$ allowed erasures. Thus for a hypothetical $\Omega(t^{1+\delta})$ bound, Pro's first inequality transfers with $B$ of order $t^{3-2\delta}\log^4(2t)$ since $\ell tR/B=o(t^{1+\delta})$. The second transfers with $B$ of order $t\log^4(2t)$ when the lower bound holds with a fixed positive erasure fraction. For $\delta=1/2$ these give $7/6$ and $5/4$ as HS exponents respectively. The repeated passes in (1) give $5/4$ even for exact hardness, up to logarithms. One call still has value for round complexity and the parity variant.
