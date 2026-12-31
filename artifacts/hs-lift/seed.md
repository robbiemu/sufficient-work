# A short sign seed can hide an identification task

Two costs separate on **the same conditional expectation construction**. A small number of bits about correlations suffices for the mask. Simulating the intermediate guarantees from scalar entries already implies labelled identification in deterministic probes. The second claim holds even for substantially weaker guarantees and adaptive choices of the seed equations.

## One bit about many correlations

Write $A$ for the supplied raw sign Hadamard of dyadic order $d$, $u_i$ for the $m\ge1$ normalized bank vectors ($u_i=x_i/\|x_i\|_2$ for $x_i\ne0$, and $u_i=0$ otherwise), $T=\sqrt{2\ln(4md)}$, and $p=\lfloor\ln(4md)\rfloor$. A query asks the sign of a public linear combination, including a constant, of the [individual averages](parity.md) $M(S)$ of even order at most $2p$. The linear combination can be described by a program. Evaluating it is an oracle operation here. It may have extremely many terms.

**Claim.** $O(p\log(2d))$ such adaptive binary comparisons suffice for the sharp shared mask. Their descriptions, except common public data, can be short. In particular they can all be chosen from conditional averages of one nonnegative polynomial. There is room for inverse-polylogarithmic additive comparison error.

Give each column a public binary tag $b_j$ of length $L=O(p\log(2d))$ so that no nonempty set of at most $2p$ tags sums to zero. For example in the field of size $d\ge2$ assign distinct points $a_j$ and concatenate binary coordinates of the powers $1,a_j,\ldots,a_j^{2p-1}$. The Vandermonde determinant on any at most $2p$ columns gives the property, including if $2p>d$. An existence-only alternative takes independent random binary tags and a union bound over all such sets, then searches with free computation. Handle $d=1$ directly. A uniform seed $z$ gives signs $s_j(z)=(-1)^{b_j\cdot z}$, unbiased and $2p$-wise independent.

Consider
$$
 F_A(z)=\sum_{i=1}^m\sum_{r=1}^d
      \left(\frac{\sum_j A_{rj} u_{ij} s_j(z)}{T}\right)^{2p}.
$$
The expectation of each unscaled power is at most $(2p-1)!!$. Only monomials with even multiplicities survive, with nonnegative products. Pairing their positions counts each at least once, giving the bound using $\|u_i\|_2\le1$. For $g(p)=(2p-1)!!(e/(2p))^p$,
$$
 \log(g(p+1)/g(p))=\log(p+1/2)-\int_p^{p+1}\log x\,dx\ge0.
$$
Stirling's formula gives limit $\sqrt2$, so $g(p)\le\sqrt2$. Put $x=\ln(4md)$. Since $p\ge1$ and $0\le x-p<1$,
$$
 \mathbb E F_A\le\frac{\sqrt2}4\exp(x-p+p\ln(p/x))
 \le\frac{\sqrt2}4\exp(1/2)<0.6,
$$
where $\ln(1+t)\ge t-t^2/2$ for $t\ge0$.

At each bit compare the means of $F_A$ on the two children and take the smaller. Even a choice within $1/(4L)$ of the smaller child at each step leaves every retained mean below $0.85$, including the final value. Expand the powers and reduce even multiplicities using $A_{rj}^2=1$. Summing rows then gives an allowed linear combination. Its coefficients use the bank and means of public seed characters on specified subcubes, each zero or a known sign. This describes the comparisons without expanding them. A final value below one proves HS simultaneously.

Even identifying unordered row lines in this model requires at least $d-1-\log_2 d$ bits on signed Walsh. Varying just the column signs gives $2^d/(2d)$ systems, after quotienting by common sign and multiplication by any Walsh character. This contrasts with polylogarithmic signing at $m=1$. The [individual-query bound](parity.md#even-a-single-flat-mask-needs-quadratic-cost) forces $\Omega(d^2)$ total listed terms along some path if the algorithm actually requests the individual averages. This does not preclude shortcuts evaluating combinations jointly.

## What the intermediate guarantees imply

Suppose a deterministic scalar algorithm on one **flat** input at every large dyadic order obtains such a path with $\widetilde O(d)$ reads. Then an arbitrary labelled raw Hadamard of dyadic order $t$ can be identified exactly in $\widetilde O(t)$ scalar probes. Computation between probes is free. The claim also holds if both tasks receive polylogarithmically many exact bounded-integer products in either orientation, with fixed polynomial input bounds allowed to change between tasks.

Only the following weaker property of the path is needed. A leaf specifies a public tag list of distinct binary vectors of length $L=\operatorname{polylog} d$, from a menu of at most $\exp(\operatorname{polylog} d)$ such lists fixed before probing. Starting with all seeds, impose one independent binary linear equation at a time, with arbitrary adaptive choice of equation and right hand side, ending at one seed. At **every stage** each physical row $a$ must satisfy
$$
     \left(\mathbb E_{z\text{ remaining}}
            \left|\sum_j a_j s_j(z)\right|^2\right)^{1/2}
             \le B\sqrt d,\qquad B=\operatorname{polylog} d.       \tag{1}
$$
Use uniform conditional seeds. Signs may even include a separate multiplier $\pm1$ on each coordinate, known at that leaf and allowed to vary by stage. The same path and multipliers must work on all completing tables. The preceding construction with the flat unit input meets (1) with $B=T$, by the power mean bound and the cap on the nonnegative conditional average. No output basis is required.

A stage has seeds $z_0+U$ for a binary subspace $U$. Group positions by equal characters on $U$, or equivalently by tags modulo $U^\perp$. Orthogonality gives
$$
         \sum_C \left|\sum_{j\in C} a_j c_j\right|^2\le B^2 d ,
$$
for the partition into classes $C$, where $c_j$ is the sign at $z_0$ including any multiplier. In particular each class sum is bounded by $B\sqrt d$. The partition starts with singletons, ends in one class and at most **two** classes merge into any new one per step. The argument will use only these individual bounds on **intermediate** classes.

### Most coordinates can be isolated inside one block

Use order $d=t^{16}$ and $N=t^{15}$ independent blocks of $t$ columns. Call a class intermediate if it contains between $t^{11}$ and $t^{13}$ columns inclusive. In **each** possible trajectory all but $O(Lt^{14})$ positions lie in an intermediate class at some time. Indeed any exception must jump from below $t^{11}$ directly to above $t^{13}$. Each step makes at most $t^3$ such large classes. Each absorbs fewer than $2t^{11}$ positions from small children.

There exists one public placement of the $N$ blocks, before probing, such that in **every** possible stage partition at most $4t^{14}$ positions in intermediate classes share their class with another member of their own block. To see this, assign positions uniformly by permutation. For one partition the expected number is at most
$$
           d(t-1)t^{13}/(d-1) \le 2t^{14}.
$$
Swapping two positions changes the count by at most $2t$, since at most two blocks change. Reveal the permutation one image at a time. The conditional means for any two choices differ by at most $2t$ by coupling completions with that swap. The bounded-increment martingale inequality gives probability at most $\exp(-\Omega(t^{10}))$ of exceeding $4t^{14}$. There are at most $2^{O(L^2)}$ choices of the subspace per menu entry, so a union bound works. Free search for the placement needs no table data.

Thus on the actual path all but $O(Lt^{14})$ positions eventually belong to an intermediate class that meets their block only there. This statement is uniform even when the algorithm knows the placement.

### Charge the ambiguity to class sums

Use the [block adversary](../hs-cube/access.md) with that column placement. Before placement the raw matrix is
$$
             M[(a,y),(b,j)]=W_N[a,b]A_b[y,j]
$$
with $W_N$ raw Walsh and the $A_b$ independent arbitrary labelled sign Hadamards of order $t$. On a transcript their choices factor, including for products. A scalar observes one block. In a forward product invert the outer Walsh on the answer, and in a transpose product apply it first to the query. This gives one product per block, still with polynomially bounded integer inputs since $d=t^{16}$. Public column placement only permutes inputs or outputs.

At a leaf take any variable block and one pair of alternatives differing in some row $y$ at a position $j$. Except for at most $O(Lt^{14})$ blocks this position has an isolating class $C$ as above. Assign the block to that stage, class and row. For all blocks with that assignment vary the two choices independently. The class sum on global row $(0,y)$ has range at least twice the number assigned, as only one entry per assigned block appears, with coefficient of modulus one. So at most $B\sqrt d$ blocks are assigned to this triple. There are at most $t^5$ intermediate classes per stage. Thus the number of variable blocks is at most
$$
         O(Lt^{14})+(L+1)t^5\,t\, B\sqrt d=o(N).
$$

Let $D_h$ be worst-case optimal remaining scalar cost of identifying a block given its surviving family and $h$ products. A scalar can be answered so $D_h$ falls by at most one. A product can be answered so the new $D_{h-1}$ is at least the old $D_h$. Otherwise starting an identification tree with that operation would beat its optimum. Answer independently in each block. At least half finish identified, so total scalar and product budgets $P(d),p'(d)$ imply $D_{p'(d)}\le2P(d)/N$ initially. This proves the transfer. Conversely, after identification free computation suffices to choose the entire path for the displayed construction with $B=T$.

### What is essential

For the eight three-bit labels, fixing the first seed bit groups the labels into pairs differing by $100$. Fixing the next one joins each two appropriate pairs. Within any such class the multiplier is known at the leaf. If a private block meets a class just once, changing that entry contributes a difference of exactly two to its signed sum. Several such changes can reinforce on the same outer row even if there is cancellation on the full table. This is the mechanism at larger orders.

Tag distinctness and incremental exposure matter. If all tags coincide, any fixed valid flat mask can be used as multipliers. The only possibilities are that mask and its negative. Skipping directly from all seeds to one also loses the intermediate partitions. Nor does the proof cover arbitrary nonlinear samplers. The implication concerns obtaining simultaneous conditional guarantees in **probes**. It does not say that computing the final mask by other means requires identification, or that identification is expensive.
