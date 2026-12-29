# Signing through a small part of a table that is expensive to identify

We give a family where **the same flat-input observations** settle one mask, leave almost all the information needed for identification unresolved, and still leave a nearly matching probe cost for a second input. The second input can be strictly positive and arbitrarily close in relative coordinates to the first. This is a family of genuine sign Hadamards with a public promise. It is a test of the [transcript objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md), not an assumption about unrestricted completions.

Fix $0<\gamma<1/2$. Let $d=2^K$ grow, put $\theta=\min(\gamma,1/2-\gamma)$ and set
$$
 D=2\lfloor\theta K/16\rfloor,\qquad r=2^{D/2},\quad R=r^2,\quad h=d/R,
 \qquad F(d)=(\log d)^2/\log\log d
$$
with binary logarithms. Use the **signed permutation** version of the [binary layers](private-paths.md#the-table-and-the-information-in-a-probe) with $D$ binary stages and a final known Walsh on $h$ labels. More explicitly, the input address is $(u,a)$ and output address $(v,b)$ with $u,v$ binary words of length $D$, $a,b$ binary labels of width $\log h$. Before processing bit $i+1$ for $0\le i<D$, apply an arbitrary independent signed permutation on each line of $h$ wires indexed by $(v_{\le i},u_{>i})$. Then apply raw Walsh of order two to the indicated bit. The unique route from each column to each row and scaled orthogonality give a raw sign Hadamard.

All costs include setup. In deterministic scalar probes on this family we have

| Task | Lower bound | Upper bound |
|---|---|---|
| Flat input, any valid mask | $\Omega(d\log d)$ | $O(d\log d)$ in one batch |
| Identify even the signed-permutation class, allowing transpose | $\Omega(d\log^2 d)$ | $O(d\log^2 d)$ for full identification in one batch |
| Any mask on the particular half $S$ below | $\Omega(d F(d))$ | $O(d\log^2 d)$ |
| Any mask on $\mathbf1+d^{-1/2+\gamma}1_S$ | $\Omega_\gamma(d F(d))$ | $O(d\log^2 d)$ |

The flat selector and the full reconstruction followed by signing use $\widetilde O(d)$ **total work** in the [project arithmetic model](../kh-sprint-2026-12-19/h1/scan.md#statement). The lower rows do not rule out that overhead. The time claims do not order the arithmetic exponents of the two algorithms. The **probe** separation is strict. All three larger lower bounds still hold for worst-case additional queries after the flat batch. A public column permutation can move $S$ to a desired half, with the address promise relabelled as well.

## A sufficient condition on diagonal blocks alone

Partition the input into $r$ groups $y$ and the output into $r$ groups $p$, each of size $rh$. In each group use indices $(x,a)$ and $(q,b)$ respectively, with $x,q$ ranging over $r$ choices and $a,b$ over $h$. Only make the following two promises, for **each diagonal block** $p=y$.

1. Its rank is at most $h$.
2. On its first block row $q=0$ and first block column $x=0$, every $h$-square tile is $W_h G$ for some signed permutation $G$. For signs $G e_a=\epsilon_a e_{\pi(a)}$ this means tile entry $\epsilon_a(-1)^{b\cdot\pi(a)}$.

Here and below the global order is $d=r^2 h$. In this argument the off-diagonal blocks need only be part of the supplied sign Hadamard. Even the other tiles in the diagonal blocks need no explicit hypothesis.

Read $b=0$ and all the basis values of $b$ on these crosses. This is one batch of
$$
                      r(2r-1)h(1+\log h)<2d(1+\log h)
$$
scalar entries. It identifies every signed permutation on them. Write $G_{q,x}$ for these maps in one diagonal block, suppressing $y$. The corner tile is invertible, so rank forces the remaining tile $(q,x)$ to be the product of tile $(q,0)$, the inverse corner and tile $(0,x)$. Thus throughout this block the tile is exactly
$$
                         W_h G_{q,0}G_{0,0}^{-1}G_{0,x}.                \tag{1}
$$

For a vector $z_y\in\{\pm1\}^h$ sign the columns in this group by $s_{x,y}=G_{0,x}^{-1}z_y$. The output on block row $q$ in the matching output group is
$$
                         r W_h G_{q,0}G_{0,0}^{-1}z_y.                \tag{2}
$$
These $r$ outputs alone have total squared norm $r^3 h^2=d\|s_{:,y}\|_2^2$. We have used up the entire output energy of this input group. **All its other outputs vanish** by orthogonality, on every compatible completion under the two promises. We can therefore choose all the $z_y$ simultaneously and use (2) as the exact outputs of the combined mask.

Since $\sqrt d=r\sqrt h$, the task in each group is to sign $rh$ known unit tests in dimension $h$. Use the [existing circuit selector](../kh-sprint-2026-12-19/h1/circuit.md#statement) separately for each $y$. Supply the $rh$-square sign table with tile $(q,x)$ equal to $W_hG_{q,0}G_{0,0}^{-1}$, repeated over $x$. Use one unit input supported uniformly on $x=0$, taking $z_y$ from the mask on that copy. The circuit sums the copies and applies the $r$ permutations and Walsh transforms in $O(rh(1+\log h))$ work. This gives normalized raw peak at most
$$
                 \lambda_0=\sqrt{2\ln(4rh)}\le\lambda=\sqrt{2\ln(4d)}.
$$
Summing over all $y$ gives $\widetilde O(d)$ work including the reads and the check by (2). No fast selection procedure for the undiscovered part of the table is required.

**A whole bank at once.** Absorb a fixed sign pattern into the returned mask and let $u_0$ have this pattern with constant magnitude $1/\sqrt d$. This same mask passes on every normalized input $u$ with
$$
 \min_{\pm}\|u\pm u_0\|_1\le \lambda-\lambda_0
                    =\frac{2\ln r}{\lambda+\lambda_0}.
$$
Indeed a sign row changes the response by at most the displayed distance after the better orientation. The criterion works simultaneously for any bank of these inputs since its threshold can only increase. For the stated parameters this includes normalized Euclidean balls of radius $\Omega_\gamma(\sqrt{\ln d/d})$ by Cauchy. The lower bound at a larger radius will concern **every** choice of mask, even allowing fresh observations.

For the binary layers, use $u=(x,y)$ and $v=(p,q)$, with equal word lengths $D/2$. After the first half of the binary layers the intermediate lines are indexed by $(p,y)$. Thus the entire submatrix at any fixed $p,y$ factors through just $h$ positions and has rank at most $h$. Every tile is a final Walsh times a signed permutation by uniqueness of the path. This verifies the two promises. Nothing about the other paths has to be decoded.

As a check take $r=h=2$. On the diagonal block $p=y=0$ let $G_{0,0}=G_{1,0}=I$ and let $G_{0,1}$ exchange the two labels. Formula (1) determines the fourth tile. Taking $z=(1,1)$ produces $(4,0,4,0)$ there. Its squared norm is $32$, exactly eight times the squared input norm. These choices occur in two binary layers by assigning the indicated factors to the corresponding lines before and after the midpoint. At $h=1$ this reduces to copying the signs of a representative on a rank-one block, as in [the square-grid result](../h-geometry/blocks.md).

## How much is still unknown

Let $\mathcal G$ be the group of $2^h h!$ signed permutations. Strip off the known factor $(-1)^{u\cdot v}$ of a tile and call the product of its $D$ group elements $\Gamma_{v,u}$. A full tile determines this product, and the basis queries above read it in $h(1+\log h)$ probes.

There is an exact count. At layer $i$, $0\le i<D-1$, fix $v_{\le i}$ and $u_{>i+1}$. The two incoming signed permutations differ by the next input bit. One can make the permutation on bit zero the identity by multiplying both on the left by its inverse. This common change of labels and signs commutes through the order-two Walsh operation. Absorb its inverse on the right in the two subsequent permutations for either value of the next output bit. Doing this in increasing layer order normalizes half the $R$ maps in each layer except the last without changing any tile.

Every assignment of the remaining $(D+1)R/2$ maps occurs and all assignments are distinguishable. Indeed recover in decreasing layer order. For each requested map use an input with earlier bits all zero and the specified suffix, and an output with the specified prefix and later bits all zero. The preceding maps are identities and the following maps have already been decoded. Remove their product from $\Gamma_{v,u}$. The addresses for all these determinations can be given in advance. Thus the exact number of distinct raw tables is
$$
                 |\mathcal G|^{(D+1)R/2}.
$$
In particular the log count is $\Theta_\gamma(d\log^2 d)$. Recovery takes $O(d\log^2 d)$ probes and work up to polylogarithms. The reconstructed permutations, binary operations and final Walsh give a circuit of size $O(d\log d)$, so [circuit selection](../kh-sprint-2026-12-19/h1/circuit.md) handles arbitrary inputs in the charged model.

More strongly **every** flat batch transcript in this algorithm leaves $\exp(\Omega_\gamma(d\log^2 d))$ equivalence classes. All sampled paths have $p=y$. At layer $i<D/2$ the current prefix is determined by $y$ still present in the suffix, so these paths visit at most $2^{D-i}$ line maps. At $i\ge D/2$ the remaining suffix is determined by $p$ already present in the prefix, so they visit at most $2^i$ maps. The two geometric sums cost only $O(R)$ maps. In any normalized assignment realizing the transcript vary all unvisited free maps arbitrarily. They cannot affect the replies, whereas the reverse-order decoder distinguishes the resulting tables. Dividing by at most $2(2^d d!)^2$ possibilities for independently signed permutations of both axes and transposition preserves the claimed order. Thus learning even the class has the stated further worst-case depth at every such leaf.

## The flat lower bound

Restrict to unsigned permutations in the first layer and identities elsewhere. Each $u$ then has an independent unknown permutation $\pi_u$ on the $h$ labels. For a proposed mask $s$ put
$$
          z_{u,b}=\sum_a s_{u,a}(-1)^{b\cdot\pi_u(a)}.
$$
At each $b$ the full output is the Walsh transform of $z_{\cdot,b}$ over $u$. Inverting shows that success implies
$$
          |z_{u,b}|\le T_*=\sqrt{2d\ln(4d)}
                   \qquad\text{for every }u,b .
$$
An entry query is just one character query on $\pi_u$ for a single $u$ after stripping the known sign.

For clarity, [the flat permutation lower proof](../kh-sprint-2026-12-19/h1/flat.md) still gives $\Omega(h\log h)$ probes for the one-permutation task at this relaxed cutoff. Here are all needed changes. Use its counting dimension $h$, bit length $m=\log h$ and replace its peak bound by $T_*\le h^{3/5}$ for large $d$ since $D\le K/32$. Replace its cheap-site threshold by $N=h^{3/4}$, retaining $M=2^{\lceil10\log m\rceil}$. For a path of at most $hm/32$ probes at least $7h/8$ sites are cheap, because each noncheap site used at least $m/4$ probes. Thus the exposed count $h_0$ is at most $h/8$. The reveal weights (2)–(5) there are unchanged. The character estimate (6) there uses exactly $T_*$. The good-walk and matching count only need $T_*/N=O(m^{-2})$ and the number of flagged walkers $O(m^9T_*)=o(h/m^2)$, both satisfied. Its final permutation probability at a node is bounded by the independent-label probability times
$$
           \exp(V+(h_0-\#\text{cheap})/2+O(h/m^2)).
$$
Summing by its (5) bounds the chance of returning this early by $\exp(-\Omega(h))$ under a uniform permutation. In particular the one-permutation worst-case depth is $\Omega(h\log h)$.

Use an independent remaining-depth adversary on each $u$ for that task. The common output mask solves every task since inversion applies to every compatible completion and the choices on distinct $u$ stay independent. Thus $\Omega(Rh\log h)=\Omega(d\log d)$ probes are necessary. The label indexing restriction matters. An unknown permutation of all physical rows would in general prevent querying the prescribed Walsh basis.

## The other inputs on exactly the same family

Take $T=2^{2D}$, $h_0=2^D$ and $L=d/T$ in this paragraph, so $h=Lh_0$. At each step keep the $L$ values of a leading sublabel $l$ separate, using independent private order-$T$ instances on the smaller moving labels. The last Walsh of width $h$ acts as $W_L\otimes W_{h_0}$. Thus the subfamily contains a [direct sum with outer Walsh](../h-geometry/amplification.md#the-direct-sum) of $L$ independent private instances, with exact one-probe simulation up to a known sign. The [signed permutation spreading argument](path-spread.md) gives a fixed half in a single such instance on which returning any signing with its exact product costs $\Omega(T F(T))$ probes. Repeat that half in every copy to give $S$.

Use again the independent remaining-depth adversaries. In a block at positive depth a proposed signing on this half leaves a range at least two in some raw response. For the positive input, put $\epsilon=d^{-1/2+\gamma}$. Any response is $z+\epsilon z'$ for a full and a half signed sum. Comparing completions with different $z'$, the absolute difference is at least $2\epsilon$ when $z$ agrees and at least $2-\epsilon T$ otherwise. This uses parity of the sums. Here $\epsilon T=o(1)$. Thus on either input every still-unsolved block gives range at least $2\epsilon$ on some inner row.

The ranges add at outer row zero. An HS transcript with common signs can have at most $2T\lambda\sqrt d/\epsilon=o(L)$ unsolved blocks by summing the ranges over the $T$ rows, since $T^2\lambda/d^\gamma\to0$ and the input norm is at most $2\sqrt d$. With $\log T=\Theta_\gamma(\log d)$ this proves the other two lower bounds. A fixed preliminary batch costing $O(d\log d)$ buys only a lower-order fraction of this depth. If all residuals were easier than the asserted order, prepending this batch would contradict the lower bound.

The half is a union of whole $u$ groups. The two positive inputs differ by at most $d^{-1/2+\gamma}$ in each coordinate and by $(1+o(1))\epsilon/2$ in normalized Euclidean distance. Indeed their normalized inner product is $(1+\epsilon/2)/\sqrt{1+\epsilon+\epsilon^2/2}$. On the same worst residual for the positive perturbation, the previous class count holds and the flat mask has already been determined. We do not assert high residual mask cost after **every** sequence of flat replies. All completions in this comparison respect the disclosed path family. The separate [unrestricted transcript](sensitivity.md) handles arbitrary raw completions with a different easy bank.

The underlying reason for the flat upper bound is energy equality on the selected blocks. For a second level of magnitudes the inverse permutations need no longer give the same vector on different copies. The energy argument loses its equality. The hard examples show that paying to learn enough additional paths can be asymptotically necessary, even though the relative changes tend to zero.
