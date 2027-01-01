# A randomized mask lower bound when failures are rare

At dyadic order $d$, take one input equal to the indicator of **any prescribed half** of the columns. Ask for only a mask at the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). For every fixed $\delta>0$, a randomized selector allowed to fail with probability $2^{-d^\delta}$ on each supplied table still requires $\Omega_\delta(d(\log d)^{3/2})$ worst-case expected scalar probes. More generally, for a failure allowance $\epsilon$ with $R=\log(1/\epsilon)/\log d\to\infty$ the lower bound is
$$
 \Omega\!\left(d\big(\log\min\{d,R\}\big)^{3/2}\right).
$$
All setup probes count. Computation between probes is free and all probes may be adaptive. Logs are base two except for $\ln$.

The [zero-error argument](perturbations.md) uses the existence of a bad completion. Here the bad completions must carry enough **conditional probability** to matter on the actual table. In contrast, for constant error, fair signs already give mask success probability at least $1/2$ without a probe. The [earlier permutation proof](../kh-sprint-2026-12-19/h1/flat.md) also distinguished a deterministic guarantee from one allowing error.

The ingredient is a product bound which **does** apply at constant error. At sufficiently large dyadic order $t$, a signed product consists of a vector $u$ of arbitrary signs on the prescribed half, zero elsewhere, and the exact raw product $Au$. There are absolute $c,b>0$ and a distribution on raw sign Hadamards of order $t$ with the following property. Given $N\ge1$ independent tables from it, any adaptive algorithm satisfies
$$
 \Pr[\text{all }N\text{ signed products correct and at most }
         cNt(\log t)^{3/2}\text{ probes}]\le 2^{-bNt\log t}. \tag{1}
$$
The algorithm may randomize, interleave probes and choose all signs jointly. Fixing the signs to positive gives the same bound for subset sums. There also exists a fixed positive integer input with entries at most $t$ for which the one-table version holds.

## A successful subset of a rectangle

Use the [alternating private stages](../h-geometry/signed-lower.md#the-two-parties) at dyadic order $T$. Keep that note's parameters $r,M,K$ and write $L=M\log K=\Theta(T\log T)$, with $r=\Theta(\sqrt{\log T})$. One copy has independent uniform inputs $a,b$ for Alice and Bob. Each has $r$ stages of $M$ letters from the size-$K$ alphabet. Recall two features of the proof.

* For fixed input vector $v$, a baseline $(a,b)$ is good if all its [nonvanishing tests](../h-geometry/signed-lower.md#the-tests-for-a-fixed-pair-of-inputs) pass. The physical probe can be simulated with one bit from each party.
* Fix $a,a'$ agreeing after stage $i$, with more than $.9M$ different letters at $i$. Fix Bob's prefix before $i$. Among extensions $b$ for which $(a,b)$ is good and both $(a,b),(a',b)$ give the same product on $v$, there are at most
$$
 K^M 2^M K^{-.09M}\le 2^{.92L} \tag{2}
$$
options for $B_i$ for large $T$. Indeed, [equation (7)](../h-geometry/signed-lower.md#counting-inside-a-rectangle) follows by cancelling the common suffix for each such $b$. Given Bob's letters on the left of the split, the projected right side is fixed. Subtract for two extensions. The first extension's test forces at most $.01M$ changes on the at least $.1M$ rich lines. Count around one extension for each left assignment, allowing all letters off the rich lines. The extensions may differ after $i$.

Now take $J$ independent copies, with fixed vectors and target products per copy. Use $a,b$ for the tuples and $A_i,B_i$ for the joint stages. Let $E$ be any nonempty subset of a rectangle $R=\mathcal A\times\mathcal B$. Require every pair in $E$ to be good and hit its target in each copy. For $\alpha=10^{-4}$ we claim
$$
 \Pr(R)\le 2^{-\alpha rJL}
 \quad\text{or}\quad
 |E|/|R|\le 2^{-\alpha JL}.                                  \tag{3}
$$
Only $R$ must be a rectangle. To illustrate the issue separately from the alphabet, let each party apply $W_2$ or $-W_2$ on its own binary digit and start with the first basis vector. The target of four positive ones is hit on the diagonal of this two-by-two rectangle and missed on both crossed pairs. Among successes, resampling Alice given Bob leaves her unchanged. The argument below quantifies when resampling must change many letters.

Suppose both bounds fail. Take entropy in bits under the uniform law on $E$. We have
$$
 2rJL-H(a,b)<2\alpha rJL,\qquad I(a;b)<\alpha JL.
$$
The second bound follows from $H(a)+H(b)\le\log |R|$. Apply the chain rule to Alice backwards and Bob forwards. The sum of their marginal entropy deficits is at most the joint deficit. Thus some $i$ satisfies
$$
 [JL-H(A_i\mid a_{>i})]+[JL-H(B_i\mid b_{<i})]\le2\alpha JL .
$$
Sample $a'$ independently of $a$ conditional on $b$ and the shared suffix $S=a_{>i}$, using the conditional law of $a$. Both pairs belong to $E$. Also
$$
 H(A_i'\mid a,b)=H(A_i\mid b,S)\ge(1-3\alpha)JL,\qquad
 I(b;a,a')\le 2I(b;a).
$$
For the last inequality, $H(a,a')\le H(S)+2H(a\mid S)$, and conditional on $b$ the analogous bound is equality.

Let $m$ count copies where Alice changes at most $.9M$ letters at stage $i$. Given $a,b$, specify their index set in $J$ bits. Each such copy has at most $2^M K^{.9M}\le2^{.91L}$ choices there. Consequently
$$
 (1-3\alpha)JL\le J+JL-.09L\,\mathbb E m ,
$$
so $\mathbb E m<J/10$ for large $T$. On the other hand,
$$
 (1-4\alpha)JL
 \le H(B_i\mid b_{<i},a,a')
 \le JL-.08L(J-\mathbb E m).
$$
The lower bound uses $I(b;a,a')\le2\alpha JL$. For the upper bound use (2) on every far copy for each fixed conditioning value. Multiplying the projected support sizes only upper bounds the joint support and requires no independence. This contradiction proves (3).

## From (3) to exact products

Cut off the tree at $q$ probes and fix the coins. The two-bit simulation has at most $4^q$ disjoint terminal rectangles, with fixed reported signs and products. In any fixed set of $J$ copies suppose these determine the input vectors and target products at each leaf. Conditional on all private inputs outside the set, the leaves still partition into rectangles. By (3) the probability of success and goodness throughout that set is at most
$$
 4^q2^{-\alpha rJL}+2^{-\alpha JL}.                         \tag{4}
$$
The second term is paid once by summing relative densities times rectangle probabilities. The bound also holds after averaging the conditioning and coins.

For the positive integer claim take $T=t$. The [random input estimate](../h-geometry/signed-lower.md#the-tests-for-a-fixed-pair-of-inputs) bounds the probability of any bad signing at each fixed baseline by $2^T r\,2^{2\rho Th-Th/2500}=2^{-\Omega(T\log T)}$, with $h\sim\log T$. Average to fix one input with at most this bad mass over the baselines. Use (4) with $J=1$.

For the prescribed half use the [public spread and padding construction](../h-geometry/half.md#a-public-first-digit). At width $2T^4$ it uses $W=T^3$ independent private copies of order $T$. The fixed public first digit sends the reported signing to one vector per copy. The exact product determines all their products by undoing the public mixing. Each probe uses at most one private entry. In [the good-copy estimate](../h-geometry/half.md#enough-good-copies-at-once), the probability over public permutations that some signing has at least $W/2$ bad copies on a fixed baseline is at most
$$
 2^{T^2+W} 2^{-c_1 WT\log T/2}=2^{-\Omega(WT\log T)} .
$$
Fix public permutations by averaging so the same exceptional-mass bound holds over the private choices.

Take the largest dyadic $T$ with $2T^4\le t$. Use $p=t/(2T^4)\le8$ independent such blocks, mixing them at the output with a public order-$p$ Walsh matrix. This preserves one private entry per probe and all block products are recovered by inversion. Permute columns publicly to the required half.

Over $N$ tables there are $P=NpW$ private copies. Except with probability $2^{-\Omega(PT\log T)}$, at least $P/4$ copies are good for the actual signing, however selected. Indeed, the exceptional event requires at least half the $Np$ independent blocks to be exceptional, and a union bound costs at most $2^{Np}$. Now take $J=P/4$ in (4) and union over at most $2^P$ choices of the good set. Since $PT=Nt/2$ and $\log T=\Theta(\log t)$, taking $q\le cNt(\log t)^{3/2}$ for small enough $c$ proves (1).

## A mask that may fail on the actual table

Let $d=Bt$ be dyadic with $t$ large and $B\ge C t\log d$ for a sufficiently large absolute $C$. Use independent tables $A_j$ of order $t$ from (1) in the [outer Walsh grid](../h-geometry/amplification.md#the-direct-sum), repeating the half support. A public column permutation again allows any prescribed half. For a randomized mask rule let $Q$ be its probes at return and $F$ the event of a peak violation. We show
$$
 \Pr[Q\le(c/2)d(\log t)^{3/2}]
 \le 2^{-\Omega(d\log t)}+2^{O(t\log d)}\Pr[F] .           \tag{5}
$$

Fix the coins and consider a short terminal transcript. Conditional on it the private tables are still independent, since the fixed probes each constrain just one block. Write $Z_j=A_j u_j$ for the random block product using the returned signs on the support. Call a block concentrated if some value of $Z_j$ has conditional probability at least $2^{-bt\log t/2}$.

The probability of a short leaf with at least $B/2$ concentrated blocks is at most $2^{-\Omega(d\log t)}$. Indeed, for any fixed $B/2$ blocks simulate the capped rule and guess their most likely products at the leaf. The other blocks are independent auxiliary randomness. Whenever all selected blocks are concentrated the joint guess succeeds conditionally with probability at least $2^{-bBt\log t/4}$. By (1) with $N=B/2$ the unconditional short-success probability is at most $2^{-bBt\log t/2}$. Union over the choices costs at most $2^B$.

At any remaining short leaf at least half the blocks have $H(Z_j)\ge bt\log t/2$. Each scalar coordinate has at most $t+1$ values. By subadditivity and averaging, some common row $y$ has $\Omega(B)$ blocks with $H(Z_j(y))=\Omega(\log t)$. In detail, the sum over all blocks and coordinates is at least $bBt\log t/4$ and no summand exceeds $2\log t$. Each of these scalar laws has largest atom at most $1-\eta$ for some absolute $\eta>0$, since a law with largest atom $1-u$ has entropy at most $1+u\log(t+1)$.

Draw a second independent completion at this leaf and put $D_j=Z_j(y)-Z'_j(y)$. The $D_j$ are independent and symmetric. With at least constant probability $\ell\ge\beta B$ are nonzero for an absolute $\beta>0$, since the expected count is $\Omega(B)$ and the count is bounded by $B$. Conditional on the magnitudes, the nonzero terms have independent fair signs and magnitudes at least two. Split them into $k=\lceil C_0 t\log d\rceil$ groups of sizes at least $\ell/(2k)$, taking $C_0$ large and then $C$ large. Each group sum $V$ has variance $s^2\ge 2\ell/k$ and fourth moment at most $3s^4$ by expansion. Cauchy–Schwarz on $\{V^2\ge s^2/2\}$ and symmetry give $\Pr[V\ge s/\sqrt2]\ge1/24$.

Thus with probability at least $2^{-O(t\log d)}$ the total difference exceeds $2\sqrt{2\ln(4d)}\sqrt{Bt/2}$, since the grouped event gives at least $\sqrt{\ell k}$. Outer Walsh row zero adds the block outputs. At least one completion fails at that physical row, so the conditional failure probability is at least half this bound. Summing over the short leaves and averaging coins proves (5).

For the stated $R\to\infty$, let $t$ be the largest power of two at most $\min\{\sqrt R,d^{1/4}\}$. Then $t=o(R)$, $B\ge Ct\log d$ eventually and $\log t=\Theta(\log\min\{R,d\})$. If every table has error at most $\epsilon$, the right side of (5) tends to zero. Thus even the distribution-average probe count has the asserted lower bound. For example, error $2^{-(\log d)^2}$ costs $\Omega(d(\log\log d)^{3/2})$ probes, and error $2^{-d^\delta}$ gives the full stated exponent for each fixed $\delta>0$.

The exponent $3/2$ remains within the near-linear latitude of HS. The small-density argument uses the two-bit public-path simulation. It does not remove the [private wiring limitation](../h-geometry/wiring.md#communication-ceilings).
