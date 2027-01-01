# Even one population comparison can require identification

There is a difference between the general [long-vector flag problem](../hs-actions/flags.md#request) and its use to [test a row sum](comparison.md). For the general problem, the following costs are equivalent up to fixed logarithmic factors and a polynomial change of order, in the sense of the existence of deterministic near-linear **scalar-probe** algorithms.

* Identify an arbitrary labelled sign Hadamard at dyadic orders.
* Obtain flags for any one sufficiently long exact kernel vector in that problem.
* On the restricted, promised inputs below, decide which of two public packets has more set flags.

Even the last answer is just **one bit**. It is independent of the choice of witness, gray-band decisions and up to $\lfloor N/32768\rfloor$ arbitrary bit errors. The side is $N$, $S$ is a fixed positive fraction of $N$, $W_N=(100\ln(4N))^c$ for fixed $c\ge1$, and $\tau=\Theta(1/\sqrt{W_N})$ with an absolute constant. The exact kernel dimension is public and at least $N/\operatorname{polylog}(N)$. The whole-kernel leverage and positive singular gap promises hold. In particular, allowing $N^{3/4}$ errors eventually gives the same implication.

Identification fixes every labelled cell by a transcript. Between probes we may do unlimited computation. Given identification we can enumerate vertices of the exact kernel intersected with the unit box, maximize squared length and answer all the flags without errors. The converse below is an access reduction. It does not give charged recovery, require persistence between calls or show that identification is necessary for **HS**. In particular, it would take an additional argument to apply the conclusion to just those kernels reached in the signing walk.

## Two independent groups

For a sufficiently large dyadic $t$ use $B=t^3$, $M=Bt$. Within **each** of two groups use $B$ independent pairs of private raw order-$t$ sign Hadamards $P_b,Q_b$. Use the public diagonals of the [simultaneous tests lemma](../hs-actions/diagonal.md#constant-error-on-a-set-of-coordinates), with raw Walsh $W_t$. In each group let
$$
 Lz=\left(\frac{P_b-Q_b}{2}\,G W_t D_b z\right)_{b\le B}.
$$
All diagonal entries are positive integers at most $t^{20}$. We use precisely these two properties.

* If all pairs are equal, $L=0$.
* If at least $B/2$ pairs differ, at least $t/8$ singular values of $L$ are at least one. Indeed choose one differing row from each such pair. Its half-difference is nonzero ternary, so the corresponding rows of $L$ already give the asserted lower bound on $L^\top L$.

Promise exactly one group is in the second case and the other in the first. All public choices are made before any answers. We need a large image for the active group even when the varying rows are adversarially coordinated. For instance, if all the half-differences were constant words, omitting $G$ could leave only one Walsh frequency even with many varying blocks.

## A public code on the small side

Set $A=2^{20}$, $r=At$. Choose a sign matrix $V$ of size $r$ by $t$ for which every real $y$ satisfies
$$
 \|Vy\|_2\le8\sqrt r\|y\|_2,\qquad
 \#\{j: |(Vy)_j|\ge\|y\|_2/4\}\ge r/32.                         \tag{1}
$$
In particular $V$ is injective. Here is an existence argument with finite search. Use independent random signs. On $1/4$-nets of the two unit spheres of sizes at most $9^r,9^t$, every bilinear value is at most $4\sqrt r$ in absolute value with failure probability at most $2\cdot9^{r+t}e^{-8r}$ by the sign tail. Approximation gives the operator bound. For a fixed unit input, each output has second moment one and fourth moment at most three. Cauchy–Schwarz on the part of its square above $1/4$ gives probability at least $3/16$ of magnitude at least $1/2$. With failure probability at most $e^{-r/32}$ at least $r/16$ such rows occur, by the bounded-variable tail inequality. Take a union bound on a $1/1024$-net of size at most $2049^t$. The nets here follow by disjoint balls around a maximal separated set. Under the operator bound, moving to any unit input loses at most $16\cdot64r/1024^2<r/32$ rows at the lower threshold $1/4$. Both failure probabilities sum to less than one. One can search finite sign matrices, testing (1) by real polynomial inequalities. No efficient uniform search is assumed.

Why use a code? A vertex of an arbitrary large-dimensional cube section has many tight coordinates. After division of the length target by $W_N$ an output need no longer be a vertex. A coordinate subspace could spend the entire reduced length on a fraction tending to zero. Equation (1) converts reduced length to a **constant** fraction above a reduced threshold.

## A constant fraction of physical flags

We use two levels of the [equation compiler](../hs-actions/dense.md#compiling-linear-constraints). The second level prevents a growing number of internal registers from diluting the observed packet.

**Inner level.** Compile, separately for each group, the graph with free $x\in\mathbb R^M$ and main output
$$
 y=32L^\top x,\qquad z=Vy,\qquad \gamma=W_r z/r .
$$
Only $x,\gamma$ are unscaled main registers. Store $\gamma$ on $r$ coordinates. All the other computations are on scaled copies using the halving convention, with every internal coordinate then in the box whenever the main registers fit. Use no free padding. Transpose the [parallel private gates](../hs-actions/diagonal.md#a-graph-of-simultaneous-tests) and sum the $B$ resulting vectors by binary reduction. The public multiplication by $V$ fits because $rt\le M$ eventually. Broadcast by doubling, mask signs and reduce by addition on disjoint positions. The order-$r$ Walsh on the first $r$ positions uses parallel Walsh, and division by $r$ uses halving. Depth is $O(\log M)$ with constantly many raw dense transforms along a path, so norms and inverse gains are polynomial. All masks and selections are public. The resulting half-block has side $n_0=\widetilde O(M)$, known dimension $M$ and inverse-polynomial positive singular gap by recomputing from $x$ as in the compiler proof. In particular the graph is conditioned without inverting $L$. Use the same layout for both groups.

**Outer level.** Take $W_*=(1000\lceil\ln(4M)\rceil)^{\lceil c\rceil}$ and $Q=\operatorname{pow2ceil}(128 A W_* n_0)$. After the constant enlargement below, eventually $W_N\le W_*$. Use four length-$Q$ registers $w,a,b,p$ per group.

1. Support $w$ on the $n_0$ allowed positions of its inner problem within the first $2n_0$ coordinates. Require the inner equations with the single raw block $W_{Q/(2n_0)}\otimes H_0$ on $w$, selecting the inner tested rows in the first block. Here $H_0$ is the **raw** inner sign Hadamard of order $2n_0$. Permute its columns so the first $r$ allowed positions, at indices zero through $r-1$, store one copy of $\gamma$.
2. Impose $w=a+b$ by Walsh, with disjoint supports on the first $r$ positions and their complement respectively. Require $p=W_Q a$. Thus $p$ consists of $Q/r$ identical copies of $z$ by Walsh inversion. In particular a bound on $p$ controls the desired image. Conversely $\|z\|_\infty\le1$ implies $\|\gamma\|_\infty\le1$.

Give the eight logical registers one tied copy each. Use the skew pair for the two Walsh gates, with two occurrences each of their inputs and outputs. There are six equations, eight ties and seventeen slot-equality rows for the sixteen variables. Thus 32 block rows and 32 slots suffice including padding. Use the [two outer Walsh factors](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations) and the half-support doubling. We have
$$
             N=2\cdot32^2 Q,\qquad K=2M,\qquad S=Q/A.
$$
Each logical coordinate occurs eight times on the exact kernel, and the other allowed positions vanish. Each physical sign costs at most one private cell, including at the inner level. For the positive singular gap restore slots and ties, correct $w$ by the inner gap on the selected rows and then recompute $a,b,p$. Raw normalization costs at most a polynomial factor. The resulting polynomial distance bound for the selected equations survives the one further squaring in doubling. The leverage claim follows already from $K\ge N/\operatorname{polylog}(N)$ and contraction.

## Length and the forced decision

In the active group let $U$ be a $t/8$-dimensional space of right singular vectors of $L$ with singular values at least one. A vertex in $VU\cap[-1,1]^r$ has at least $t/8$ tight coordinates, since fewer would allow a line segment through it. Write this vertex as $z=Vy$. By (1), $\|y\|_2\le4$ from the box. We can solve $32 L^\top x=y$ with $\|x\|_2\le1/8$. Thus all inner and outer registers fit in the box, taking zero in the inactive group. The eight copies of $p$ alone give squared length at least $8Q(t/8)/r=S$.

For any admissible answer, the inactive $p$ vanishes. Each boxed $w$ has squared norm at most $n_0$. With $p$ now denoting only the active packet before duplication, the exact copy counts give
$$
 Q/(A W_N)\le \|X\|_2^2
       \le 8(4n_0+\|p\|_2^2),\qquad
 \|p\|_2^2\ge Q/(16 A W_N).
$$
In particular $\|y\|_2\ge1/(32\sqrt{A W_N})$ by (1). Set
$$
        \tau=1/\operatorname{pow2ceil}(512\sqrt{A W_N}).
$$
At least $Q/32$ coordinates satisfy $|p_j|>2\tau$ by (1), hence there are at least $Q/4$ forced set bits across its eight copies. The inactive packet has none. With $N/32768=Q/16$ extra errors, the two counts are still separated, at least $3Q/16$ versus at most $Q/16$. The bit comparing them is therefore forced. No sign recovery, coordinate localization or further queries are used.

## Why two groups suffice

Write $D(t)$ for optimal worst-case scalar depth of deterministic identification. Run the decision procedure answering as if the two members of each pair were equal. There are $2B$ independent order-$t$ tables on this path. In each block choose replies lowering optimal remaining identification depth by at most one per private probe, possible by the decision-tree recurrence. At any point every surviving table in the block agrees with **all** the answers attributed to either member.

As long as at least $B/2$ blocks in **each** group retain two distinct candidates, the current transcript extends to both promised decisions. To make one group active, choose two distinct survivors in each of its varying blocks, using equal survivors everywhere else. The choices factor by block. Exchanging the roles gives the opposite bit. Both witnesses meet the length promise proved above. Hence a correct procedure cannot stop here. The all-equal path itself need never be promised. Every prefix before the two extensions cease to exist is reached on some promised input, so the promised depth bound suffices.

To eliminate one of the alternatives the procedure must have identified at least $B/2$ blocks in one group. If its promised read depth is $P(N)$ this proves
$$
                     D(t)\le 2P(N)/B .
$$
Since $N=Bt\,\operatorname{polylog}(t)$ up to constants, near-linear depth gives near-linear identification. This argument derives an identification tree across orders. It does not claim a single invocation specifies the whole lifted table.

For a small illustration of the separation mechanism take $L$ mapping one coordinate identically through, $V=(1,-1)^\top$ and $z=(1,-1)^\top$. The two-point Walsh sends $\gamma=(0,1)$ to $z$ and the larger raw Walsh repeats that packet when the remaining inputs vanish. Swapping the active group swaps which packet can contribute length. If both groups can vary within one input there need no longer be a forced bit. The disjoint promise is essential to the decision above.

Run `python3 -B artifacts/hs-flags/identification_check.py`. With two honest order-eight Walsh inner tables having different selected columns, it tests both active choices in the 31-by-32 outer block array. The selected scalar system has 240 equations in 128 variables, with two independent kernel parameters confirmed by exact substitution and a rank lower bound modulo 65537. Larger duplication, the small sign code and 1,753 one-block diagonal transcripts at order two are separate checks. The replay does not construct the asymptotic diagonals or code, implement identification, or time a flag solver.
