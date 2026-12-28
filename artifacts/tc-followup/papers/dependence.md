# How many channels does independence cost?

**Two outputs can share the best possible rounding even when every pair of scalar draws is independent. Requiring independence in triples can make that price unattainable at any finite width. Requiring it in fours can keep the price out of reach even in the limit.** This distinction survives optimization over the transforms.

This note extends [the shared-factor manuscript](shared.md) and [the OP4 guide](../reports/op4.md). It answers a question about correlated rounding in [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). The new results specify how much extra width buys the ideal price and what changes when the actual input space must be preserved. The statements below refer to the linked proof revisions and internal checks.

## What is being bought?

A joint encoder knows two products $C_i=AB_i$ of sizes $m\times n_i$, both of operator norm at most one. Supply the actual factors. Enlarge their inner width to $k$ only by adding matched zeros. Permit a common invertible inner change of coordinates and orthogonal outer maps, shared at the output and private at the inputs. Fix the real maps before the draw. They are free side information. Round each in-range scalar adjacently on $\{-1,0,1\}$ with its given mean, without clipping. Reuse one draw of the weight. All entries, including constants and padding, cost
$$
                   2kd\ \text{bits},\qquad d=m+n_1+n_2.
$$
A requirement of order $q$ means mutual independence of every set of at most $q$ distinct scalar fields across the entire message, conditional on the design. A joint encoder may still coordinate larger sets. For $q\ge 2$ both products have the correct means. Measure expected squared Frobenius errors $D_i$ after undoing the outer maps.

For $T_i=U C_i R_i^\top$ in the chosen coordinates define
$$
 F_i(T)=\sum_{ab}|(T_i)_{ab}|-\|C_i\|_F^2,\qquad
 N_i=\|C_i\|_*-\|C_i\|_F^2.
$$
An integer output $Z$ with mean $t$ has $\mathbb E Z^2\ge |t|$. Thus $D_i\ge F_i\ge N_i$. Equality in the first bound requires every output to use the two neighboring integers, including **zero surely at a target zero**. Preserving zeros is precisely where higher independence can be expensive.

## A cancellation on four letters

Let $A,B,C,D$ now denote four indicators of mean $p=1/4$. Give all ones probability $1/16$, each singleton $3/16$, and all zeros $3/16$. This exhausts probability one. Any given pair succeeds together with probability $1/16$, so all six pairs are independent. Yet $AB-CD=0$ surely. If the triples were independent, $AB=1$ would force $C=1$ in this cancellation while $\Pr(C=1\mid AB=1)$ would have to be $1/4$.

This alone only rules out a particular two-channel trick. To rule out **all** changes of basis one has to pin down the equality cases in the orientation problem, then control the possible factorizations there.

## One pair at three independence levels

Let $D$ be the ten oriented edge columns $e_u-e_v$ of the complete graph on five vertices, $u<v$, in lexicographic order. Take
$$
 C_1=\binom{I_{10}/2}{D/128},\qquad C_2=\binom{\operatorname{diag}(1,\ldots,10)/16}{0}.
$$
Start with a rank factorization of $[C_1\ C_2]$ at rank 14. The weight image has bottom sum zero and the private row space equals that of the displayed joint product. Fix the second loss ceiling at its nuclear floor $N_2=495/256$. Simplicity fixes the first ten output axes. The [simplex inequality](../axes/simplex-price.md) forces a total absolute edge length of at least 20 on the remaining five. The resulting first price is $P=10875/4096$.

At every $k\ge14$ pay $70k$ scalar bits. For one design at a time put $g_q(k)=\inf\{D_1-P:D_2\le N_2,\ \text{order }q\}$. On this **same source** the three answers are

| Independence required | Excess price | What width can buy |
|---|---|---|
| Pairs | $g_2(k)=0$ | Attained already at 980 bits |
| Triples | $g_3(k)=\Theta(k^{-1/2})$ as $k\to\infty$ | Positive at every finite width. Order $\epsilon^{-2}$ channels suffice and are necessary as tolerance $\epsilon$ decreases |
| Fours or full | $g_4(k)\ge c>0$ uniformly in $k$ | The two price functions agree at every width |

For triples and for full independence the width-14 gap lies in $[1/8192,0.008130)$. This is a bracket. The constants in the asymptotic converse depend on the source. Independence in fours already fixes the second moment of each decoded product because every monomial in its square contains at most four distinct scalar draws.

The [pairwise construction](../axes/two-wise/README.md) uses four bottom channels, balancing both active magnitudes at $\sqrt{1/128}$. It glues the four-letter cancellation across the edges. For triples, project an output onto its individual centered letters. At a zero, covariance with one weight letter is its variance times its partner's mean. All other terms disappear. Small errors therefore limit the amount of mass that can pass through forbidden entries. Near the best axes that restriction forces approximate integer corrections on the remaining channels. If the error were $o(k^{-1/2})$ a finite exact independent design could be reconstructed, contradicting the source constraint. Replicating channels and coordinating their hit counts while preserving three factorial moments gives the matching upper order, with the second floor paid exactly.

[Pair audit](../reviews/two-wise/review.md) · [Numerical gap](../axes/dependence-gap/README.md) and [check](../reviews/dependence-gap/review.md) · [Lower bound](../axes/padding-gap/README.md) and [check](../reviews/padding-gap/review.md) · [Replication](../axes/padded-triples/README.md) and [check](../reviews/padded-triples/review.md)

## Which source was supplied?

For the complete incidence family on $n\ge5$ vertices with top diagonal $1/2$, bottom coefficient $0<b<1/(2n)$ and distinct second diagonal entries in $(0,1)$, keep the weight at minimum rank. Test the actual private row space. The [finite test](../axes/threewise-source/README.md) asks whether rank-one channels with the specified bottom sums, allowed rows and at most one fractional contribution per output can assemble the products and recover the space. To ask whether **some** finite padding works, instead test admissible edge rows and membership of their corrections in the integer span of allowable ternary rows. A pass for some width gives full independence at that width. On failure for all widths the [family converse](../axes/padding-family/README.md) bounds even
$$
                \max(D_1-P,D_2-N_2)
$$
from below by $c/\sqrt{k}$ for triples and by a positive constant for fours. Here $P,N_2$ are the endpoint prices for that family member. Allowing both losses to move slightly therefore preserves the obstruction.

Two sources with the **same products, shapes and ranks** $(14,19)$ illustrate the distinction. One succeeds at width 19. The other fails for every finite padding although each edge separately admits the required row. The integer corrections cannot be combined. Similarly, the width-20 independent construction for the original five-vertex products in the [earlier guide](../reports/op4.md) permits choosing the private space. Zero padding the width-14 source preserves its private space.

[Test audit](../reviews/threewise-source/review.md) · [Family audit](../reviews/padding-family/review.md) · [Width with free private space](../reviews/independent-width/review.md)

## General products and every budget

For one deterministic design at a time write
$$
             W(B)=\min_{T:\ F_2(T)\le B} F_1(T)
$$
over the orthogonal axes above. Let $V(B)$ be the same minimum on the convex hull of the pairs $(F_1,F_2)$. Below $N_2$ both are infeasible. At $B\ge N_2$ singular axes for the second product give program feasibility. Compactness gives a minimizer. A point on the lower convex boundary needs at most two orientations.

**Pairs.** Put $r=\operatorname{rank}[C_1\ C_2]$, $a=\operatorname{rank} A$, $b=\operatorname{rank}[B_1\ B_2]$ and let $\sigma$ be the least positive singular value among the two individual products. For $r>0$ the [explicit sufficient test](../axes/pair-width/README.md#check-the-ranks-and-one-singular-value) gives one integer $L=O_d(\sigma^{-1/2})$. At any width at least the supplied width with $k\ge a+b-2r+rL$ the exact first minimum for **each** feasible ceiling is $W(B)$ under pairwise independence. For $r=0$ disjoint channels suffice. The width works across ceilings. The minimizing transforms and law may be changed at each ceiling.

The construction chooses a minimizer with no tiny active coordinate projection, spreads its core over copies and reserves simultaneous hits for contributions of opposite signs. Rare private letters must be available together for a cancellation. Reweighting the event by their availability keeps every pair law correct. This is where the square of the number of slots enters. The independent [small replay](../reviews/pair-width/review.md) checks rare-letter availability and full pair probabilities. The general sufficient constants are very large.

**Sharpness.** A [fixed-shape weak block](../axes/weak-pair/README.md) forces $\Omega(\sigma^{-1/2})$ channels already at $B=N_2$. A centered rank-one channel necessarily spends some mass on forbidden cells. There each hit needs another hit. The two private letters involved are independent and each has probability $O(\delta)$, where $\sigma$ has order $\delta$. Required mass of order $\delta$ against at most order $k^2\delta^2$ available collisions gives the exponent. At $\delta=2^{-80}$ a rank-54 source requires at least **4,218,057 channels** for the exact first price, costing at least 1,265,417,100 scalar bits. The second floor by itself is feasible much earlier. With the same products and a different source $A=I_{55}$ the pair of prices is attainable with 55 channels. The [corrected count and audit](../reviews/weak-pair/review.md) use $\binom83=56$ five-sets per edge out of $\binom{10}5=252$. The example tests exactness at extreme scale. It gives no comparable lower bound for a fixed positive tolerance.

**Triples.** With one additional mode bit, for each fixed source and all sufficiently large $k$, there is a constant $K$ independent of the ceiling such that every $B\ge N_2$ admits a scheme with
$$
               D_2\le B,\qquad V(B)\le D_1\le V(B)+K/\sqrt{k}.
$$
First require the means and independence in each mode, then average errors over the two modes. A uniform replication estimate covers the turns. A finite slope bound on the convexified price allows tightening the requested ceiling before replication. Near $N_2$ use the construction paying that floor exactly. Hence $V(B)$ is the exact infimum over finite paddings with this bit. At $N_2$ each positive-probability mode must itself reach $N_2$, so the five-vertex example still gives the matching worst-case exponent. [Proof and budget controls](../axes/mode-width/README.md)

## Costs and next question

These are existence and converse results for a known pair. Computing the axes, installing a real design, drawing from the joint law and transmitting and applying every field all cost work. Even with fixed outer dimensions the pair construction takes order $k$ explicit field work. Continuous optimization or finite polynomial feasibility can dominate the calculation. The [measured W4A8 frontiers](../frontier/README.md) use different rules and charged fields. Neither body of evidence gives an inference speedup here.

One paid bit allows two selected designs **per ceiling**. How many entries must be installed once if the same table must serve all future ceilings? A second, harder question is the price when the weight is committed before the private inputs are known.
