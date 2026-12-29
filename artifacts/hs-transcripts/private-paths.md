# A direct probe bound with private permutations on every binary layer

At every sufficiently large dyadic order $T$ put $D=\lfloor(\log T)/2\rfloor$ and $h=T/2^D$, with logs in base two. There is a fixed $x\in\{1,\ldots,T^4\}^T$ on which the following family requires $\Omega(T(\log T)^{3/2})$ expected scalar probes to return any signing and its exact raw product, even with a sufficiently small constant error probability. A public first digit transfers the proof to [selection of just a mask](#a-half-support-and-just-a-mask) on any prescribed half. All setup counts. The probes may be randomized and adaptive and the computation is unrestricted.

The private layers have degree **two**. A communication lower bound divided by the cost of a simulation revealing each owner's path would give only $O(T\log T)$ here, with alternating owners as in the [wiring ceiling](../h-geometry/wiring.md#communication-ceilings). Instead of simulating probes we analyze their actual one-bit replies. The proof recovers the $3/2$ exponent on this family without the large private digits of the [previous construction](../h-geometry/signed-lower.md). It leaves the near-linear [HS question](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.

## The table and the information in a probe

A column is $(u,a)$ with $u$ a $D$-bit string and $a\in[h]$. A row is $(v,b)$ in the same format. After $i$ layers the wires are labelled by $(v_{\le i},u_{>i},a')$ where $a'$ is a moving label. Layer $i$, numbered from zero, first permutes the $h$ labels independently and uniformly at every fixed pair of strings $(v_{\le i},u_{>i})$. Call the entire layer of permutations $\Pi_i$. Then perform the raw order-two Walsh transform on bit $i+1$. End with a public raw Walsh transform of width $h$ on the moving label. All private choices are independent.

The product of these scaled orthogonal stages is a raw sign Hadamard. In one entry the successive string labels are forced and the moving label follows a unique route from $a$ through the permutations. The sign is $(-1)^{u\cdot v}$ times the final Walsh sign on row $b$ at the resulting label. No intermediate label is returned.

Let $\tau$ contain the replies of a deterministic adaptive tree, with any additional operations free. Write $Q$ for the expected probes, $c_i=I(\Pi_i;\tau\mid\Pi_{<i})$ and
$$
 V=H(\Pi_i)= (T/h)\log(h!) .
$$
Thus $\sum_i c_i\le Q$. A bounded tree suffices for the derivation. For a rule that returns on every input, fixing its coins gives finite depth on this finite support, outside a null set. The argument may also be conditioned on independent data, including the other tables in a joint computation. Probes determined by this data have zero cost in the inequalities for the table under study.

Take a window of $s$ layers starting at $i$, with $0\le i\le D-s$, and put $r=2^s$. Split $U=\Pi_i$ into $r$ independent groups $U_j$ by the $s$ bits $j=u_{i+1:i+s}$. Each holds the permutations for all output prefixes of length $i$ and all input suffixes after the window. Set $A=\Pi_{<i}$.

For an $s$-bit string $w$, reveal the following private data $R_w$ to the analysis alone. At layer $i+\ell$ for $1\le\ell<D-i$, reveal exactly those permutations whose output prefix agrees with $w$ on the first $\min(\ell,s)$ positions of the window. This includes every descendant layer on every output with those $s$ bits. Write $\mathcal F_w=(A,R_w,\tau)$ and define the conditional total correlation
$$
 C_w=\sum_j H(U_j\mid\mathcal F_w)-H(U\mid\mathcal F_w).
$$
For a uniform $w$ we claim
$$
 \mathbb E_w C_w\le \Phi_i,\qquad
 \mathbb E_w I(U;\tau\mid A,R_w)\le \Phi_i+Q/r,
 \qquad \Phi_i=\sum_{\ell=0}^{s-1}2^{-\ell} c_{i+\ell}.                 \tag{1}
$$

Initially, given just $(A,R_w)$, the groups are independent. Let $P$ be a fixed preceding transcript and $Y$ the next reply. Its contribution to the total correlation is
$$
 I(U;Y\mid P,A,R_w)-\sum_j I(U_j;Y\mid P,A,R_w).
$$
If the output window equals $w$, the reply given these data depends on just the group $U_j$ selected by the input window. Thus this contribution is nonpositive. The first term alone is at most one bit. Such a match has probability $1/r$ over $w$.

Otherwise let $\ell<s$ be the number of agreeing initial bits. Then
$$
 I(U;Y\mid P,A,R_w)
 \le H(Y\mid P,A)-H(Y\mid P,\Pi_{\le i+\ell})
 =\sum_{k=0}^{\ell} I(\Pi_{i+k};Y\mid P,\Pi_{<i+k}).             \tag{2}
$$
Indeed, in the subtracted entropy one can additionally disclose all permutations through layer $i+\ell$. After this disclosure the remaining permutations factor by output prefixes of length $i+\ell+1$, even given $P$. Each earlier probe at its fixed address constrains just one such subtree, and the unconditioned subtrees were independent. The additional revealed data in $R_w$ at later layers all lie outside the current reply's subtree because of the first mismatch. They do not further reduce its entropy. This proves (2), including a mismatch on the final binary layer when there is no remaining private data.

For example, with $s=3$ and $w=101$, a probe whose output window is $100$ uses (2) through layer $i+2$. A probe with window $001$ uses only the term at $i$. For a fixed address the term at $i+k$ occurs with probability at most $2^{-k}$ over $w$. The tree never sees $w$, so we can average these bounds at every prefix, then sum by the chain rule. This proves (1). Conditioning on all intermediate layers instead would lose the geometric weights.

## A fixed output slice constrains each input group

Let $f$ be any input vector determined by $\tau$ and public data, and let $Z$ be its actual raw product. Put
$$
 S=\sum_{v,b}H(Z(v,b)\mid\tau).
$$
At layer $i$ let $f_i$ be the vector just before the permutations, determined by $A$ and $f$. Write $E_i$ for the number of repeated values in its lines of length $h$, counting a value of multiplicity $m$ as $m-1$ on each line separately. We prove
$$
 V\le (r+1)\Phi_i+Q/r+S+\mathbb E E_i\log h.                         \tag{3}
$$

Let $Z_w$ be the slice with output window $w$. Given $\mathcal F_w$ and $Z_w$, invert the known tail on this slice to get the vector just after the window there. It is the sum over $j$ of
$$
 (-1)^{j\cdot w}\,P_{w,j} U_j f_{i,j},
$$
where $f_{i,j}$ is the corresponding group of input lines and the notation $U_j$ also denotes its permutation matrix. For a fixed $j$ and $w$, each later permutation within the window is known along that route. Their composition on each line is the known bijection $P_{w,j}$, keeping both the preceding output prefix and the remaining input suffix fixed. Thus, given all groups except $U_j$, the vector $U_j f_{i,j}$ is determined. A value of multiplicity $m$ leaves at most $m!$ choices on its positions, costing at most $(m-1)\log h$ bits.

For each $j$, $I(U_j;U_{-j}\mid\mathcal F_w)\le C_w$ by subadditivity on the other groups. It follows that
$$
 H(U\mid\mathcal F_w)
 \le r C_w+r H(Z_w\mid\mathcal F_w)+\mathbb E E_i\log h .
$$
The average of the second term over $w$ is at most $S$ since the slices partition the outputs. The left side averages to at least $V-\Phi_i-Q/r$ by (1) and independence before the transcript. This gives (3).

Take $r$ the largest power of two at most $\sqrt D$. Then $D-s+1=\Theta(D)$ and $\sum_{i=0}^{D-s}\Phi_i\le 2Q$. Averaging (3) gives
$$
 S+\frac{\log h}{D-s+1}\sum_{i=0}^{D-s}\mathbb E E_i
 \ \ge\ V-O(Q/\sqrt D).                                           \tag{4}
$$
In particular we do not add entropies conditional on all other private layers. One reply could be informative about many layers under that conditioning.

## Preventing repeated values

For a fixed baseline of permutations and a fixed signing, each prefix applied to the signed input is invertible. If $E_i\ge T/16$, choose $T/16$ independent equalities by connecting equal values on each line to one representative in a star. The difference rows on these edges are independent because each noncentral vertex occurs just once. There are at most $T^{2T/16}$ choices. For independent input coordinates of maximum atom $\xi$ the chance of the equalities is at most $\xi^{T/16}$ by fixing all coordinates except pivot columns. Union over layers and all signings gives at most
$$
 D\,2^T(T^2\xi)^{T/16}.                                         \tag{5}
$$
Draw independent uniform coordinates in $\{1,\ldots,T^4\}$. Averaging fixes one input $x$ with baseline exceptional probability $2^{-\Omega(T\log T)}$. On the complement every signing has $E_i<T/16$ at every layer.

Now (4) gives $S=\Omega(T\log T)$ if $Q$ is smaller than a sufficiently small multiple of $T(\log T)^{3/2}$, since $V\sim T\log h$. This holds in expectation over independent coins with $S$ defined conditional on the tape too. A reported product with error probability $e$ gives $S\le T(1+e\log(2T^5+1))$, by encoding whether the product is correct and, on failure, the actual coordinate. This proves the constant-error claim.

## A half support and just a mask

Use the [public first digit](../h-geometry/half.md#a-public-first-digit) with $p=T^8$, $W=p^3$. There are $W$ independent private cores of order $T$. On the active width $WT$ use the first digit's prescribed $pT$ positions. For each fixed signing and every fixed baseline, expose any $W/2$ first-digit output rows in order under independent uniform public row permutations as in [the good-copy argument](../h-geometry/half.md#enough-good-copies-at-once). At the next row the $T$ input coordinates to the corresponding core are conditionally independent with maximum atom $16/\sqrt p$. Thus (5), even retaining its redundant factor $2^T$, bounds conditional failure by $2^{-\Omega(T\log T)}$. A union bound over the $2^{pT}$ signings and at most $2^W$ lists in sorted order costs less than the resulting saving in the exponent. Fix the public permutations by averaging. Except with baseline probability $2^{-\Omega(WT\log T)}$, for every signing fewer than half the cores have $E_i\ge T/16$ at even one level.

Double to width $t=2WT$ with a known Walsh block and the public order-two mixing, filling to a prescribed half as in [the padding proof](../h-geometry/half.md#padding-the-support-and-returning-only-a-mask). For the signed responses at this width, (4) summed over the cores forces the sum of scalar conditional entropies to be $\Omega(t\log t)$ whenever expected probes are below a small multiple of $t(\log t)^{3/2}$. Indeed, condition for each core on the other private inputs and all coins. Probes to the other cores are then determined. The expected charged probe counts add to at most the total. The sum of expected repeat counts at any level is at most $(1/2+1/16+o(1))WT$. Removing the conditioning on other inputs can only increase the entropy terms. The public block's response is determined by the reported signs, so one half of the mixed output determines each active coordinate by subtracting the public contribution. Here $\log T=\Theta(\log t)$.

Finally take a dyadic $d\ge t$, use $B=d/t$ independent such blocks in the [outer Walsh grid](../h-geometry/amplification.md#the-direct-sum) and repeat the half support. Any prescribed half is obtained by public column reindexing. Summing (4) over all the private cores in exactly the same way gives, at expected cost below a small multiple of $d(\log t)^{3/2}$,
$$
 \sum_{j=1}^B\sum_y H(Z_j(y)\mid\tau,\text{coins})=\Omega(Bt\log t)
$$
for the actual inner products with the selected signs. Since each summand is at most $2\log t$, with constant probability over tapes and transcripts the posterior sum at that leaf is still $\Omega(Bt\log t)$. The private blocks are independent conditional on that tape and transcript. The [independent-completion argument](tree-beyond.md#a-mask-that-may-fail-on-the-actual-table) now gives failure probability $2^{-O(t\log d)}$ or larger when $B\ge Ct\log d$. It uses a common row with many nondegenerate marginals and two independent draws at the leaf. For deterministic selectors even one such failing completion suffices.

For example, take $T$ the largest dyadic integer with $2T^{25}\le d^{1/4}$. This gives the claimed $\Omega(d(\log d)^{3/2})$ mask bound for deterministic and zero-error selectors. For error $2^{-d^\delta}$, replace $1/4$ by any fixed exponent strictly between zero and $\min(\delta,1/2)$. The private layers still use just binary Walsh operations and hidden permutations.

## A short transcript attaining the whole dependence loss

In (3), one slice can spend the same total correlation once per input group. Averaging trades $rQ/D$ against $Q/r$, giving the square root. The factor $r$ is sharp even for actual scalar transcripts in this hierarchy, with **every output slice at the same cut** attaining it. The dependence can all arise at the first layer in (1).

Take $s\ge2$ with $3s-1\le D$ and the window starting at $i=0$. Write the input and a selected output string as
$$
 u=(x,a,k,l,z),\qquad v=(a\oplus k,l,f(x,a),0,z),
$$
where the respective input lengths are $1,s-1,s-1,s,D-3s+1$. Thus $j=(x,a)$ indexes the $r$ input groups. Regard $a$ also as an integer modulo $r/2$, and put $f(0,a)=a$, $f(1,a)=a+1$ modulo $r/2$, written in $s-1$ bits. For each $u$, read the whole permutation $\Gamma_u$ of moving labels along the route to this $v$. This uses just the $\log h$ Walsh basis rows at that $v$ on each of the $h$ starting labels, since the known Walsh multiplier on the string bits can be removed. The nonadaptive transcript $\tau$ is equivalent to all these permutations and costs $T\log h$ scalar probes.

Group routes by $c=(a\oplus k,l,z)$. Each group has one route per $j$, with $k$ determined by $c,a$. Write $U_{c,j}$ for the corresponding order-$h$ initial permutation in $U_j$. Along these routes the composites have the form
$$
 \Gamma_u=B_{c,f(x,a)}\,A_{c,a}\,U_{c,j}.
$$
Indeed, layers $1$ through $2s-1$ have the same prefix and suffix for both routes with given $c,a$, yielding $A_{c,a}$. Layers from $2s$ onward share their prefix and suffix within each fixed $c,f$, yielding $B_{c,f}$. Two layers ensure that these factors are all independent uniform permutations even if we fix every other later layer.

* At layer $s$ the prefix contains $a\oplus k$ and the suffix contains $k,l,z$. Together these identify $c,a$.
* At layer $3s-2$ the prefix contains $a\oplus k,l,f$ and the suffix contains $z$. Together these identify $c,f$.

The independent initial $U_{c,j}$ make $\tau$ independent of all later layers jointly. Given $\tau$, the law of the $U_{c,j}$ therefore comes from independent uniform $A,B$ via the displayed equation. The same holds if layers $1$ through $s-1$ are disclosed too.

For a fixed $c$, form a bipartite graph with left vertices $a$ and right vertices $f$, one edge per $j$. This is a single alternating cycle. On deleting any one edge the remaining products $B_f A_a$ are independent uniform permutations. Given arbitrary edge products on the resulting path, any choice of a starting vertex permutation determines all the others successively. The missing edge product is determined as well, since replacing all $A_a$ by $G A_a$ and all $B_f$ by $B_f G^{-1}$ runs through all starting choices and preserves every product. For $s=2$ the edges are the four entries $E_{fa}=B_f A_a$ and the missing entry obeys $E_{11}=E_{10}E_{00}^{-1}E_{01}$. No commutativity is used.

With $g=\log(h!)$, each cycle thus leaves entropy $(r-1)g$ in the $U_{c,j}$, with all proper projections uniform. There are $V/(rg)$ cycles, giving
$$
 c_0=V/r,\qquad c_1=\cdots=c_{s-1}=0,\qquad \Phi_0=V/r .
$$
For the middle equality, disclosing layers $1$ through $s-1$ does not change the conditional law of $U$ given $\tau$, and these layers are independent of $\tau$ and separately of $U$.

Now fix **any** $w$. Exactly $1/r$ of cycles have first $s$ output bits equal to $w$. For those cycles $R_w$ gives all later permutations on their routes, so $\tau$ determines their initial permutations too. On all other cycles $R_w$ leaves the two independent layers just used undisclosed on the chosen routes. Conditioning on all other later permutations still gives the same independent cycle laws on these unmatched cycles. Therefore
$$
 C_w=(1-1/r)V/r,\qquad
 \sum_j I(U_j;U_{-j}\mid\mathcal F_w)=r C_w=(1-1/r)V.
$$
For example, $D=5,s=2$ gives eight cycles and leaves six of them unmatched for every $w$.

This rules out bounding that sum by a constant times $\Phi_i$ at each cut, even averaging over $w$. There is no assertion that the transcript solves a product task. To obtain a second logarithm by this route one could ask whether the sum remains large at **many different cuts** of one cheap transcript that also makes the actual output entropy small.
