# Comparing two wirings with one common output slice

Write $g(t)=(\log t)^2/\log\log t$ for large $t$, with logarithms in base two unless marked $\ln$. At every sufficiently large dyadic order $t$ there is a distribution of raw sign Hadamards for each of the following signed product tasks.

* On one fixed $x\in\{1,\ldots,t\}^t$, return any signs and the exact product with the signed input.
* On the indicator of any prescribed half, return any signs there and the exact product with that signed indicator.

For absolute $c,b>0$, on $N\ge1$ independent tables from the corresponding distribution, every algorithm satisfies
$$
 \Pr[\text{all }N\text{ products correct and at most }cNt g(t)\text{ probes}]
 \le 2^{-bNt\log t}.                                                    \tag{1}
$$
The signs may be chosen jointly. The scalar entry probes may be randomized, adaptive and interleaved, all setup counts and computation between probes is free.

For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) at sufficiently large dyadic order $d$, even **just a mask** for one prescribed half costs $\Omega(dg(d))$ deterministic worst-case probes. The same bound holds in worst-case expectation for zero error and, with a constant depending on $\delta>0$, for error at most $2^{-d^\delta}$ on each table. This improves the [binary private path bound](private-paths.md) and still allows near-linear signing.

The [long cycle](private-paths.md#a-short-transcript-attaining-the-whole-dependence-loss) lets each of many input groups be determined by all the others at a small cost in joint entropy. Instead we draw two possible first layers with the **same actual value** after part of the transform. Their difference must disappear. Keeping track of the multiplicities in that difference shows how much information each intervening layer must supply.

## One window of the private transform

Use the [binary layers](private-paths.md#the-table-and-the-information-in-a-probe) at order $T$, with $D=\lfloor (\log T)/2\rfloor$, $h=T/2^D$ and $m=\log h$. Treat $J$ independent copies together and put $n=JT$. The private alphabet on each line is the full permutation group of $h$ labels. A column is $(u,a)$ and a row $(v,b)$, with $u,v$ binary strings of length $D$ and $a,b$ moving-label indices. At layer $i=0,\ldots,D-1$ the lines are indexed by copy, $v_{\le i}$ and $u_{>i}$. Apply an independent uniform permutation on each line, collectively $\Pi_i$, then raw Walsh on bit $i+1$. Finish with known raw Walsh on the moving label. The stages are scaled orthogonal and each physical entry has a unique route. It is $(-1)^{u\cdot v}$ times the final Walsh sign at the routed label. Thus each table is a raw sign Hadamard.

Fix the coins and a deterministic tree of depth at most $q$. Its transcript $\tau$ fixes all addresses and the input vectors for the cores. A probe can read one core sign up to a known factor, or be public. Write $Z$ for the actual raw core products. We will use an event $E$ of positive probability under the original uniform law $P$. On $E$ the transcript determines $Z$, for example by correct reporting and undoing known final mixing. Write
$$
 B=\log(1/P(E)).
$$
All entropies and expectations below use the law conditioned on $E$ unless $P$ is indicated. No independence of private inputs under this conditioning is assumed. Put
$$
 K=\log(h!)/h=m-O(1),\quad V=nK,\quad
 c_i=V-H(\Pi_i\mid\tau,\Pi_{<i}).
$$
By uniformity before conditioning, the full private entropy on $E$ is $DV-B$. Since $H(\tau)\le q$, we have $\sum_i c_i\le q+B$.

Take $1\le s\le D$, $r=2^s$ and $0\le i\le D-s$. Write $A=\Pi_{<i}$, $U=\Pi_i$. Fix an $s$-bit output string $w$ in positions $i+1$ through $i+s$. For $1\le\ell<s$ let $M_\ell$ consist of the permutations of layer $i+\ell$ with those first $\ell$ window bits matching $w$. Let $M$ denote this sequence. These nested restrictions to an output prefix form the spine through the window. Define
$$
 d_\ell(w)=2^{-\ell}V-H(M_\ell\mid\tau,A,U,M_{<\ell}).
$$
For a uniform $w$ independent of the run,
$$
 \mathbb E_w d_\ell(w)\le 2^{-\ell} c_{i+\ell}.                           \tag{2}
$$
Indeed, condition further on all layers before $i+\ell$. The $2^\ell$ possible restrictions partition that layer, so their conditional entropies sum to at least the whole layer's conditional entropy.

For every probe to a core with output window $w$, record the moving label **just after** the permutation in $U$ along its route. Denote this list in transcript order by $L$, and put $W=(\tau,A,L)$. Given $\tau,A,U$ the list is fixed, since each probe has a unique path. Its length is known from $\tau$, so
$$
 \delta_w=H(L\mid\tau,A),\qquad \mathbb E_w\delta_w\le mq/r.             \tag{3}
$$
This list is side information for the proof. The algorithm only gets the scalar sign.

## Cost of requiring common values

Let $Y$ be the vector on the selected slice just after the window and $Z_w$ the final products there. The tail from $Y$ to $Z_w$ is invertible. We claim
$$
 a_w=H(Y\mid W,M),\qquad \sum_w a_w\le B.                                \tag{4}
$$
To see this, let $F=(\tau,A,\Pi_i,\ldots,\Pi_{i+s-1})$. Under the **original** law $P$, conditional on $F$, the remaining private permutations factor by output window. At a fixed transcript each probe imposes a constraint on just its own tail, and the tails began independent. For window $w$ all its constraints are specified by $W,M$ alone. In fact $L$ supplies the moving labels and $M$ routes them to the start of this tail. This argument works also when the tree is adaptive, since the event of following a fixed path is exactly the conjunction of its replies.

Choose the target $\widehat Z$ as a function of $\tau$ agreeing with $Z$ on $E$. For each $W,M$ use as a reference law for $Y$ the inverse image of $\widehat Z_w$ through a tail drawn from the original conditional distribution just described. Its mass at the actual $Y$ equals $P(Z_w=\widehat Z_w\mid F)$ because $Y$ is fixed by $F$. By the cross-entropy bound,
$$
 \sum_w a_w\le
 \mathbb E\sum_w -\log P(Z_w=\widehat Z_w\mid F)
 \le \mathbb E[-\log P(E\mid F)]\le B .
$$
The middle inequality uses the product of the original conditional probabilities and $E\subseteq\{Z=\widehat Z\}$. For the last inequality the density of the conditioned $F$ relative to the original one is $P(E\mid F)/P(E)$, whose mean log under the conditioned law is nonnegative.

There is a version without a correct report. Under $P$ itself use $B=0$ for the entropy budget on the layers. Given $W,M$ the selected tail is independent of $U$ and hence of $Y$ by the same factorization. Revealing it gives $a_w\le H(Z_w\mid\tau)$. Thus $\sum_w a_w\le S=\sum_j H(Z_j\mid\tau)$, where $j$ ranges over all scalar coordinates.

## Two draws and the intervening permutations

Given $W,M,Y$ draw $U,U'$ independently with the conditional law of $U$. Each marginal with the conditioning data is unchanged. With $b_w=c_i+\delta_w+\sum_\ell d_\ell(w)+a_w$,
$$
 H(U,U'\mid W)\ge 2H(U\mid W,M,Y)\ge 2(V-b_w).                            \tag{5}
$$
Indeed, disclosing $L$ costs at most $\delta_w$, and $I(U;M\mid W)\le\sum_\ell d_\ell(w)$ since $L$ was fixed by $\tau,A,U$.

For $C=(W,M_{<\ell})$ the deficit of the next permutations even given **both** draws satisfies
$$
 D_\ell=2^{-\ell}V-H(M_\ell\mid C,U,U')
 \le d_\ell(w)+\sum_{k\ge\ell} d_k(w)+a_w .                              \tag{6}
$$
The first draw leaves exactly the deficit $d_\ell(w)$. For the second use
$$
 \begin{aligned}
 I(M_\ell;U'\mid C,U)
 &\le I(M_{\ge\ell};U'\mid C,U)\\
 &\le I(M_{\ge\ell};U'\mid C)+I(U;U'\mid W,M)\\
 &\le \sum_{k\ge\ell}d_k(w)+a_w .
 \end{aligned}
$$
The marginal of $U'$ gives the first bound in the last line by the entropy chain rule. The two draws are independent given $W,M,Y$, so their mutual information given $W,M$ is at most $a_w$. We have not conditioned the intervening layers on all the other layers at once.

## Entropy of the difference along the spine

For a line $X$ of length $h$ write $p(X)$ for the empirical Shannon entropy in bits, using frequencies of its values, including zero. Distinguish this statistic of a single array from the entropy of a random variable. We need a coding observation. Given two fixed real arrays $X,G$, if $Z_*=P_* X+G$ for an arbitrary random permutation $P_*$, then
$$
 H(Z_*)\le h\big(\mathbb E p(Z_*)+O(\log(2m))\big).                      \tag{7}
$$
Call a value frequent if it occurs at least $m$ times. Send the number of frequent values, then each such value as a pair of indices for one sum $X_j+G_k$, with its count. At most $h/m$ values cost $O(h)$ bits in all. Send the arrangement of these values with one wildcard for the remaining $a$ positions by a multinomial index. This costs at most one bit above $h$ times the entropy with the wildcard, by the multinomial theorem. For each wildcard send the actual $X$ index in $m$ bits. The rare values contribute at least $a\log(h/m)$ to $h p(Z_*)$, so the excess from wildcards is at most $a\log m+a\log(h/a)=O(h\log(2m))$, taking zero at $a=0$. The earlier counts specify all later lengths. This proves (7), also conditionally on data fixing $X,G$. No bound on their magnitudes is used.

Let $f_i$ be the actual vector entering layer $i$, fixed by $\tau,A$. Write $E_i$ for its number of repeats, counting a multiplicity $k$ as $k-1$ on each line separately. Compare the two runs using $U,U'$ and common $M$. After $\ell$ steps restrict to the prefix of $w$ of length $\ell$. Write $e_\ell$ for the expected average of $p$ over the $n/(h2^\ell)$ difference lines there. **We have $e_s=0$** because the two draws share $Y$.

For the first step there are pairs of input lines. In each pair select the one with fewer repeats in $f_i$, breaking ties deterministically. Given $W,U'$ and the $U$ permutations on the unselected lines, the remaining permutations have entropy at least $V/2-2b_w$ by (5). Each difference line is now a permutation of its selected input line plus a known array, absorbing the known Walsh sign into the input. For a multiplicity $k$, the ambiguity in the permutation costs at most $\log(k!)\le(k-1)m$ bits. The selected lines have at most $E_i/2$ repeats, so (7) and subadditivity give
$$
 e_1\ge K-4b_w/n-m\mathbb E E_i/n-O(\log(2m)).                            \tag{8}
$$

For $1\le\ell<s$ condition on $C,U,U'$ as in (6). All current difference lines are fixed. In each pair choose the one with larger $p$, then reveal the unselected permutations in $M_\ell$. With $N_\ell=n/2^{\ell+1}$ selected coordinates, the remaining permutations have conditional entropy at least $N_\ell K-D_\ell$. For a selected line $X$ the log number of permutations giving a particular rearrangement is at most
$$
 \sum_z\log(k_z!)\le\sum_z k_z\log k_z=h(m-p(X)),
$$
where $k_z$ denotes multiplicity. Thus the next difference array has conditional entropy at least $N_\ell(K-m+e_\ell)-D_\ell$, using that the larger empirical entropy is at least the pair average. On each pair the new difference is a permuted selected line, up to a known sign, plus a fixed array. Apply (7) again to obtain
$$
 e_{\ell+1}\ge e_\ell-2^{\ell+1}D_\ell/n-O(\log(2m)).                     \tag{9}
$$

For example, with one pair of current differences $X=(0,1,2,3)$ and $-X$ and the plus output, each input has empirical entropy two. To get zero with independent uniform permutations they must coincide, an event of probability $1/24$. Imposing this coincidence costs $\log 24$ bits. A permutation of a constant line gives no such cost. Tracking multiplicities allows both cases and does not require independent permutations after conditioning.

## Averaging the costs

Combine (5)–(9) with $e_s=0$. Since $\sum_{\ell=1}^k2^\ell<2^{k+1}$,
$$
 K\le \frac{m\mathbb E E_i}{n}
 +O\left(s\log(2m)+
 \frac{c_i+\delta_w+\sum_{\ell=1}^{s-1}2^\ell d_\ell(w)+r a_w}{n}\right).
$$
Average over $w$ by (2)–(4), then over $0\le i\le D-s$. Put $\bar E$ equal to the average of $\mathbb E E_i$ there. Each $c_j$ occurs in at most $s$ windows. Hence
$$
 K\le \frac{m\bar E}{n}
 +O\left(s\log(2m)+\frac{s(q+B)}{n(D-s+1)}+\frac{mq}{rn}+\frac{B}{n}\right).     \tag{10}
$$
For the version with no report replace the final $B$ by $S$ and take $B=0$ in the other term. In that version an expected probe count also works, by the entropy bound on a prefix code of transcripts.

Take $s=\lceil4\log D\rceil$ for sufficiently large $T$. Then $s\log(2m)=o(m)$ and $m\sim D$. Whenever $\bar E\le 3n/4$, (10) forces
$$
 q=\Omega(n g(T))\quad\text{or}\quad B=\Omega(n\log T).                \tag{11}
$$
The loss of $\log\log T$ in $g$ comes from the number of intervening layers charged for one window. The factor $2^\ell$ from the shrinking slice has canceled the $2^{-\ell}$ of (2).

## Ensuring few repeats under conditioning

Fix all permutations of a single core. For independent input coordinates of maximum atom $\xi$, the probability of $T/16$ or more repeats in any layer is at most
$$
 D\binom{T}{T/16}(h\xi)^{T/16}.                                          \tag{12}
$$
Indeed, select $T/16$ repeated positions other than the first occurrence of their respective values on their lines. Specify each one's representative by one index on the same line. The equations matching these positions to their representatives are independent because each selected position appears only on its own edge. The prefix up to this layer is invertible, so the equations on the inputs have the same rank. Conditioning off pivot columns gives the probability bound. The count uses only stars with centers outside the selected set.

First take $T=t$ and independent uniform inputs in $\{1,\ldots,T\}$. Even a union over the $2^T$ signings in (12) gives $2^{-\Omega(T\log T)}$ since $h\le\sqrt{2T}$. Average to fix one $x$ with this bound on the probability, over the baseline permutations, of any signing with too many repeats. Take $J=N$ independent copies. The probability that at least a quarter are exceptional is $2^{-\Omega(n\log T)}$, by a union over subsets.

For a half, use the [public first digit construction](../h-geometry/half.md#a-public-first-digit) with $p=T^2$, $W_0=p^3$ and $W_0$ independent cores of order $T$. The public width-$W_0$ sign Hadamard has $p$ specified columns on which every signing gives each value at most $8W_0/\sqrt p$ times. At each of the $T$ input coordinates independently permute its output rows. The selected support in this width-$W_0T$ construction has size $pT$. Each probe reads one private sign and the known first-digit factor.

Fix all baseline permutations and one signing of this support. For any specified list of $W_0/2$ distinct first-digit output rows, expose them in order. Conditional on the preceding rows the next input vector has independent coordinates of maximum atom at most $16/\sqrt p=16/T$. By (12) the conditional probability that its core has excessive repeats is $2^{-\Omega(T\log T)}$. Thus even a union over $2^{pT}$ signings and at most $2^{W_0}$ sets in sorted order gives $2^{-\Omega(W_0T\log T)}$ for the event that some signing has excessive repeats in at least half the cores. By averaging, fix the public row permutations with the same exceptional probability over the private baselines.

Add a public Walsh block of the same width, fill another $W_0T-pT$ positions in it and mix the two outputs by raw order-two Walsh. This gives the half at order $t_0=2W_0T=2T^7$. Take $T$ the largest dyadic integer fitting $t_0\le t$. Use $P_0=t/t_0<128$ independent copies at that width, mixing their outputs by public order-$P_0$ Walsh. Public reindexing gives the prescribed half. All stages are scaled orthogonal with unique paths per entry. Undoing the final mixing determines every actual core response from the signed product.

Across $N$ tables take $J=NP_0W_0$ private cores, so $n=Nt/2$. The probability that at least a quarter of the $NP_0$ blocks of width $t_0$ are exceptional is $2^{-\Omega(n\log T)}$, by independence and a union over at most $2^{NP_0}$ subsets. Off that event, for **every** signing, at least $3/8$ of the cores have fewer than $T/16$ repeats at every layer.

For either construction cap the algorithm at $q$ probes and let $E$ be success on all $N$ tables within the cap. If $B$ is less than a sufficiently small multiple of $n\log T$, the exceptional event for the full collection still has probability $o(1)$ under conditioning on $E$. Thus $\bar E/n\le 5/8+(3/8)/16+o(1)<3/4$. Apply (11), using $\log T=\Theta(\log t)$. This proves (1) for fixed coins, including trivially the case $P(E)=0$. Averaging proves it for independent random coins as well.

## From products to one mask

At $d=Lt$ use $L$ independent half instances of order $t$ as the inner tables $A_j$ in the [outer Walsh grid](../h-geometry/amplification.md#the-direct-sum). In raw signs its entries are $W_L[a,j]A_j[y,k]$. Repeat the same half support, reindexing publicly to any desired half. Each probe reads one inner sign. Let $Q$ count probes to return and $F_*$ be a peak violation. For $L\ge C t\log d$ and a sufficiently large absolute $C$ we obtain
$$
 \Pr[Q\le (c/2)d g(t)]
 \le 2^{-\Omega(d\log t)}+2^{O(t\log d)}\Pr[F_*].                       \tag{13}
$$

Here are the details of applying the [independent-completion argument](tree-beyond.md#a-mask-that-may-fail-on-the-actual-table). Conditional on the coins and a short leaf, tables are independent since each fixed probe constrains just one of them. Write $Z_j$ for the actual inner response with the selected signs. Except on a set of short leaves of probability $2^{-\Omega(d\log t)}$, fewer than $L/2$ blocks have a most likely $Z_j$ of mass at least $2^{-bt\log t/2}$. Indeed, for any prescribed $L/2$ blocks guess those most likely products at the leaf. The other blocks can be generated as auxiliary randomness. Conditional on all selected blocks meeting the mass threshold the joint guess has probability at least $2^{-bLt\log t/4}$ on each such leaf. By (1) its unconditional short success probability is at most $2^{-bLt\log t/2}$. Union over at most $2^L$ choices.

On any remaining short leaf, summing scalar entropies gives at least $bLt\log t/4$ by subadditivity. Each scalar has at most $t+1$ possibilities, so at some common row $y$ a constant fraction of blocks have entropy $\Omega(\log t)$ there. Their largest atoms are bounded away from one, since an atom of mass $1-u$ gives entropy at most $1+u\log(t+1)$.

Draw a second independent completion at this leaf. The coordinate differences $Z_j(y)-Z'_j(y)$ are independent and symmetric. With probability bounded below, at least $\beta L$ are nonzero for an absolute $\beta>0$, by their expected count. Conditional on their magnitudes these have independent fair signs and magnitudes at least two. Split the nonzero differences into $k=\lceil C_0t\log d\rceil$ groups each of size at least $\beta L/(2k)$, increasing $C_0$ then $C$ as necessary. Each sum has variance $v\ge 2\beta L/k$ and fourth moment at most $3v^2$ by expansion. By Cauchy–Schwarz on the event that the square is at least $v/2$, and symmetry, the sum is at least $\sqrt{v/2}$ with probability at least $1/24$. The joint event has probability $2^{-O(t\log d)}$ or larger and gives total difference at least $\sqrt{\beta L k}>2\sqrt{2\ln(4d)}\sqrt{Lt/2}$. At least one completion fails in outer Walsh row zero. This proves (13).

For zero error take $t$ the largest dyadic integer at most $d^{1/4}$. For error $2^{-d^\delta}$ take instead any fixed exponent strictly between zero and $\min\{\delta,1/2\}$. Then (13) forces the claimed expected cost even on the distribution. More generally, if $R=\log(1/\epsilon)/\log d\to\infty$ for the allowed error $\epsilon$, take $t$ the largest dyadic integer at most $\min\{\sqrt R,d^{1/4}\}$ to get $\Omega(d g(\min\{R,d\}))$. Constant error for the mask is a different regime, since random signs already give success probability at least $1/2$ without probes.

**Remaining question.** Can the cumulative loss in (9) be bounded independently of the window length for differences produced by the actual private paths? A bound retaining a constant fraction of the initial entropy at cost $O((q+B)/(nD))$ in place of $O(s(q+B)/(nD))$ in (10) would give the second logarithm. The small cancellation example shows why a per-step loss is possible for arbitrary arrays. It does not show that a single transcript can sustain such losses at many successive levels.
