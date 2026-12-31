# Choose the second batch separately for every output

For the [sharp HS problem](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) there is a charged two-batch algorithm in which **each input gets its own decreasing order of magnitudes**. Both batches are scalar entries of the supplied raw sign table $A$. No matrix product oracle is used.

* The first batch buys a union of columns. Its signing controls both the peak and the number of entries worth buying next. The second batch can have a different length for every input and physical row. One sparse signing then settles all remaining tests at once.
* For one input, a broad regime has a matching lower bound up to logarithms for certificates treating all unread signs as free. The hard table can be a column permutation of Walsh. The lower bound allows arbitrary adaptive read order and a mask chosen last.
* Orthogonality can remove a polynomial factor from that cost. We give a second rule using a row selected **after** signing the columns. It works even when some first-batch output comes arbitrarily close, in relative terms, to the final peak. It can also be combined with the sparse signing.
* On **all** banks of polylogarithmic absolute sum after normalization, near-linear sharp selection is [equivalent in charged work](#what-one-would-have-to-pay-on-all-inputs-of-small-absolute-sum) to approximating each row's mean on a prescribed subset to inverse-polylogarithmic accuracy. Even one mask for one special two-level input per call gives a small sample of columns approximating every row mean.

This develops the [row retirement algorithm](../hs-transcripts/stopping.md) and the [paid-column start](construct.md#pay-the-large-columns-first). The former prices an order common to the bank and can require many adaptive rounds. Here the different orders only determine **which entries to read**, never different signs on a shared position. We target the full peak directly, without solving the [general clamped operation](construct.md#the-operation) or evaluating the old scores.

## What the bank pays

Use normalized nonzero inputs $u_i$ or zero for $1\le i\le m$, and
$$
 \lambda=\sqrt{2\ln(4md)},\qquad L=\lceil\ln(128md)\rceil,
 \qquad T=L^a
$$
for any fixed integer $a\ge1$. In each input separately, let $w_{ij}$ be its magnitudes sorted in decreasing order, with ties by physical index. Define
$$
 R_i(k)=\sum_{j>k}w_{ij},\qquad
 p_i(k)=\min_{0\le t\le T}
 \exp\left(-t(\lambda-R_i(k))+\sum_{j\le k}\ln\cosh(t w_{ij})\right),
 \qquad P=\sum_i\sum_{k=1}^d p_i(k).
$$

**Result.** Deterministically obtain one mask $s$ with
$\|A(u_i\odot s)\|_\infty\le\lambda$ for all $i$, in
$$
                  \widetilde O(md+d\min(P,d))                       \tag{1}
$$
[charged exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement), including setup, reading the bank and output. This part works on every sign table. It uses the large exact registers of the [circuit algorithm](../kh-sprint-2026-12-19/h1/circuit.md). The bound is near-linear when $P=\widetilde O(m)$ or the full scan is affordable. For a single unit flat vector $p_1(k)=1$ until $k\ge d-\lambda\sqrt d$, so this does not settle HS.

For a quick sufficient test use
$$
             p_i(k)\le \exp(-[\lambda-R_i(k)]_+^2/2)                 \tag{2}
$$
by substituting $[\lambda-R_i(k)]_+$ and $\cosh v\le e^{v^2/2}$. To price (1) up to constants, evaluate $p_i$ only at powers of two. It is nonincreasing since adding $w$ to a prefix multiplies the expression for fixed $t$ by $e^{-tw}\cosh(tw)\le1$. Thus the sum of $k p_i(k)$ on these checkpoints is within constant factors of the sum over all indices, by charging the previous or following dyadic interval. Find a tilt $t_{ik}$ giving a value $q_i(k)\in[p_i(k),2p_i(k)]$. Bisect on the nondecreasing log derivative, checking endpoints first. Its absolute value is at most $\lambda+2\sqrt d$, so an interval of width $1/(4(\lambda+2\sqrt d))$ suffices. Even direct sums for each bisection step cost $\widetilde O(md)$ altogether. Take the [scan](../kh-sprint-2026-12-19/h1/scan.md) if the resulting estimate exceeds $d$.

**Different orders matter.** Take $m=\lfloor d^{1/5}\rfloor$ disjoint private sets of size $h=\lceil L^4\rceil$ and a disjoint common set of $k=\lfloor d^{1/3}\rfloor$ positions. In each input spread absolute mass $\lambda/5$ equally on the other private sets together and another $\lambda/5$ equally on the common set. Fill its own private set equally to reach norm one. All other entries are zero. By (2) the price per input is at most
$$
       h+(mh+k)(4md)^{-9/25}+d/(4md)=\widetilde O(1).
$$
In **any** common order of the nonzeros, after $\lfloor mh/4\rfloor$ positions at least half the inputs have at least half their own private set left. Each still has unseen mass $\Omega(\sqrt h)>\lambda$. Through that point all their [common-order forecasts](../hs-transcripts/stopping.md#a-profile-computed-from-the-bank-alone) equal one, costing $\Omega(dm^2h)$ in that bound. This compares forecasts. Reusing actual observations or changing the certificate can save work.

## First batch and its signs

Put $\delta=1/(1000T)$, $N=\lceil(10\lambda^2/\delta)^2\rceil$. For each input let $l_i$ be the first $k\ge0$ with $R_i(k)\le\lambda$, and $h_i=\min(d,l_i+N)$. Read in full the union $H$ of the first $h_i$ positions in their respective orders. The cost is $\widetilde O(md+dP)$ since $p_i(k)=1$ for $k<l_i$. Outside these positions
$$
       \sum_{j>h_i}w_{ij}^2\le\lambda^2/N\le(\delta/\lambda)^2.    \tag{3}
$$
Indeed when $h_i<d$ the largest term there is at most $\lambda/N$ and the absolute sum is at most $\lambda$.

For each proposed head signing write $Z_{ip}=(A(1_H u_i\odot s))_p$. For $0\le t\le T$ and $\sigma=\pm1$ use the test
$$
  F_{ipt\sigma}=\exp\left(t\sigma Z_{ip}-
                 \sum_{j\in H}\ln\cosh(tu_{ij})\right).
$$
Use a primary label at $t=\lambda$ with weight $0.9/(2md)$ per test. For each input also use the dyadic $k$ with $h_i\le k<d$. Set
$$
 D=\sum_{i,k} k q_i(k),\qquad
 \text{weight at }t_{ik}=\frac{0.1 k q_i(k)}{2dD}
$$
per row and orientation. If there are no secondary labels put all weight on the primary ones. Here $D=O(P)$. We obtain a head signing for which the **weighted sum is below $1.6$** and estimates $\widehat Z_{ip}$ of all subtotals with error at most $\delta$.

### Implementing the weighted sum

Fill the unpaid columns with ones. This gives a circuit of size $O(d(1+|H|))$ by using one shared sum on the unpaid positions. Every test vector vanishes on those positions. Use the [scan walk, Sections 1–3](../kh-sprint-2026-12-19/h1/scan.md), duplicating each input once per tilt. Here are the changes justifying the cost and constant.

1. For a coefficient $y=t u_{ij}1_{j\in H}$ take $b=\tanh(\operatorname{clip}(y,[-B,B]))$, $B=(2a+10)\ln L$. Initialize the walk weights to the ones just specified. They sum to one. The desired factor is $1+\sigma A_{pj}s_j\tanh y$. On a clipped coordinate it is at most $(1+e^{-2B})(1+\sigma A_{pj}s_j b)$ at a final sign, by considering the two orientations. There are at most $T^2/B^2$ clipped coordinates per label, so the total loss factor is $1+o(1)$.
2. In the derivative and rounding estimates replace the walk's $C$ by $\lceil T e^{2B}\rceil$. In absolute value the derivative coefficient is bounded by $|b|/(1-|b|)\le C|u_{ij}|$. It still takes only two possible values according to the physical sign. Hence the same two integer numerators, direction construction and orientation comparison apply, with the enlarged log parameter for the duplicated bank. The new $C$ is polynomial in $L$, so the step denominator and number of rounds are too. In particular the final survival argument still forces every coordinate to a sign for sufficiently large $d$. The potential proof uses only the initial total weight and the derivative bounds, giving final weight sum below $1.5$ for the clipped products and hence below $1.6$ for the desired sum. Bounded widths can use the scan.
3. Apply the [degree-one circuit check](../kh-sprint-2026-12-19/h1/circuit.md#checking-the-result) to the signed head vectors rounded toward zero to mesh $1/\lceil d/\delta\rceil$. This returns the claimed estimates. There is no separate circuit evaluation for each input.

All calls, weights and estimates together cost $\widetilde O(md+d|H|)$. This uses neither the unread entries nor a preprocessed representation of them. For one input with $|H|=\mathrm{polylog}(d)$ one can simply set the head signs successively minimizing the exact conditional weighted sum. Unassigned factors have mean one. Direct summation and exact $Z$ then suffice in $\widetilde O(d)$ ordinary scalar operations.

## Second batch and the common move

The primary label forces
$$
                          |Z_{ip}|\le\lambda-8\delta.               \tag{4}
$$
Otherwise its contribution in the favorable orientation exceeds
$0.9 e^{\lambda^2/2-8\lambda\delta}/(2md)>1.6$.

For each $(i,p)$ separately take the **first** dyadic $k\ge h_i$ or final size $d$ with
$$
                   |\widehat Z_{ip}|+R_i(k)\le\lambda-2\delta.     \tag{5}
$$
There is one by (4). Read row $p$ only on the first $k$ positions of input $i$ outside $H$, meaning the intersection of its first $k$ with $H^c$. Compute this list by traversing its sorted prefix. All lists are fixed before the batch begins.

To charge them, suppose (5) fails at a secondary label. Choose $\sigma$ giving $\sigma Z_{ip}=|Z_{ip}|$. The head log normalizer exceeds the first-$k$ log normalizer by at most $T^2\lambda^2/(2N)$, by (3) on any extra positions. Thus
$$
 F_{ip t_{ik}\sigma}\ge
   q_i(k)^{-1}\exp(-3\delta T-T^2\lambda^2/(2N))
                       \ge 1/(2q_i(k)).
$$
Every failure contributes at least $k/(40dD)$ to the weighted sum. The first checkpoint costs at most $2h_i$ per pair, and each larger selected length is at most twice a failed checkpoint. Hence even the **sum** of all the selected lengths is $O(d\sum_i h_i+dD)$.

Form one sparse linear test per pair on the newly read positions, with coefficients $A_{pj}u_{ij}$. By (3) its norm is at most $\delta/\lambda$. Choose the remaining signs **once**, in any common physical order, to keep all its signed sums at most $\delta$ in magnitude. In detail, for a test with sum $X$ use both $\exp(t\sigma X-t\delta)$ with $t=\lambda^2/\delta$. The total initial conditional expectation under independent fair signs is at most $2md\,e^{-\lambda^2/2}=1/2$. Choose each sign minimizing this conditional sum, replacing a remaining cosh by its signed exponential in just the incident tests. Use adjacency lists, charging one update per incidence. No final term can reach one. This proof allows all the different cuts in (5) at once.

The missed absolute mass per pair is at most $R_i(k)$, so (5), the estimation error and the sparse signing give the sharp peak. Every unpaid sign can vary independently in this conclusion. This proves (1).

## A lower bound when every unread sign is free

For one normalized input omit the index $i$. Suppose some $h=\mathrm{polylog}(d)$ satisfies
$$
       R(h)\le\lambda,\qquad
       \sum_{j\le h}w_j\tanh(Tw_j)\ge\lambda+4\delta.               \tag{6}
$$
At all sufficiently large dyadic orders there is a column-permuted Walsh table on which **every** certificate valid under independent choices of all unread entries takes $\widetilde\Omega(d+dP)$ reads. Signs, read order and arithmetic are unrestricted. The table can be different for different inputs. This is a limit on that certificate, with no such lower bound claimed for general Hadamard completions.

Enlarge $h$ by $N$ so that (3) holds beyond it. The first $O(h)$ terms of $P$ are cheap. Up to logarithmic factors it suffices to handle one maximizing $k p(k)$ with $2h\le k\le d/2$ by monotonicity. Each row must be touched since (6) implies $\|u\|_1>\lambda$. So we can assume $k p(k)$ exceeds a sufficiently large polynomial in $h$.

### A lower tail estimate by swapping prefixes

For independent fair signs let $X=\sum_{j\le h}w_j\varepsilon_j$, $x=\lambda-R(k)+4\delta$. We claim
$$
                      \pi=\Pr[X\ge x]\ge p(k)/(h+1)^{O(1)}.        \tag{7}
$$
The derivative of $f(t)=\sum_{j\le h}\ln\cosh(tw_j)$ ranges from zero to at least $x$ by (6). Choose $0<t\le T$ with $f'(t)=x$. Tilt the sign law by $\exp(tX-f(t))$, retaining independence. Now $t(X-x)$ is a sum of centered variables with uncentered values $\pm b_j$, $b_j=tw_j$, the negative sign having probability $1/(1+e^{2b_j})$.

Take $B'=2\ln(h+1)$. With probability at least $1/2$ all signs for $b_j>B'$ are positive, contributing between zero and $2h B'e^{-2B'}$ to the centered sum. For the remaining centered sum $Y$ of variance $V>0$,
$$
                   \mathbb E Y^4\le (3+4\cosh^2 B') V^2.
$$
Indeed each term has magnitude at most $2b_j$ and variance $b_j^2/\cosh^2 b_j$, and the cross terms are bounded by $3V^2$. Interpolating the first, second and fourth absolute moments gives $\mathbb E|Y|\ge V^{3/2}/\sqrt{\mathbb E Y^4}$. The positive and negative parts have equal means, so Cauchy–Schwarz gives probability at least $1/(4(3+4\cosh^2 B'))$ on either weak side of zero.

Take two independent copies, the first nonpositive and the second nonnegative on an event of inverse-polynomial probability in $h+1$. Replace the first copy's terms successively by the corresponding terms of the second. Each of the at most $h+1$ intermediate sums has the original law **before conditioning**. On the event, one lies in $[0,2B']$ since each replacement changes the sum by at most $2B'$. A union bound gives inverse-polynomial probability there. For $V=0$ this is immediate. Combining with the large terms, the tilted probability of $0\le t(X-x)\le O(\ln(h+1))$ is at least $(h+1)^{-O(1)}$. Undoing the tilt costs the factor $e^{f(t)-tx}$ times an inverse polynomial. Finally
$$
             e^{f(t)-tx}\ge p(k)e^{-4T\delta-T^2\lambda^2/(2N)}
$$
by the definition of $p(k)$ and (3). This proves (7), including for unequal real weights.

### One table covering all head signings

Put $l=\lceil\log_2(2h)\rceil$, $r=\log_2d-l-1$. Give the first $h$ columns independent uniform labels in $\mathbb F_2^r$ temporarily. View the $2^r$ Walsh rows on these labels as words of length $h$. At any fixed translation by a head signing, the nonzero rows are uniform and pairwise independent as words. Hence the number attaining $X\ge x$ among them has mean $M=(2^r-1)\pi$ and variance at most $M$. The expected fraction of translations with fewer than $M/2$ hits is at most $4/M$. We may take $M$ large by the assumption on $k p(k)$. With positive probability the labels are distinct and the bad fraction at most $1/2$, since the collision probability is $O(h^2/2^r)=o(1)$.

Append $l$ label bits, one at a time. Each new bit across the columns supplies any desired translating word $v$. A translation is bad now only if both it and its translate by $v$ were bad. More precisely, track failure to have **one** good translate among shifts by all appended bits. Averaging over $v$ allows the bad fraction to be squared each time. It ends below $2^{-h}$, so none remain. Append one last bit zero on these columns. Assign columns $h+1,\ldots,k$ distinct labels with last bit one, then fill the unused labels arbitrarily. This is an ordinary Walsh table with permuted columns.

For any final mask, including the input signs in its translation, there are at least $M/2$ row pairs differing just in that last row bit with head contribution at least $x$. In each pair the contributions through positions $h+1,\ldots,k$ are opposite. At least one row has subtotal through $k$ at least $x$. Even granting those first $k$ observations, free entries beyond $k$ could raise its sum to $x+R(k)=\lambda+4\delta$ or more. Each further observation can reduce that upper endpoint by at most $2\lambda/(k-h)\le4\lambda/k$. Thus each of these rows needs at least $k\delta/\lambda$ further entries. Since $M\ge d p(k)/(h+1)^{O(1)}$, this proves the lower bound.

## Spend orthogonality after measuring the peak

Here is a different second batch for one input. Absorb its signs into the mask, so $u\ge0$. Partition the positions into a head $H$ of polylogarithmic size, an exceptional set $E$, and a nonempty flat part $F$ on which $u_j=b\ge0$. Write $W=\|u_E\|_1$. Assume
$$
 \|u_E\|_2\le\delta/\lambda,\qquad
 b(|H|+|E|)\le\delta,\qquad
 b(d+2)+W\le2\lambda-4\delta .                                      \tag{8}
$$
Then the sharp mask costs
$$
               \widetilde O\left(d+d|E|\exp(-[\lambda-W]_+^2/2)\right). \tag{9}
$$
No bound on the head's absolute sum is required. There is also a sorted version below.

**First batch.** Read $H$ in full. Use ordinary conditional expectation on $H$, with the primary label of the above construction and one secondary tilt $t=[\lambda-W]_+$ of total weight $0.1$. This gives (4) and
$$
     \#\{p:|Z_p|+W>\lambda-2\delta\}
                 =O(d\exp(-[\lambda-W]_+^2/2))
$$
by $\sum_{j\in H}\ln\cosh(tu_j)\le t^2/2$ and $2t\delta\le 1/500$. Let $M=\max_p |Z_p|$ and select a maximizing row $r$.

**Second batch.** Read $r$ in full. On $F$ take the signs of that row with overall orientation opposing $Z_r$. On row $r$ this contributes $-b|F|$ in the orientation where $Z_r=M$, choosing either in a tie. On every other row its magnitude is at most $b(d-|F|)$ by orthogonality.

* If $b|F|-M\le\lambda-2\delta$, retain this choice. Also read the entries on $E$ for the rows counted above. Control the signed sums on $E$ by $\delta$ on these rows and on $r$ via the sparse signing. All other rows can spend the full $W$. The primary bound handles the other endpoint at $r$.
* Otherwise reverse the smallest number $f$ of signs on $F$ with $2bf\ge b|F|-M-\lambda+2\delta$. The locations can be arbitrary. Before adding $E$ the contribution including the head at $r$ is between $-\lambda+2\delta$ and $-\lambda+2\delta+2b$, so the single paid test on $E$ there suffices. Every other row, even spending $W$ in full, has magnitude at most
$$
  M+b(d-|F|)+2bf+W
       \le b(d+2)+W-\lambda+2\delta\le\lambda-2\delta .
$$

The choice between branches, $r$ and the additional reads all depend only on the measured head. The overshoot $2b$ is harmless by (8) at large widths. For $b=0$ the second branch cannot arise. The cancellation of $M$ in the second estimate makes it possible to use the **entire measured margin** without an extra cost for locating a row of intermediate magnitude. This adjusts the [one-row reversal](rows.md#one-to-three-whole-rows) to a nonuniform signed prefix.

**A large missing part can be free.** Only the first branch needs $b(d-|F|)\le\delta$. The reversal branch works without that hypothesis and spends $O(d)$ additional work even if the price in (9) is large. In particular it applies whenever $b|F|-\|u_H\|_1>\lambda-2\delta$ and the other two conditions in (8) hold. For example let $|F|=\lfloor4d/5\rfloor$, $b|F|=1.4\lambda$, complete the norm with a single head coefficient, and put zeros elsewhere. Here $bd\sim1.75\lambda$. The reversal bound absorbs the entire missing fifth.

For the sorted version replace $W$ in the price by the tails $R_E(k)$ of the sorted exceptional magnitudes and use the dyadic sum $\sum_{k<|E|} k\exp(-[\lambda-R_E(k)]_+^2/2)$ in place of $|E|\exp(-[\lambda-W]_+^2/2)$ in (9), starting at $k=1$. Keep (8) unchanged. Use the same weighted labels as in the first batch with these Gaussian prices and tilts $[\lambda-R_E(k)]_+$. In the no-reversal case pay to the first cut with $|Z_p|+R_E(k)\le\lambda-2\delta$, always paying the whole of row $r$. Exact head sums are available. The preceding failure charge works directly with the head log normalizer at most $t^2/2$. The reversal case is unchanged. When $|E|\le1$ the initial $d$ covers every exception.

### A shared flat part across the bank

For a common partition $H,E,F$, allow different $u_i$ on $H,E$ and require $u_{ij}=b_i v_j$ on $F$, with one sign pattern $v$ and signed scalars $b_i$. The partition is part of the input description. With it fixed, finding and checking such a pattern costs $O(md)$ by using any input nonzero on $F$. Assume
$$
 \|u_{i,E}\|_2\le\delta/\lambda,\qquad
 |b_i|(d-|F|)\le\delta,\qquad
 B_*=\sum_i e^{-[\lambda-d|b_i|]_+^2/2}\le1/512 .
$$
Write $R_{i,E}(k)$ for the absolute sum outside each input's own first $k$ positions in $E$. Use
$$
 P_*=\sum_i\sum_{k=1}^{|E|} e^{-[\lambda-R_{i,E}(k)]_+^2/2}.
$$
The charge is $\widetilde O(md+d|H|+dP_*)$. We again use two batches.

Read the head. Use the weighted walk with $0.9$ of the weight on primary labels and $0.05$ on dyadic exceptional cutoffs as in the sorted version, with the total secondary charge summed over inputs. Transfer the latter weight to primary labels if there are no cutoffs. For the remaining $0.05$ use one extra tilt $t_i=[\lambda-d|b_i|]_+$ per input, of weight $0.05e^{-t_i^2/2}/(2d B_*)$ per row and orientation. Pick one row $r$ on which
$$
              |\widehat Z_{ir}|+d|b_i|\le\lambda-3\delta
                      \quad\text{for every }i .
$$
Such a row exists. A failing pair contributes at least $0.05e^{-4T\delta}/(2d B_*)$ in one orientation, using $\sum_{j\in H}\ln\cosh(t_i u_{ij})\le t_i^2/2$. There are fewer than $65d B_*<d$ failures. This proof only uses the sum bound $1.6$.

Read $r$ and set $s_j=v_j A_{rj}$ on $F$. At $r$ the added magnitude for input $i$ is at most $d|b_i|$, and elsewhere it is at most $\delta$. For every other row take the first exceptional cut with $|\widehat Z_{ip}|+R_{i,E}(k)\le\lambda-3\delta$, using $|E|$ as the final cut. It exists by (4). Read those prefixes in the same second batch. The earlier charge applies with $4\delta$ in the failure estimate, since the Gaussian normalizer bound holds on all of $H$. One sparse signing on $E$ pays $\delta$ on the selected tests and on row $r$. This leaves room even for the head estimation error.

For example take $m=\lfloor d^{1/5}\rfloor$, a union of $m$ disjoint private heads each of size $\lceil L^6\rceil$, and $|E|=\lfloor d^{1/3}\rfloor$. On each of $E,F$ give every input mass $2\lambda/5$ in total, spread equally, using a common pattern on $F$. Complete the norms on the private heads with arbitrary signs and magnitudes. Then $B_*=O(d^{1/5-(6/5)(3/5)^2+o(1)})=o(1)$ and $P_*=O(m)$. The shared selector costs $\widetilde O(md)$. A separate application of one single-input rule per label would not justify the common mask.

### A worked mask and a boundary

At order $64$ take one head entry $\sqrt{1-63b^2}$, $b=1/12$ on the other $63$ positions, and $E$ empty. Here $M=3/4$, $b|F|=21/4$ and $\lambda=\sqrt{2\ln256}\approx3.33$. Copying an opposing row gives magnitude $4.5$ there. Reverse eight of its tail signs. The magnitude falls to $19/6$ on the chosen row, and every other magnitude is at most $3/4+1/12+8/6=13/6$. This illustrates the calculation independently of the asymptotic slack in (8).

At growing widths take $|H|=\lceil L^6\rceil$ equal entries completing the norm and $b=c\lambda/(d-|H|)$ on the whole complement, for a fixed $0<c<2$. Then (8) holds. **Every supplied Hadamard** admits this charged $\widetilde O(d)$ algorithm. At $c>2$ the same accounting can fail. In Walsh put all head labels in a codimension-one subspace. Every row has a partner with identical head. Without reversals a copied tail makes the two final sums differ by $bd>2\lambda$. With $f$ reversals the chosen row requires $2bf\ge b|F|-M-\lambda$, while the off-row bound $M+b|H|+2bf\le\lambda$ would require $bd\le2\lambda$. This only limits that estimate. More measured rows, or using the locations of the reversals, could do better.

## Where the two prices diverge

For a more general calculation let $a=1$ in $T=L^a$. Take $h=\lceil L^6\rceil$ equal head entries completing the norm, a tail of $n$ equal entries of total mass $c\lambda$, and zeros elsewhere, with $n$ polynomially large in $d$ and $h+n\le d$. Fix $0<c\le1$. Then (6) holds, since $T$ times an individual head entry tends to zero and the head squared norm tends to one. Up to polylogarithmic factors the cost for **independent unread signs** is
$$
                        d+d n d^{-(1-c)^2}.                          \tag{10}
$$
The upper bound follows from (2). For the lower bound take $k=h+\lfloor n/L\rfloor$. Then $\lambda-R(k)=(1-c)\lambda+O(\lambda/L)$. Uniformly on $[0,T]$ the head log normalizer is at least $t^2/2-o(1)$ by the quadratic expansion with error $O(T^4/h+T^2\lambda^2/n)$. Thus $p(k)\ge\exp(-(1-c)^2\lambda^2/2-O(1))$ and the profile lower bound applies. For $c>1$ a fixed fraction of the tail still leaves mass greater than $\lambda$, so even the unseen mass alone requires $\Omega(dn)$ reads with free entries.

For instance $c=1/2$ and $n\asymp d^{1/4}$ admit the charged near-linear algorithm (1). At $n=d-h$ the independent-entry price becomes $\widetilde\Theta(d^{7/4})$, yet (9) still gives $\widetilde O(d)$ using orthogonality. Both computations apply to the same Walsh witnesses. Taking a constant flat background of mass $1.3\lambda$ and **also** $\lfloor d^{1/4}\rfloor$ equal exceptional entries of mass $\lambda/2$ in total still meets (8) and gives near-linear work by (9), with the head again completing the norm.

The full unit flat input has $bd=\sqrt d$ and escapes (8). A nearer follow-up is the $c=1/2$ example on an arbitrary half of the positions. The independent-entry cost remains $\widetilde\Theta(d^{7/4})$ and copying a row on that half leaves leakage as large as the whole tail estimate. Can the observed head identify **which rows to measure on that half** while keeping a common move at near-linear cost?

## What one would have to pay on all inputs of small absolute sum

There is an equivalence **in charged work** for the larger input class containing all these examples. It also gives a way to commit actual blocks in [the positive-part construction](construct.md) from measurements weaker than exact bounded products. Here the underlying table is unrestricted. Use $l=\lceil\ln(128d)\rceil$. Each item below is required for **every fixed integer** $b\ge1$, with the constant and log powers of the algorithm allowed to depend on $b$.

1. Obtain sharp HS in $\widetilde O(md)$ for every bank with $\|u_i\|_1\le l^b$.
2. In $\widetilde O(d)$ obtain the sharp **one-input** mask just for the following nonnegative vectors. For any $S$ of size $l^{2b}\le n<d$ and any $j\notin S$, use
$$
                 u=\frac{l^b}{n}1_S+\sqrt{1-l^{2b}/n}\, e_j .
$$
3. For any nonempty $S$, in $\widetilde O(d)$ choose a nonempty $Q\subseteq S$ of polylogarithmic size such that
$$
              \left\|\frac{A1_Q}{|Q|}-\frac{A1_S}{|S|}\right\|_\infty
                          \le l^{-b}.                                \tag{11}
$$
4. In $\widetilde O(d)$ approximate the mean of each row on any nonempty $S$ to additive $l^{-b}$.

These tasks are equivalent at the **same order**. The extra reads in the construction of (11) are one ordinary row. In the other direction even the list of mean requests is determined by the bank alone. The result isolates a missing access problem for small absolute sums. Exact bounded products would pay for it, but no fast general raw implementation of item 4 is supplied here.

### From one mask to a small sample

Item 1 gives item 2 by increasing the exponent by one. For 2 to 3 set $M=l^{b+3}$ and use item 2 with exponent $b+3$. The restriction of **any** returned mask $z$ to the requested set $U$ satisfies
$$
 \|A(1_U\odot z)\|_\infty\le (\sqrt{2\ln(4d)}+1)|U|/M .
$$
This follows by moving the one extra entry to the other side. To control the size of the sample, read one whole row once. While the current $S$ has size $n>8M^3$, split it into the two places where that row is constant. On each part of size at least $M^2$ use the mask, setting aside one site first if a part is the entire table so that a spare site exists. Fill unused sites arbitrarily. Together the unused sites number at most $2M^2$. The concatenated word satisfies
$$
    \left|\sum_{j\in S} z_j\right|,\quad
    \|A(1_S\odot z)\|_\infty\le \epsilon n,\qquad
    \epsilon=(\sqrt{2\ln(4d)}+2)/M .
$$
For the scalar count use the measured row separately on each part. Keep the smaller sign class. It has size between $(1-\epsilon)n/2$ and $n/2$. Its mean on each row differs from the old mean by at most $2\epsilon/(1-\epsilon)$, by adding or subtracting the signed sum in the numerator and the sign count in the denominator. In at most $1+\log_2 d$ steps the total change is at most $l^{-b}$ for large $d$. Small orders can take the entire sample. This proves (11). It is a different use of [removing the selector's signs](../h-geometry/amplification.md#removing-the-selectors-signs). We need no signed product replies, exact reconstruction, or circuit for the unknown table. Reading all columns of the selected sample proves 3 to 4.

### From means to a common move

Here are the parameters for using item 4. For $m>d$ use the scan. The following subroutine takes a bank of light vectors $v_i$ of absolute sum at most $U=l^c$ for a fixed $c$, on any common set of live sites, and an inverse-polylogarithmic target $0<\gamma\le1$. Take
$$
 \tau=\frac{\gamma^2}{100\lambda^2 U},\qquad
 q=\lceil 8U/\tau\rceil ,\qquad \max_{ij}|v_{ij}|\le\tau/l^2.      \tag{12}
$$
Use the [bin assignment](construct.md#pay-the-large-columns-first) on absolute values. Partition the live positions into $q$ bins of mass at most $\tau$ **in each input**. Indeed under uniform independent placements the expectation of
$\exp((l^2/\tau)(\sum_{j\in B}|v_{ij}|-\tau))$ for one bin $B$ is at most
$\exp(-l^2+(e-1)l^2 U/(q\tau))$. Summing over $m q$ constraints gives less than one eventually. Fix positions successively by conditional expectation using one remaining factor per bin and input. Even trying all bins individually costs $O(md q^2)$.

For each row $p$ and input $i$ consider the $q$ sums $Y_B=(A(1_B v_i))_p$. **For every sign table** they satisfy
$$
                   \sum_B Y_B^2\le\tau U=\gamma^2/(100\lambda^2).
$$
Approximate every $Y_B$ by rounding each coefficient toward zero to a dyadic mesh at most $d^{-2}$ and using item 4 separately on the positive and negative bit planes in that bin. A bit plane is the indicator of positions contributing a given binary place. Empty planes need no calls. There are $O(\log d)$ places per bin and input. Multiply the mean by the set size and place value. For any row and input the **sum of absolute errors over all bins** is at most $1/d+U l^{-b'}$, since the total mass of these planes with their place values is at most $U$. Choose the fixed accuracy exponent $b'$ large enough to make this at most $\gamma/(10\lambda)$.

Give each bin one common sign. For every $(i,p)$ the vector of approximate bin sums has norm at most $\gamma/(5\lambda)$. Ordinary conditional expectation on these explicit tests, as for the sparse move above, keeps every approximate response below $\gamma/2$ in magnitude. Thus every true signed sum is below $\gamma$. The charge is $\widetilde O(md)$, including all $\widetilde O(m)$ mean computations. This is why coarse means suffice even though the final test is a maximum over rows.

For item 1 use $U=l^b$, $\gamma=1/(20\lambda)$. Read in full the union of sites exceeding the cutoff in (12). There are at most $m U l^2/\tau$ such sites. Use the primary label on this paid head, with no secondary labels, to keep all subtotals below $\lambda-2\gamma$. Indeed a violation contributes at least $2e^{-1/10}>1.6$ to the normalized sum. Use (12) on the remainder and concatenate the two signings. This proves 4 to 1.

**Actual clamped calls.** In [the disjoint-block algorithm](construct.md#one-call-commits-all-the-new-signs), write $L_0=\lceil\ln(128d^2)\rceil$. On the same bank class, enlarge the initially paid set to include sites violating (12) for $v_i=\lambda u_i$, $U=l^{b+2}$ and $\gamma=L_0^{-8}$. This keeps its size $\widetilde O(m)$, and the old anchor and block conditions still apply. Use the mean subroutine on each reached block, restricting $v_i$ to that block. The new score is at most $e^\gamma B_r$, since $G(x+y)\le e^{|y|}G(x)$ and the variance factor can only decrease. The real interpolated score is at most $(1+L_0^{-8})e^\gamma B_r$. With $U_0=B_r-d\sum_i w_i\ge0.55md$ in that construction, the normalized integer cost in its notation satisfies
$$
 \frac{D(z)}{ndR}\le
 (1-L_0^{-6})\left(1+\frac{B_r}{U_0}
       \big((1+L_0^{-8})e^\gamma-1\big)\right)+\frac{\sqrt d}{2R}
 <1
$$
eventually, by its interpolation identity and rounding estimate. This gives the required common word on the actual packet, without summing its positive rows. The small absolute sum matters. At a unit flat input $U$ would have to grow at least as $\sqrt d$, and (12) then loses the near-linear charge.

## Small checks

At order $32$ use head labels $8+j$, $1\le j\le7$, and put labels $16$ through $20$ on the next five positions. Use magnitudes $1/\sqrt8$ on the head and $1/\sqrt{200}$ elsewhere. The norm is one. Before adding the bit of value eight, exactly half the translations hit a head sum at least $5/\sqrt8$. The bit adds the all-ones shift, giving exactly one hit in the first 16 rows for every translation. The paired row has identical head and opposite next five summands. Even if the first twelve positions are revealed, in at least one row the free upper endpoint is at least $5/\sqrt8+20/\sqrt{200}=9/\sqrt8>\sqrt{2\ln128}$. This illustrates the pair argument independently of the asymptotic tilt hypothesis.

Run this block with Python 3 from the repository root. It checks all head translations and all choices of the copied row in the order-64 reversal example, using the first eight tail positions for the reversals. The integer products in the second loop are in twelfths.

~~~sh
python3 -B - <<'PY'
from itertools import product

def sign(x, y):
    return (-1)**((x & y).bit_count())

hits = []
for z in product((-1, 1), repeat=7):
    rows = [x for x in range(16)
            if sum(a * sign(x, 8+j) for j, a in enumerate(z, 1)) >= 5]
    assert len(rows) == 1
    x, = rows
    assert all(sign(x, j) == sign(x+16, j) for j in range(9, 16))
    assert all(sign(x, j) == -sign(x+16, j) for j in range(16, 21))
    hits.append(x)
assert sum(x < 8 for x in hits) == 64

for r in range(64):
    tail = [sign(r, j) * (1 if j <= 8 else -1) for j in range(1, 64)]
    sums = [9 + sum(a * sign(x, j) for j, a in enumerate(tail, 1))
            for x in range(64)]
    assert sums[r] == -38
    assert max(abs(t) for x, t in enumerate(sums) if x != r) <= 26
print(len(hits), r+1)
PY
~~~

Expected output is `128 64`. These checks do not test the large-register circuit implementation.
