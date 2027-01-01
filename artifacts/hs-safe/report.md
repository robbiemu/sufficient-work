# Predicting a positive fraction of Hadamard row sums

Let $t$ be dyadic, $0<\rho\le 1$ fixed and $g\le\sqrt t$ with $g\to\infty$ arbitrarily slowly if desired. Write $F(g)=(\log g)^2/\log\log g$, with logarithms in base two unless marked $\ln$. On a supplied raw sign Hadamard $A$ of order $t$ consider either task.

* Predict the row sums $A\mathbf 1$.
* On any prescribed half $S$, choose signs there, zero elsewhere, and predict the product $Au$ for that choice $u$.

Allow one real prediction per coordinate. Omitting a prediction counts as a miss. A hit means absolute error at most $\sqrt t/g$.

**Result.** There are constants $b,c>0$ depending only on $\rho$ such that for each task, $t$ and sufficiently large $g$ there is a distribution on tables with the following property. On any $N\ge1$ independent draws,
$$
 \Pr\big[\text{at least }\rho Nt\text{ hits and at most }cNt F(g)
             \text{ probes}\big]\le 2^{-bNt\log g}.                    \tag{1}
$$
Probes are scalar entries, including setup, with unrestricted computation. Algorithms can be randomized, adaptive and interleaved. All sign choices can be made jointly. The algorithm need not identify its hits.

In particular even reporting **any fixed positive fraction** of the exact answers with named erasures costs $\Omega_\rho(t F(t))$ in deterministic worst-case depth, by taking $g=\sqrt t$. Error $t^{1/2-\epsilon}$ for fixed $0<\epsilon<1/2$ still costs $\Omega_{\rho,\epsilon}(t F(t))$. This strengthens the [full signed-product bound](../hs-transcripts/spine.md) in the reporting requirement. It leaves [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.

Two points matter when very few rows have to be right. We charge the information about a shared intermediate vector only once to leading order. Then we estimate its entropy after rotating to the coordinates in which we have predictions. Estimating the missing final integers separately would cost too much.

## Giving each private input a spread of values

Set
$$
 T=2^{\lfloor(\log g)/6\rfloor},\quad L=\log T,\quad
 R=t/(2T),\quad p=R/T^8,\quad n=NRT=Nt/2 .
$$
The widths $T,R,p$ are dyadic integers for large $g$, since $t\ge g^2\ge T^{12}$ gives $p\ge T^3/2$. In one table use $T$ public transforms of width $R$, one for each input packet. Write $a$ for the number of active positions in each packet and $\Delta=\sqrt a/T$. Divide each public output by $\Delta$ and round to the nearest integer, breaking ties by a fixed rule. We want each integer to occur on at most $C R/T$ rows of that transform, for an absolute $C$.

For the signed task take $a=p$. Use the [public first digit](../h-geometry/half.md#a-public-first-digit)
$$
 P[(x,y),(b,j)]=W_p[x,b]\,\eta_{b,y}\,W_{T^8}[y,j]
$$
with raw Walsh factors, activating the columns $(b,0)$. For row sums take $a=R$ and $P=W_R\operatorname{diag}(\eta)$, with all positions active. We now fix the public signs $\eta$ to give the stated bound, simultaneously over the $2^p$ possible packet signings in the signed task.

For any fixed allowed input, draw the $R$ signs $\eta$ independently and fairly. The output divided by $\sqrt a$ is $O\eta$ for an orthogonal matrix $O$ consisting, up to ordering, of normalized Walsh blocks of width $a$ with fixed column signs. Take a smooth function $\phi$ between zero and one, equal to one on $[-1/2,1/2]$ and zero outside $[-1,1]$. For any integer $k$, put
$$
 f(\eta)=R^{-1}\sum_{j=1}^R\phi(T(O\eta)_j-k).
$$
This dominates the fraction rounding to $k$. Its expectation is $O(1/T)$ by the central binomial bound $O(1/\sqrt a)$ for a single atom of a sum of $a$ signs. There are $O(1+\sqrt a/T)$ atoms in the interval. Orthogonality gives $\|\nabla f\|_2=O(T/\sqrt R)$ and $\|\nabla^2 f\|_{\rm op}=O(T^2/R)$ everywhere. By Taylor expansion for each single sign flip $\eta^{(j)}$,
$$
 \sum_j (f(\eta)-f(\eta^{(j)}))^2=O(T^4/R).
$$

For completeness this gives $\Pr[f>\mathbb E f+1/T]\le\exp(-\Omega(R/T^6))$. For $Z=\exp(\lambda f)$, $\lambda>0$, let $\operatorname{Ent}(Z)=\mathbb E Z\ln Z-\mathbb E Z\ln\mathbb E Z$. Then $\operatorname{Ent}(Z)\le\sum_j\mathbb E\operatorname{Ent}_j(Z)$, where the subscript averages only sign $j$. After division by $\mathbb E Z$ this is the chain rule for relative entropy of the law tilted by $Z$ against the product law, conditioning each sign on all others instead of just its predecessors. Jensen bounds each two-point entropy by $\operatorname{Cov}_j(Z,\ln Z)$, at most $\lambda^2(\mathbb E_j Z)(f(\eta)-f(\eta^{(j)}))^2/2$ by the mean value theorem. Thus for $\psi=\ln\mathbb E Z$,
$\lambda\psi'-\psi\le O(\lambda^2 T^4/R)$. Integrate $(\psi/\lambda)'$ from zero and apply the exponential Markov inequality. Since $R/T^6=pT^2$, a union over signings and $O(1+T\sqrt R)$ possible bins gives the required $P$.

## Private cores and the integer proxy

Independently permute the rows of the public transform in each packet, with permutations to be fixed below. For each public output index apply a private order-$T$ core across packets. Use the [binary permutation layers](../hs-transcripts/spine.md#one-window-of-the-private-transform) with
$$
 D=\lfloor\rho L/4\rfloor,\qquad h=T/2^D,\qquad m=\log h=L-D .
$$
Each of $D$ layers independently and uniformly permutes moving labels on each length-$h$ line, then applies raw Walsh on one binary digit. Finish by raw Walsh on the label. The $R$ cores are independent. Pair this width-$RT$ construction with a public Walsh block of the same size, mixing the two outputs by raw Walsh of order two as in [half padding](../h-geometry/half.md#padding-the-support-and-returning-only-a-mask). Use all public positions for row sums and $RT-pT$ for the signed half, reindexing columns publicly. Scaled orthogonality and a unique route per entry give a raw Hadamard. Each probe is public or one core sign times a known sign.

Over all tables let $v$ be the length-$n$ input to the cores and $f$ its coordinatewise nearest integer after division by $\Delta$. Write $C_*$ for the block diagonal of all cores. For every choice of signs, scaled orthogonality gives
$$
 \|v\|_2^2=na,\qquad \|f\|_2^2=O(nT^2),\qquad
 \|C_*(f-v/\Delta)\|_2^2\le nT/4.                                    \tag{2}
$$
Indeed $C_*^\top C_*=TI$. Each pair of physical outputs is one private coordinate plus or minus a public contribution fixed by the transcript. From $\rho Nt$ hits, keep one hit per hit pair, on a set $J$ of at least $\rho n$ private rows. Subtract the public contribution and divide by $\Delta$ to get estimates $b_j$ there. As $\sqrt t/g\le\sqrt{p/T}\le\Delta\sqrt T$, (2) gives
$$
             \sum_{j\in J}|(C_*f)_j-b_j|^2=O(nT).                    \tag{3}
$$
A ternary label per private row suffices to identify which prediction to use or to mark a miss.

For each layer $i$ count repeats $E_i$ of the integer proxy entering it, counting multiplicity $k$ as $k-1$ on each line separately. Put $\gamma=\rho/16$. Fix one table's private wirings and one signing. Reveal any specified $\lceil\gamma R\rceil$ public output indices in order, exposing the corresponding rows of the independent packet permutations. Given earlier exposures, the next core's rounded input has independent entries with maximum atom at most $2C/T$, since at least half of each permutation remains. Call the core bad if it has at least $k=\lceil\gamma T\rceil$ repeats in some layer. Its conditional probability of being bad is at most
$$
 D\binom Tk (2Ch/T)^k=2^{-\Omega_\rho(TL)} .
$$
This is [the repeat estimate (12)](../hs-transcripts/spine.md#ensuring-few-repeats-under-conditioning). Match the $k$ positions to representatives outside the set on their lines. Their equations have rank $k$ through the invertible prefix, so conditioning off pivot coordinates gives the atom bound to the $k$th power.

Multiply these conditional bounds along the specified list. A union over at most $2^R$ lists in sorted order and at most $2^{pT}$ private signings gives failure probability $2^{-\Omega_\rho(RTL)}$. By averaging fix public permutations with this same bound over the private wirings. Outside failure, every signing has fewer than $\gamma R$ bad cores. Across $N$ tables a subset union bounds the probability of at least $\gamma N$ failing tables by $2^{-\Omega_\rho(nL)}$. Otherwise $E_i\le3\gamma n$ simultaneously for every layer and every signing.

## Charging the shared vector once

Fix the coins and cap the tree at $q$ probes. Let $E$ be the event in (1) with this cap, of positive probability, and $B=-\log\Pr(E)$. Write $P_0$ for the original law and $Q=P_0(\cdot\mid E)$. Use $Q$ for all entropies below. If $B$ is less than a sufficiently small multiple of $nL$, the preceding bad event still has probability $o(1)$, so $\mathbb E E_i/n\le3\gamma+o(1)$ for the transcript's signing.

Use the notation of [the window proof](../hs-transcripts/spine.md#one-window-of-the-private-transform), with $s=\lceil4\log D\rceil$ and $r=2^s$. Let $\tau$ be the transcript, $\Pi_i$ the private permutations at layer $i$, $K=\log(h!)/h=m-O(1)$, $V=nK$ and $c_i=V-H(\Pi_i\mid\tau,\Pi_{<i})$. Then $\sum_i c_i\le q+B$ by the entropy chain rule. At a window starting at $0\le i\le D-s$ fix its output bits $w$. Let $U=\Pi_i$. Collect in $W$ the transcript, preceding layers and the list of labels immediately after $U$ on probes routed to $w$. Write $\delta_w$ for the entropy of the list given the other data in $W$. At step $1\le l<s$ take $M_l$ to be layer $i+l$ restricted to the first $l$ output bits matching $w$. Write $M=(M_l)_l$, $C_l=(W,M_{<l})$ and
$$
 d_l=2^{-l}V-H(M_l\mid C_l,U).
$$
The label list is fixed by the transcript and layers through $U$. Thus [equations (2) and (3)](../hs-transcripts/spine.md#one-window-of-the-private-transform) give $\mathbb E_w d_l\le2^{-l}c_{i+l}$ and $\mathbb E_w\delta_w\le mq/r$ for uniform $w$.

Let $Y_w$ be the integer vector on that slice just after the window. Put $a_w=H(Y_w\mid W,M)$. Draw $U,U'$ independently from the conditional law given $W,M,Y_w$, preserving the individual marginals. Define
$$
 J_l=I(U;U'\mid C_l),\qquad
 D_l=2^{-l}V-H(M_l\mid C_l,U,U').
$$
Here $C_s=(W,M)$. The chain rule gives
$$
 D_l=d_l+I(M_l;U'\mid C_l)+J_{l+1}-J_l
       \le2d_l+J_{l+1}-J_l .
$$
Indeed the marginal of $U'$ agrees with that of $U$, and $H(M_l\mid C_l)\le2^{-l}V$. Since the weights increase and $J_s\le a_w$ by conditional independence,
$$
 \sum_{l=1}^{s-1}2^{l+1}D_l
 \le 2\sum_{l=1}^{s-1}2^{l+1}d_l+r a_w .                             \tag{4}
$$

The difference of the two runs is zero at the end of the slice. [Equations (5), (8) and (9)](../hs-transcripts/spine.md#entropy-of-the-difference-along-the-spine) give
$$
 K\le m\mathbb E E_i/n+O(s\log(2m))
   +\frac{4(c_i+\delta_w+\sum_l d_l+a_w)+\sum_l2^{l+1}D_l}{n}.
$$
Those estimates only use the transcript-fixed input, the stated line sizes and the two draws. In particular they do not require $D$ to be half the number of bits. Substituting (4), averaging over $w$ and then $i$, and using $\sum_i c_i\le q+B$ yields
$$
 K\le (3\gamma+o(1))m
   +(1+4/r)\max_i\frac{\sum_w a_w}{n}
   +O\left(s\log(2m)+\frac{s(q+B)}{n(D-s+1)}+\frac{mq}{rn}\right).     \tag{5}
$$
The coefficient of the slice entropies tends to one even for small $\rho$.

## What a hit saves

Fix $i$ and let $G_w$ denote the private permutations after the window in slice $w$. Put $\mathcal F=(\tau,\Pi_{<i+s})$. Under $P_0$, given $\mathcal F$, the $G_w$ are independent and the law of each depends only on its own $W,M$. Indeed each reply on a fixed adaptive path constrains just its tail, whose incoming label is determined by the list in $W$ and the intervening $M$. This is the [factorization in (4) of the window proof](../hs-transcripts/spine.md#cost-of-requiring-common-values).

Conditioning on $E$ can destroy this independence. With relative entropy in bits, the chain rule and subadditivity give
$$
 \begin{aligned}
 B=D_{\rm KL}(Q\|P_0)
 &\ge\sum_w\mathbb E_Q D_{\rm KL}
   \big(Q(G_w\mid\mathcal F)\,\|\,P_0(G_w\mid W,M)\big)\\
 &\ge\sum_w I_Q(G_w;\mathcal F\mid W,M)
 \ge\sum_w I_Q(G_w;Y_w\mid W,M).
 \end{aligned}                                                       \tag{6}
$$
For the second inequality insert $Q(G_w\mid W,M)$ as intermediate law. The last uses that $Y_w$ is fixed by $\mathcal F$.

It remains to bound $\sum_w H(Y_w\mid W,M,G_w)$. Reveal the ternary labels on each slice for a total entropy cost at most $n\log 3$. Given the tail, its map on $Y_w$ is $\sqrt{T/2^{i+s}}$ times an orthogonal map $O_w$. Divide (3) by $T/2^{i+s}$. The squared error of the resulting predictions for $O_wY_w$ on hit coordinates sums over slices to $O(n2^D)$. On all coordinates the total squared norm is $2^{i+s}\|f\|_2^2=O(nT^2 2^D)$.

Add independent uniform noise on $[-1/2,1/2]$ to each coordinate of $Y_w$ before applying $O_w$. Conditional on all the revealed data for that slice, the resulting differential entropy in bits equals the original discrete entropy. The unit cubes around integer vectors have disjoint interiors and rotation preserves volume. Both squared-error bounds above still hold since the total noise energy is at most $n/4$.

Use a product Gaussian reference for this rotated vector, centered at the predictions on hits and at zero elsewhere, with variances $2^D$ and $T^2 2^D$ respectively. The entropy is at most the expected negative log density. Each coordinate costs half the log variance plus $O(1)$ and a constant times the expected squared error divided by the variance. The latter terms sum to $O(n)$ even though the conditioning data differ by slice, by averaging back to $Q$ and using the two total bounds. At most $(1-\rho)n$ coordinates need the larger variance. Hence (6) gives
$$
             \sum_w a_w\le B+n\big((1-\rho)L+D/2+O(1)\big).             \tag{7}
$$

Since $m=L-D$, the gap
$$
 m-3\gamma m-(1-\rho)L-D/2\ge 7\rho L/16
$$
is positive. In (5) the coding term is $o(L)$ and $r\ge D^4$. Equations (5) and (7) therefore rule out simultaneous $B\le b' n L$ and $q\le c'nL^2/\log L$ for sufficiently small positive constants depending on $\rho$. This proves (1) since $L=\Theta(\log g)$ and $n=Nt/2$. Average over the independent coins to remove the fixing.

## How much amplification is enough?

For $0<\rho<1$ let $q_{\rho,g}(t)$ be the optimal deterministic depth to name at least $\rho t$ rows with guaranteed hits for the signed half. For dyadic $B_0$, set $d=B_0t$, $\lambda=\sqrt{2\ln(4d)}$. The deterministic depth $Q(d)$ to select just an HS mask on one prescribed half satisfies
$$
 Q(d)\ge\left(B_0-\frac{\lambda g\sqrt{B_0/2}}{1-\rho}\right)q_{\rho,g}(t).
$$
Use the [direct sum](../h-geometry/amplification.md#the-direct-sum) of $B_0$ independent private tables with a repeated half and public outer Walsh. Reindex to the prescribed half. On each probe keep a nonempty branch decreasing that block's optimal remaining reporting depth by at most one. At a leaf fix the returned signing. The surviving families are Cartesian, so in each inner row the response widths add in outer row zero to at most $2\lambda\sqrt{B_0t/2}$. Thus at most $t\lambda g\sqrt{B_0/2}$ block-row pairs have width greater than $2\sqrt t/g$. Every other pair admits its midpoint as a guaranteed prediction. A block with positive remaining depth needs more than $(1-\rho)t$ wide rows. Every other block has cost at least $q_{\rho,g}(t)$.

Taking $B_0=\Theta_\rho(g^2\log t)$ with a sufficiently large constant retains at least half the blocks. For $g=t^\epsilon$ a hypothetical $\Omega(t^{1+\delta})$ lower bound on this signed reporting task would force $\widetilde\Omega(d^{1+\delta/(1+2\epsilon)})$ probes on the resulting widths. For growing polylogarithmic $g$ the full exponent $1+\delta$ would transfer up to logarithms. An approximate unsigned row-sum bound alone would require an additional reduction. Equation (1) supplies only the polylogarithmic factor $F(g)$.

## Example and scope

For two order-two Walsh blocks take private input $(1,0)$ and public input $(0,1)$. Their products are $(1,1)$ and $(1,-1)$. The mixed blocks give $(2,0)$ and $(0,2)$. Correct predictions of the first entry in both blocks recover the same private value $1$ twice. Flipping the second private row preserves those predictions. This is why two hits in four physical rows may certify only one in two private rows.

The growing precision matters. Predicting zero at tolerance $2\sqrt t$ already hits at least three quarters of all row sums by Parseval. Also, allowing free choice of signs on **full** support would let a reporter read a single row and use it as the word, fixing the product by orthogonality. The signed half avoids that shortcut. The lower bound concerns products. It supplies no super-near-linear lower bound on choosing a mask alone.
