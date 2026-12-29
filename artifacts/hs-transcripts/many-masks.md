# Pooling relaxed sign selectors over changes of input

Consider [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with deterministic scalar probes of a raw sign Hadamard, including all setup and with unrestricted computation. There are two different uses of variation in the input.

* For a **given bank**, sufficiently many variations served by one transcript give the [partial projection](partial.md). A covering condition on the addresses of relaxed selectors lets a deterministic strategy obtain such a transcript without knowing the table or the cover.
* Requiring this type of overlap **universally** can already force identification. Even with no assumption about the paths for exact products, on a family hard to identify the addresses of single-input selectors must disclose nearly all the variation in the input, in a sense made precise below.

Neither conclusion proves that unrestricted HS has cheap probes or cheap arithmetic.

## A request and its passing magnitudes

Fix a bank with $1\le m\le d$, $u_i=x_i/\|x_i\|_2$ or zero, and one request $S,D$ from [the partial criterion](partial.md). Thus $n=|S|>0$ and $D$ is diagonal with $0\le D\le I$. At any transcript let
$$
 \mathcal T=\{(D(u_i\odot r))_S:i\le m,\ r\text{ a row of any compatible table}\},
 \qquad \|z\|_* = \max_{a\in\mathcal T}|a^\top z|.
$$
A magnitude vector $v\in[0,1]^S$ passes at $B$ if some signs $s$ give $\|v\odot s\|_*\le B$. Different vectors may have different signs. A relaxed selector at peak $B$ on the bank $(D u_i)_S\odot v$, extended by zeros, suffices since each modified input has norm at most one. The normalization in $\mathcal T$ is unchanged.

For $v\in\{0,1\}^S$, having $\exp(\delta n)$ distinct passing inputs gives that many distinct passing ternary vectors. By [the coupling argument](partial.md#ternary-vectors), this gives the required contraction whenever $B,1/\delta$ are polylogarithmic in $2d$.

There is also an **equivalence** up to polylogarithms. The existence of a positive contraction $G$ with trace at least $\rho n$ and
$$
                  \mathbb E\|G^{1/2}g\|_*\le w
$$
for standard Gaussian $g$, with $1/\rho,w$ polylogarithmic, is equivalent to at least $\exp(\delta n)$ passing magnitudes separated pairwise by $\eta\sqrt n$ in Euclidean distance, with $B,1/\eta,1/\delta$ polylogarithmic. One may insist on strictly positive multiples of $1/d$ up to one for all sufficiently large $d$.

Indeed, choose one passing signed point for each magnitude in a packing of size $N$. These points have at least the same separations. Take $X$ maximizing $g^\top X$ among them, with a fixed tie rule. Then $\|X\|_2^2\le n$ and
$$
 \mathbb E[g^\top X]\ge c\eta\sqrt{n\ln N}
$$
by [Gaussian comparison](converse.md#directions-for-all-surviving-rows) with $N$ independent normals of standard deviation $\eta\sqrt{n/2}$. The usual lower bound for the mean maximum follows, for example, by integrating the standard normal density over $[t,t+1]$ at $t=\sqrt{\ln N}/2$ and bounding the negative part by the absolute value of the first normal. For bounded $N\ge2$ use the first two normals. Apply [the implication from (4)](partial.md#obtaining-a-partial-projection-from-many-passing-vectors) with $a=c\eta\sqrt\delta$.

Conversely put $Y=G^{1/2}g$. With probability at least $1/2$ both $\|Y\|_*\le4(w+1)$ and $\|Y\|_\infty\le M=\sqrt{2\ln(8d)}$ hold by Markov and the Gaussian tails. Take $k=\lceil\rho n/2\rceil$ coordinates successively so that each conditional variance given earlier ones is at least $\rho/2$. Indeed conditioning on $j$ coordinates removes the projection onto a span of dimension at most $j$ in the Gaussian source, reducing the covariance trace by at most $j$ since $G\preceq I$. Previously chosen positions have zero conditional variance.

The joint density on these $k$ coordinates is bounded by $(\pi\rho)^{-k/2}$ by the conditional laws. Taking absolute values costs a factor at most $2^k$. Thus the probability that $|Y|$ is within $c_0\sqrt{\rho k}$ of any fixed vector is at most $4^{-k}$ for a sufficiently small absolute $c_0$, by projecting to these coordinates and using the ball volume bound $(C r/\sqrt k)^k$ at radius $r$. Greedy packing on the good event gives at least $4^k/2$ magnitudes at this separation. Divide by $M$, round each up to a positive multiple of $1/d$ and retain its previous signs. This adds at most $\sqrt n/d\le1$ to the peak since all tests have norm at most one. The separation is still $\Omega(\rho\sqrt n/M)$ for large $d$, and $4^k/2\ge2^k$. This proves the equivalence.

## Finding a shared transcript

Take a finite list of $N$ distinct variations and a deterministic relaxed selector for each. All selectors may use different policies. A **legal reply strategy** answers each probe as a function of the history of addresses and replies, leaving at least one compatible table. It is not told the variation. The compatible table can change along the play. Count the entire ordered sequence of addresses, including when it ends.

Suppose each selector uses at most $q$ probes. If on **every** legal reply strategy some sequence is used by at least $K$ variations, a deterministic depth-$q$ tree reaches a transcript on which at least $K$ variations pass. Indeed on that sequence the answers agree, and every compatible table replays every one of those selectors. If no such depth-$q$ tree existed, the opponent could maintain failure by backward induction. At each node where the goal cannot be forced in the remaining depth, every probe has some legal reply keeping that property. This gives a single legal strategy defeating every length-$q$ attempt, a contradiction. In particular, entropy at most $\ln(N/K)$ for the ordered sequence on a uniform variation suffices on each such strategy, since the largest atom is at least the negative exponential of entropy.

There is a criterion on **fixed actual tables** for selectors using $R\ge1$ batches. A batch is chosen in full before its answers arrive. Pad by empty batches. For each table separately, suppose all of the selectors' paths are covered by $L$ sets of at most $q_0$ cells each. A path is covered if **one** of the sets contains all its addresses. Neither the sets nor the assignment to them need be known. Then a deterministic strategy reaches a transcript serving at least
$$
                              N/L^R                                      \tag{1}
$$
variations in at most $Rq_0$ probes.

Start with all variations. At each batch, the retained selectors have all earlier answers available. Find by search a set of $q_0$ or fewer cells covering the next batches of as many retained selectors as possible, allowing previously read cells for free. Probe the set and keep those selectors. For any one completion of the current observations the hypothesized cover exists. Its next batches for the retained variations are exactly the ones considered in the search. Thus some set keeps at least a $1/L$ fraction. After the last batch all survivors replay. This argument does not predict any unobserved reply.

In fact if no strategy can serve $K<N$ variations within $Rq_0$ probes, some real table and some subfamily of at least $\sqrt{NK}$ variations have the following property. All earlier batches for the subfamily can be simulated from the same observations, yet **every** additional set of $q_0$ cells suffices for less than a $(K/N)^{1/(2R)}$ fraction of their next batches. Otherwise the same greedy strategy would retain at least $\sqrt{NK}$ through the last batch. This also limits how many batches can be covered up to $h$ extra addresses. For a set of size at most $q_0-h$ multiply the fraction bound by $(d^2+1)^h$, by listing and padding the extras.

For example, take all $2^n$ subsets. With $L\le 2^{n/(2R)}$, (1) supplies $2^{n/2}$ ternary vectors. Taking $R$ polylogarithmic and $q_0=\widetilde O(md)$ on each request gives the [sharp HS bound](partial.md) in $\widetilde O(md)$ probes **assuming** near-linear bounded integer products. One can instead take separated magnitudes and require $N/L^R\ge\exp(\delta n)$. Earlier observations only remove tests, and the request can be made adaptively. For a conclusion on this bank alone one only needs the hypothesis on requests arising in that construction. A universal loose selector already supplies the product assumption via [the half-support reduction](universal-leaf.md#a-necessary-condition-even-for-very-loose-signing-from-scratch).

## How much dependence is unavoidable on larger tables?

Here is a consequence of using a loose single-input selector uniformly across orders. Fix $0<\epsilon<1/2$. At order $d$ require just the raw bound
$$
               \|M(s\odot x)\|_\infty\le d^{1/2-\epsilon}\|x\|_2 .   \tag{2}
$$
Take any large admissible $t$, let $J$ be the least power of two with $d=Jt$ satisfying $d^\epsilon\ge t^5$, and use
$$
 M[(a,y),(b,j)]=W_J[a,b] A_b[y,j]
$$
with arbitrary independent raw order-$t$ Hadamards $A_b$. This is [the direct sum](../h-geometry/amplification.md#the-direct-sum). Each physical entry reads one inner entry up to a public sign. Take any nonempty $S\subseteq[t]$, $n=|S|$. Vary the input independently on the $Jn$ positions in the repeated support, zero elsewhere. Use either alphabet
$$
             \{0,1\}\quad\text{or}\quad\{t+1,\ldots,2t\},
$$
of size $b_0=2$ or $t$ respectively. The latter permits varying only the positive magnitudes on the support, within a factor of two.

Suppose the deterministic selectors for (2) cost $q=\widetilde O(d)$. For some $0<\delta\le1$ with $1/\delta$ polylogarithmic suppose, on every such request, one of the following conditions holds uniformly.

1. On every legal reply strategy, some ordered path is shared by at least $b_0^{\delta Jn}$ variations.
2. For $R$ polylogarithmic batches, on every fixed tuple of actual tables there is a cover as in (1) with $q_0=\widetilde O(d)$ and $L\le b_0^{(1-\delta)Jn/R}$.

Either suffices for **deterministic near-linear identification** at order $t$. Thus the first condition, together with cheap selectors, is equivalent to near-linear identification when required over all orders. In reverse, identify first independently of the variation, then choose signs by enumeration. The usual random-sign bound ensures (2) for sufficiently large orders. A dyadic-only statement gives the dyadic-only conclusion.

A third condition using fixed tables and allowing **arbitrary adaptivity** is
$$
       H(P\mid M=M_0)\le (1-\delta)Jn\ln b_0
                  \quad\text{for each fixed }M_0,                       \tag{3}
$$
where $P$ is the **unordered set** of addresses and the variation is uniform. This suffices for **zero-error randomized** identification in near-linear worst-case expectation. We do not infer the deterministic conclusion from (3).

### Extracting dimensions

At a physical transcript, in block $b$ let $U_b\subseteq\mathbb R^S$ be the subspace on which all remaining $A_b$ agree after zero extension. Write $k_b=\dim U_b$. Suppose a variation passes (2) at this transcript. Use its chosen signed vector separately in each block. In each inner output coordinate, the ranges of possible answers add at outer row zero since the compatible blocks are a Cartesian product. The total range there is at most $4t d^{1-\epsilon}$, since $\|x\|_2\le 2t\sqrt d$. Any block with signed vector outside $U_b$ contributes at least two in some coordinate by parity. Summing over the $t$ coordinates, at most
$$
                    2t^2d^{1-\epsilon}\le 2J/t^2
$$
blocks can be exceptional.

On each other block, at most $(2b_0)^{k_b}$ different magnitude vectors can occur, by projecting the possible signed vectors in $U_b$ injectively onto $k_b$ pivot positions. In particular this does not assume a fixed signing rule or exact products as outputs. With $h=\lfloor2J/t^2\rfloor$, the number of variations that pass at this transcript is at most
$$
                 (J+1)^h b_0^{nh}(2b_0)^{\sum_b k_b}.                  \tag{4}
$$
List the exceptional indices with padding, then allow arbitrary inputs there. Their locations can vary with the input. The first two factors cost $o(\delta Jn\ln b_0)$ in the logarithm uniformly in $S$, since $J$ is polynomial in $t$. Thus serving $b_0^{\delta Jn}$ variations forces $\sum_b k_b\ge\delta Jn/4$ for large $t$.

### From many blocks to one

Under condition 1 or 2, the preceding transcript arguments give a tree of depth $Q=\widetilde O(d)$ forcing this dimension sum. At least $\delta J/8$ blocks must reach $k_b\ge\delta n/8$. Let $p(S)$ be optimal deterministic depth on one unknown order-$t$ table to fix action on a subspace of $\mathbb R^S$ of dimension at least $\delta n/8$. Run the remaining-depth adversary separately in each block. Every probe admits a reply decreasing that block's optimal remaining depth by at most one. No other block is affected. Therefore $Q\ge (\delta J/8)p(S)$ and $p(S)=\widetilde O(t)$.

Iterate as in [the product argument](product-entropy.md#why-the-count-in-2-is-affordable). Start with $S=[t]$ and known action on the zero subspace. Maintain the direct sum of the known subspace with $\mathbb R^S$. Add the newly fixed subspace and remove its pivot positions from $S$. Injectivity there restores the direct sum and decreases $|S|$ by at least a $\delta/8$ fraction. After $O(\delta^{-1}\ln(2t))$ steps the table is known.

For (3), fix any actual tuple $M_0$. The unordered address set determines its answers on this tuple. Every variation with that set passes on every completion of just those cells, by replaying its own selector. Thus the conditional entropy of the variation given $P$ on this tuple is bounded by the expected logarithm of (4). By (3) it is at least $\delta Jn\ln b_0$. We obtain $\mathbb E\sum_b k_b\ge \delta Jn/4$ on **each tuple**.

For any distribution $\mu$ on one table, use $J$ independent draws and embed the supplied table in a uniformly chosen block, simulating the others for free from $\mu$. Draw the variation uniformly. Under $\mu$ the expected probes of the supplied table are at most $q/J$ by symmetry of the random embedding, and its expected fixed dimension is at least $\delta n/4$. Use just the observed inner cells for the credited dimension. Truncating after $\lceil 8q/(J\delta)\rceil$ probes and crediting zero on truncation loses at most $\delta n/8$ by Markov (with no loss at $q=0$).

By finite minimax there is a distribution of trees of that truncated depth attaining expected fixed dimension at least $\delta n/8$ for **every** supplied table. The payoff is the dimension determined by the actual cells at a leaf. There are finitely many tables and trees, and the preceding simulation against each $\mu$ is a mixture of such trees. Now iterate the pivot procedure. Conditionally on the history the expected remaining size shrinks by a factor at most $1-\delta/8$ each time. Summing the tail bound $\min(1,t(1-\delta/8)^j)$ gives the stated expected cost. Every terminating path identifies the actual table. This use of minimax supplies random choices for the strategy, whereas the remaining-depth adversary was enough for a deterministic conclusion under conditions 1 and 2.

In particular (3) implies $\log_2|\mathcal A_t|=\widetilde O(t)$ for the set $\mathcal A_t$ of possible order-$t$ tables. Take a uniform table independent of the tape. For almost every fixed tape the tree terminates correctly on all tables by finiteness. Its reply strings are a prefix code, so their mean length is at least the logarithm of the count. Average over tapes.

## Boundary examples

On [unknown Walsh pairs](pairs.md) with a flat input of width $2n$ take just the first member of each pair as $S$ and $D=I$. If $a$ orientations are known, a passing binary variation at $B$ can use at most $B\sqrt{2n}$ free positions, since an odd row can align them. Thus there are at most
$$
                  2^a\sum_{j\le B\sqrt{2n}}\binom{n-a}{j}
$$
such variations, subexponential in $n$ for polylogarithmic $B$ and $a=o(n)$. With four pairs, all free, $B=1$, exactly $1+4+6=11$ of the 16 variations pass. The exact worst peak is $|\operatorname{supp} v|/\sqrt{2n}$. With both members active instead, keeping the two signs of each pair equal permits a full flat mask at the **HS threshold** without any reads. With four pairs the optimum for the full flat input is $\sqrt 2$, above one. Pooling is sensitive to the request. This family itself needs at most $n$ orientation probes for identification.

Conversely, on a public Walsh table with hidden column signs, a selector for each binary variation can read the first row just on its active positions. It can then sign the modified bank by enumeration. All $2^n$ paths can differ as sets on **every** actual table, yet one cache of $n$ cells covers them in one batch. Counting paths without accounting for the cost of their union can miss this possibility.

The open question is whether one can obtain the needed variations on the requests for a **particular bank** while avoiding hypotheses that apply to all of the amplified requests. The conclusions here do not upgrade a black-box relaxed signing oracle. They use the scalar addresses of its implementation and consistency on all completions.
