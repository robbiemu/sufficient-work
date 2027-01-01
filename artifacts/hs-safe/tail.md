# A sparse set of large coordinates with comparable energy in the tail

Let $d$ be dyadic, $u$ a fixed real unit vector, and $\Lambda\ge 1$ the allowed peak in raw sign units. On a supplied sign Hadamard $A$ the task is to return a mask $z\in\{\pm1\}^d$ with $\|A(u\odot z)\|_\infty\le\Lambda$. For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) one can take any one normalized member of a bank of size $m$ and $\Lambda=\sqrt{2\ln(4md)}$. We count deterministic worst-case scalar entry probes, including setup, with unrestricted computation. Logs are in bits unless marked $\ln$. Put $F(x)=(\log x)^2/\log\log x$ for large $x$.

**Result.** Suppose $s\le d/2$ coordinates have magnitudes at least $b>0$ and a disjoint pool of $d/2$ coordinates has squared norm $\tau^2$. Let $G=sb/\Lambda\to\infty$, arbitrarily slowly. For an absolute constant $c_0>0$, if
$$
     0<\alpha\le 1,\qquad \alpha\tau^2\le sb^2,\qquad
     \tau^2\le c_0 d b^2,
$$
then the probe cost is
$$
                          \Omega\big(\alpha d F(G)\big).                 \tag{1}
$$
The constant is absolute. In particular, if $\tau^2\le Csb^2$ for fixed $C\ge1$ and $s\le c_0 d/C$, take $\alpha=1/C$. This gives $\Omega_C(dF(G))$ even when the pool has as much energy as the selected large entries. For $s=o(d)$ the size restriction in this corollary holds eventually.

We put one large coordinate in each of half the packets in a block. A public Walsh transform on each packet sends its large entry to every private copy. Using a small fraction of the pool makes the perturbation small in total squared norm. Individual private sums can still change by much more than one large entry. We prove a lower bound for **predicting** the actual products by measuring entropy at a fixed resolution and restarting the rounding inside each short window of the transform.

## A reporting problem with real inputs

Let $D\to\infty$, $T=2^{8D}$, $h=2^{7D}$, $m_0=\log h$, and $n=WT$ for any positive integer $W$. Use $W$ independent order-$T$ [signed binary transforms](../hs-transcripts/path-spread.md). Each starts with $2^D$ lines of $h$ moving labels. Each of $D$ layers applies independent uniform signed permutations on the lines, then raw two-point Walsh on a fresh binary digit. A final raw Walsh acts on the label within each line. Every entry follows one path and each stage is scaled orthogonal, so each transform $A_\omega$, $1\le\omega\le W$, is a raw sign Hadamard. Let $C_*$ be their block diagonal matrix.

Fix
$$
             \beta=1/64,\qquad \epsilon=2^{-12},\qquad \sigma=2^{-10}.
$$
There is a prescribed half $S\subset[T]$ with the following property. Let $\mathcal X$ be any fixed nonempty family of at most $2^n$ real vectors of length $n$. Each $x\in\mathcal X$ must be within $\epsilon\sqrt n$ in Euclidean distance of a concatenation of $W$ vectors having signs on $S$ and zeros elsewhere. The signs can differ between copies.

For an absolute $\zeta>0$, **choosing any $x\in\mathcal X$ and approximating $C_*x$ on any named set of at least $(1-\zeta)W$ whole copies**, with absolute error at most $\sigma$ in every reported coordinate, requires
$$
                        \Omega(nD^2/\log D)                             \tag{2}
$$
worst-case probes to the individual $A_\omega$. The tree must always be correct. It may interleave the probes and choose $x$ and the copies at the end. The bound is uniform in $W$.

### One half works at every prefix

For a fixed orthogonal $T$-square matrix $U$, count vectors $v$ signed on a half and zero elsewhere for which at most $k=\lfloor\beta T\rfloor$ entries of $Uv$ exceed $\beta$ in magnitude. Choose $k$ positions containing these entries. On them use a $\beta\sqrt T$-net of the radius-$\sqrt T$ ball of size at most $(1+2/\beta)^k$, by packing disjoint balls of half the mesh. Off them the norm is at most $\beta\sqrt T$. Thus vectors assigned to the same center on the same set are within $4\beta\sqrt T$ of each other, by orthogonality. Differing entries of the ternary vectors differ by at least one. The count is at most
$$
   \binom Tk(1+2/\beta)^k
       \sum_{j\le16\beta^2 T}\binom Tj 2^j
       \le 2^{-\Omega(T)}\binom T{T/2}.
$$
Indeed the exponent per site is at most
$H_2(\beta)+\beta\log(1+2/\beta)+H_2(16\beta^2)+16\beta^2+o(1)<1/2$,
where $H_2$ is binary entropy.

Apply the count to each normalized prefix through $i$ binary layers, $0\le i\le D$, of one fixed wiring. Each bad vector identifies its half. A union over $D+1$ prefixes and averaging over random wirings fix a half $S$ for which the probability of **any** bad signing at any prefix in one copy is $2^{-\Omega(T)}$. By Markov, with probability $1-o(1)$ at least half the $W$ copies avoid all these failures. This argument needs no union bound over $W$.

Write $f_i$ for the actual array after $i$ raw binary layers on $x$, so $f_0=x$. For every $x\in\mathcal X$ we have $\|x\|_2\le\sqrt n$ and $\|f_i\|_2^2\le n2^i$. On the preceding good event the nearby signed halves give more than $\beta n/2$ entries above $\beta$ in absolute value in the normalized prefix. The normalized perturbation has norm at most $\epsilon\sqrt n$, so at most $4\epsilon^2 n/\beta^2$ entries change by more than $\beta/2$. Consequently at every prefix, simultaneously for the entire family,
$$
              \#\{j: |f_i(j)|\ge 2^{i/2}\beta/2\}\ge n/256 .           \tag{3}
$$

### Entropy at a fixed resolution

For a finite real law $X$ let
$$
 \mathcal H(X)=h_{\rm diff}(X+N)-\log\sigma
             =\int_0^1 H\big(\lfloor X/\sigma+\theta\rfloor\big)\,d\theta ,
$$
where $N$ is independent and uniform on $[0,\sigma]$, $h_{\rm diff}$ is differential entropy and $H$ is discrete entropy. The fractional part of $(X+N)/\sigma$ is uniform and independent of $X$. Given fractional part $r$, its integer part is $\lfloor X/\sigma+1-r\rfloor$ almost surely. Splitting the density into unit intervals proves the identity.

For jointly distributed finite $X,Y$, let $Z=X+Y+N$ with independent noise. Then
$$
 \mathcal H(X+Y)-\tfrac12\big(\mathcal H(X)+\mathcal H(Y)\big)
 \ge \tfrac12\big(I(Z;X)+I(Z;Y)\big)-I(X;Y).                           \tag{4}
$$
Indeed $h_{\rm diff}(Z\mid X)=h_{\rm diff}(Y+N\mid X)$ and $I(Y+N;X)\le I(Y;X)$, with the same argument exchanging the inputs.

If both marginals are symmetric and one, say $X$, has $\Pr(|X|\ge4\sigma)\ge\delta=1/1024$, the left side of (4) is at least $\kappa-2I(X;Y)$ for an absolute $\kappa>0$. Here is the translation argument, adapting [the real-line gain](../hs-transcripts/two-values.md#an-entropy-gain-on-the-real-line). Suppose all three mutual informations in (4) are below $\xi$. The $X$-average total variation between the law of $Y+N+x$ and that of $Z$ is at most $2\sqrt\xi$. Compare each to the conditional law of $Z$ given $X=x$, using the relative entropy bound on squared total variation and Cauchy–Schwarz. For small enough fixed $\xi$, Markov and intersection with the reflected set give a symmetric subset of the support of $X$ of mass at least $1-\delta/2$ where all these distances are at most $1/100$. Also some translate of $X+N$ is within $1/100$ of $Z$ by the exchanged argument.

Take the largest absolute value $R$ in that subset. Then $R\ge4\sigma$ and both $R,-R$ belong to it. Thus the law of $Y+N$ changes by at most $2/100$ under translation by $2R$. A translate of $X+N$ is within $2/100$ of a translate of $Y+N$, so $X+N$ changes by at most $6/100$ under $2R$ and $12/100$ under $4R$. This contradicts its mass at least $1-\delta/2$ in $[-R,R+\sigma]$, disjoint from the translate of that interval by $4R$. This proves the gain with $\kappa=\xi/2$ by (4).

### Applying the gain to random matches

For each line take the law of a uniform entry times an independent fair sign. Let $H_i$ be the average $\mathcal H$ of these symmetric line laws for $f_i$. To bound dependence in the matches, round to nearest at mesh $\sigma 2^{-D}$ with ties away from zero, replacing magnitudes above $2^D$ by zero before rounding. This odd map has alphabet size $M=O(2^{2D})$. It is only used for the analysis of one merge at a time.

Fix $x$ before drawing the wirings. For a pair of input lines let $\mu,\nu$ be the symmetric laws after this rounding, and $\pi$ the empirical joint law of their rounded entries in matched order after the signed permutations. Put $J=D_{\rm KL}(\pi\|\mu\otimes\nu)$ in bits. The [signed type estimate](../hs-transcripts/path-spread.md#entropy-in-the-moving-labels) gives
$$
 \mathbb E[2^{hJ}\mid\text{preceding layers}]\le(h+1)^{M^2+2M}.
$$
It only uses a finite alphabet closed under negation. In fact each permuted line has the independent-draw law conditioned on the counts of its absolute values. Those integer mean counts have probability at least $(h+1)^{-M}$ since they maximize the multinomial probability. Before conditioning, each joint type has probability at most $2^{-hJ}$ and there are at most $(h+1)^{M^2}$ types.

With $J_i$ the average over the $n/(2h)$ pairs at layer $i$, conditional independence and iteration give
$$
 \mathbb E\,2^{(n/2)\sum_{i<D}J_i}
    \le 2^{O(Dn M^2\log(h+1)/h)}=2^{o(n)} .
$$
Markov and a union over at most $2^n$ inputs ensure $\sum_iJ_i\le6$ simultaneously with probability $1-o(1)$.

For either output line, draw a uniform matched pair, negate the second component for the difference line, and apply a common independent fair sign to both. The rounded pair has marginals $\mu,\nu$ and mutual information at most $J$ by convexity of relative entropy against the invariant product law. Its sum gives the symmetric law of the corresponding output formed from rounded inputs.

Apply (4) to these rounded pairs. Restoring the true inputs and outputs in just the three $\mathcal H$ terms on the left costs $o(1)$ in the average over pairs, uniformly in $i$ and $x$. To see this, couple each entry and its rounded version, using the same shift $\theta$ in the entropy integral. Two real values at distance $v$ give different integer bins with probability at most $\min(1,v/\sigma)$. The fraction truncated is at most $2^{i-2D}\le2^{-D}$ by the energy bound. Elsewhere one input changes by at most $\sigma 2^{-D}$ and a sum or difference by at most twice that. Thus the mean mismatch probability is $O(2^{-D})$ for inputs and outputs. For a fixed line and shift each law has at most $2h$ atoms. A mismatch of probability $p$ changes entropy by at most $H_2(p)+p\log(2h)$ by encoding the mismatch flag and the new symbol on a mismatch. Concavity proves the asserted average bound.

By (3), after truncation and rounding at least $1/512$ of all entries have magnitude at least $4\sigma$ for large $D$. A fixed positive fraction of pairs therefore have a marginal meeting the $\delta$ test. Apply the stronger gain there and (4) elsewhere. On the intersection of the two good events,
$$
                  H_{i+1}\ge H_i+c_1-2J_i-o(1)
$$
for an absolute $c_1>0$. Since $H_0\ge0$, this gives $H_i=\Omega(D)$ for $D/2\le i\le D$ for every allowed $x$.

For each $i$ form the integer vector
$$
                          z_i=\lfloor f_i/\sigma\rfloor .
$$
The empirical entropy of a line of $z_i$ is at least the corresponding symmetric $\mathcal H$ minus two. Given the unshifted floor, the extra sign costs at most one bit and the shifted floor for that sign has at most two possibilities. Let $p_i$ be the expected average empirical entropy of the lines of $z_i$, for $x$ chosen by the tree. The simultaneous estimates give
$$
                      p_i=\Omega(D)\qquad(D/2\le i\le D).               \tag{5}
$$
Expectations here and below use the original product law of the wirings. There is no conditioning on the good events.

### Rounding anew at the start of each window

Take a deterministic reporting tree of worst-case depth $q$ with transcript $\mathcal T$. We give the window calculation to specify where $z_i$ can depend on the prefix. Use $a=\lceil4\log D\rceil$ and $r=2^a$. For a window starting at $0\le i\le D-a$ apply just its $a$ raw layers to $z_i$. Write $Y_w$ for the resulting integer array restricted to window output bits $w\in\{0,1\}^a$, across all $W$ copies. The $z_i$ used in different windows need not be successive states of a common integer computation.

Let $\Pi_j$ denote all signed permutations at layer $j$,
$K=1+\log(h!)/h=m_0+O(1)$, $V=nK$, and
$c_j=V-H(\Pi_j\mid\mathcal T,\Pi_{<j})$. The entropy chain rule gives $\sum_j c_j\le q$. Fix $i,w$ and set $U=\Pi_i$. Record the moving label and accumulated sign just after $U$ on each probe with output bits $w$, in transcript order, as a list $L_w$. Write
$$
 B=(\mathcal T,\Pi_{<i},L_w),\qquad
 \delta_w=H(L_w\mid\mathcal T,\Pi_{<i}).
$$
The transcript fixes $x$ and the preceding layers then fix $z_i$. The list is fixed given these data and $U$. For $1\le l<a$ let $M_l$ be layer $i+l$ restricted to lines matching the first $l$ bits of $w$ in this window. Put $M_*=(M_l)_{1\le l<a}$ and
$$
 d_l=2^{-l}V-H(M_l\mid B,U,M_{<l}),\qquad
 b_w=H(Y_w\mid B,M_*).
$$
For uniform $w$, $\mathbb E_w\delta_w\le(m_0+1)q/r$ by the list lengths, and $\mathbb E_w d_l\le2^{-l}c_{i+l}$ by conditioning on the full preceding layers and using the partition of layer $i+l$ into $2^l$ restrictions. These are the [window estimates](../hs-transcripts/spine.md#one-window-of-the-private-transform).

Draw $U,U'$ independently from the conditional law given $B,M_*,Y_w$, retaining the original marginal with these data for each draw. Then
$$
 H(U,U'\mid B)\ge 2(V-c_i-\delta_w-\textstyle\sum_l d_l-b_w).
$$
Indeed disclosing $L_w$ costs at most $\delta_w$ and $I(U;M_*\mid B)\le\sum_l d_l$. With $C_l=(B,M_{<l})$, $I_l=I(U;U'\mid C_l)$ and $D_l=2^{-l}V-H(M_l\mid C_l,U,U')$, the chain rule gives
$$
 D_l=d_l+I(M_l;U'\mid C_l)+I_{l+1}-I_l
       \le 2d_l+I_{l+1}-I_l .
$$
The last inequality uses the common marginal. Since $C_a=(B,M_*)$ and $I_a\le b_w$ by conditional independence given $Y_w$ and $C_a$, [telescoping with increasing weights](report.md#charging-the-shared-vector-once) gives
$$
                 \sum_l 2^{l+1}D_l\le 2\sum_l 2^{l+1}d_l+r b_w .
$$

Let $e_l$ be the expected average empirical entropy on the difference lines after $l$ window steps, keeping the first $l$ output bits of $w$. Both draws have the same $Y_w$, so $e_a=0$. The [signed line calculation](../hs-transcripts/path-spread.md#reading-the-two-draw-bound-with-empirical-entropy) gives
$$
 \begin{aligned}
 e_1&\ge p_i-4(c_i+\delta_w+\textstyle\sum_l d_l+b_w)/n-O(\log(2m_0)),\\
 e_{l+1}&\ge e_l-2^{l+1}D_l/n-O(\log(2m_0))\qquad(1\le l<a).
 \end{aligned}
$$
For the first inequality choose the higher-entropy input line of each pair. The choices are fixed by $B$. Given $B,U'$ and the unselected permutations of $U$, the selected permutations retain at least $V/2-2(c_i+\delta_w+\sum_l d_l+b_w)$ bits. For later steps, given $C_l,U,U'$, choose the higher-entropy difference line and disclose the unselected permutations of $M_l$. The selected ones retain at least $2^{-l-1}V-D_l$ bits. In both cases the new line is a signed permutation of a known line $X$ plus a fixed array. With empirical entropy $p(X)$, the permutation ambiguity costs at most $h(m_0+2-p(X))$ bits by counting multiplicities of absolute values and allowing all sign bits. The [line code](../hs-transcripts/spine.md#entropy-of-the-difference-along-the-spine) bounds the new line's entropy by $h$ times its expected empirical entropy plus $O(h\log(2m_0))$, including a sign bit for each representative and rare entry. Combining these bounds gives the two inequalities. Only the input to this particular window has been used.

Sum over $l$ and average over $w$ and then $i$. Each $c_j$ occurs in at most $a$ windows. We obtain
$$
 \frac{\sum_{i=0}^{D-a}p_i}{D-a+1}
 \le O\left(a\log(2m_0)+\frac{aq}{n(D-a+1)}
     +\frac{(m_0+1)q}{rn}+\max_i\frac{\sum_w b_w}{n}\right).            \tag{6}
$$

### Charging the unreported copies

Let $G_w$ denote the private permutations after the window on the paths with bits $w$. As in the [conditional tail factorization](../hs-transcripts/spine.md#cost-of-requiring-common-values),
$$
                         b_w=H(Y_w\mid B,M_*,G_w).
$$
Indeed, given $\mathcal T$ and all layers through the window, the conditional law of $G_w$ depends only on $B,M_*$. Along a fixed adaptive path, each reply constrains only its own tail, whose incoming label and multiplier are determined by $L_w$ and $M_*$. The tails were independent before these constraints. Since $Y_w$ is fixed by the transcript and the layers through the window, this proves the identity.

In a reported copy use the tail inverse, including the final label Walsh, on the predictions with bits $w$. Each inverse raw Walsh has absolute row sum one and inverse signed permutations preserve the peak. Thus the prediction error at the window exit is at most $\sigma$. After division by $\sigma$, the effect of replacing $f_i/\sigma$ by $z_i$ at the start of the window is at most $2^a$ per coordinate. Hence each corresponding integer of $Y_w$ lies in a known interval of radius $1+2^a$ and costs at most $a+O(1)$ bits. Rounding at layer zero instead could introduce an error of order $2^{i+a}$.

For example, take eight entries equal to $3\sigma/4$ and three layers of raw Walsh additions with identity permutations. The all-plus output is $6\sigma$. Taking floors in units of $\sigma$ at the input gives eight zeros. Starting a one-step window after the second layer gives two summands of exactly three units each on the all-plus path.

The transcript identifies the unreported copies. Across all $w$ they account for at most $\zeta n$ integers. Use a common reference probability on $\mathbb Z$ proportional to $\exp(-k^2/2^D)$. Its normalizing constant is at most $1+\sqrt{\pi 2^D}$ by integration. Each missing integer $k$ thus costs at most $D/2+O(1)+k^2/(2^D\ln 2)$ in negative log probability. For every realization,
$$
 \sum_w\|Y_w\|_2^2=2^a\|z_i\|_2^2
      \le 2^a(2\|f_i\|_2^2/\sigma^2+2n)=O(n2^D)
$$
since $i+a\le D$. Apply the cross-entropy bound conditionally for each $w$ and average back to the original law. The energy terms sum to $O(n)$ even though the conditioning data vary with $w$. Together the two codes give
$$
                         \sum_w b_w\le n(a+\zeta D/2+O(1)).
$$
This is where a uniform bound on individual missing entries could lose a factor depending on $W$.

By (5) the left side of (6) is $\Omega(D)$. Choose $\zeta>0$ sufficiently small to absorb the term proportional to $\zeta D$. As $r\ge D^4$ and $m_0=7D$, inequality (6) proves (2).

## From a fixed vector to independent blocks

Bin the $s$ selected magnitudes into intervals $[B_j,(1+\epsilon)B_j)$ with $B_j=b(1+\epsilon)^j$, $j\ge0$. There is a bin with $k$ entries and left endpoint $b_*$ satisfying
$$
              kb_*\ge\nu sb,\qquad kb_*^2\ge\nu sb^2,\qquad
              \nu=\epsilon/(2(1+\epsilon)).
$$
Otherwise summing $\nu sb/B_j$ over the bins bounds their total count by $s/2$. In particular $k\ge(\nu G\Lambda)^2$ by normalization.

Take $D=\lfloor(\log G)/32\rfloor$, $T=2^{8D}$ and $J=\lfloor k/T\rfloor$. Set $c_0=\epsilon^2/32$, $\eta=\nu c_0$, and take $W$ the largest dyadic integer at most $\max(1,\eta\alpha d/k)$. For sufficiently large $G$,
$$
       \eta\alpha d/4\le JWT\le d/2,\qquad
       W\tau^2/(db_*^2)\le\max(c_0,\eta/\nu)=c_0 .
$$
The volume bounds use $k/(2T)\le J\le k/T$ and $k\le d/2$. The second inequality uses the separate pool bound if $W=1$. The number $L=d/(WT)$ is a dyadic integer.

Use $J$ blocks of $T$ packets of length $W$ each. In every block put a member of the chosen bin at position zero of each packet in $S$, the prescribed half from (2). This needs $JT/2\le k$ entries. Fill the other seats from the smallest magnitudes in the pool. The total squared norm of all these fillers is at most $2JWT\tau^2/d$ by their mean. At least $J/2$ blocks thus have filler energy at most $4WT\tau^2/d$ each. Use those as the private blocks. All other blocks are public and all unused entries fill the remaining seats. The placement is realized by a public permutation of table columns, keeping the original physical vector fixed. Absorb its original signs into the mask.

Within a private block first apply a public raw Walsh $W_W$ to each packet. Across packets apply $A_{\ell\omega}$ at output $\omega$ of that Walsh, independently for every block $\ell$ and copy $\omega$. Finish by a public raw Walsh $W_L$ across blocks at each inner output. Public blocks can use the same format with fixed transforms. A physical entry is
$$
       W_L[c,\ell]\,A_{\ell\omega}[y,j]\,W_W[\omega,v]
$$
from packet position $(\ell,j,v)$ to $(c,\omega,y)$. The unique route and scaled orthogonality give a raw sign Hadamard of order $d$. Each probe costs at most one private sign.

After the first Walsh, divide the private input by $b_*$. Its family over all masks has at most $2^{WT}$ members. The ideal signed half, repeated across copies, comes from replacing the selected magnitudes by $b_*$ and all fillers by zero. Since the first column of $W_W$ is all positive, and squared errors scale by $W$, the actual squared distance from that repeated half is at most
$$
          W\left(T\epsilon^2/2+4WT\tau^2/(d b_*^2)\right)
                        \le \epsilon^2 WT .
$$
This verifies the hypotheses of (2) for each private block.

Run the [remaining-depth adversary](../h-geometry/amplification.md#the-direct-sum) separately in each such block for its reporting task. For a private query choose a nonempty answer branch decreasing the optimal remaining worst-case depth by at most one, possible by the decision-tree recurrence. At every fixed transcript the surviving block families form a Cartesian product. At a successful leaf fix the chosen mask. Any block of positive remaining depth must have more than $\zeta W$ copies with some true output coordinate of range greater than $2\sigma b_*$. Otherwise the induced input and midpoints of the narrow ranges, divided by $b_*$ for the predictions, would solve the reporting problem with zero more reads.

For each inner output $(\omega,y)$ the ranges of the true block contributions add in outer row zero. Their sum is at most $2\Lambda$ since that mask must succeed on every completion. Summing over all $WT$ inner outputs bounds the number of positive-depth blocks by
$$
                   \frac{\Lambda T}{\zeta\sigma b_*}=o(J),
$$
as $T^2\Lambda/(k b_*)\le T^2/(\nu G)\to0$. Each of the remaining private blocks requires at least the probes in (2). Since $JWT\ge\eta\alpha d/4$ and $D=\Theta(\log G)$, this proves (1).

## Example and boundary

Take $d$ a power of $16$ and $s=d^{1/4}$. Give $s$ positions magnitude $1/\sqrt{2s}$ and the others $1/\sqrt{2(d-s)}$. The large set has squared norm $1/2$, and a pool of $d/2$ ordinary positions has squared norm $d/(4(d-s))$, tending to $1/4$. With $\Lambda=\sqrt{2\ln(4d)}$, we have $G=d^{1/8}/(\sqrt2\Lambda)$. The result gives $\Omega(dF(d))$. The packet reduction uses only a small fixed fraction of the pool, keeping a positive fraction of the private entries large at each normalized prefix.

At the same $s$ take $b=d^{-3/16}$ and give each other position magnitude $\sqrt{(1-sb^2)/(d-s)}$. Now $G=d^{1/16}/\Lambda$ still grows polynomially but $sb^2=d^{-1/8}$ and $\tau^2\to1/2$. The allowed $\alpha$ in (1) shrinks to order $d^{-1/8}$ at best. Whether the full factor $d$ holds in this regime remains open here. At a completely flat input the separate pool bound fails. The proof concerns probes and gives no super-near-linear lower bound for HS.
