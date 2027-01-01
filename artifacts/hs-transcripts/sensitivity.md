# One transcript, two nearby dense inputs

The paired-column example from robbiemu’s side discussion asks how much an input can change the cost of resolving the same ambiguity. Here is a separation for **unrestricted** [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The transcript consists only of probed entries. The upper certificate applies to **every** compatible sign Hadamard. The lower bound uses a subfamily of genuine completions.

Write $d=2^k$, $\lambda=\sqrt{2\ln(4d)}$. Fix $0<\gamma<1/2$. For all sufficiently large $d$ there is a transcript of fewer than $5d$ scalar reads and two strictly positive single-input banks with the following properties.

* One input has a mask certified by the transcript. It also admits **linear deterministic time on every table**. Without any information no mask works for all Hadamards on this input.
* For the other input **after the entire transcript is given free**, every correct deterministic selector needs $\Omega_\gamma(d(\log d)^{3/2})$ additional probes in the worst case. Unrestricted computation and arbitrary adaptive access are allowed. Only a mask is requested.
* The normalized inputs are $O(d^{-1/2+\gamma})$ apart in Euclidean norm. They have the same top $k$ coordinates before normalization. The change multiplies the rest by a common factor. Even among those small coordinates the largest to smallest ratio tends to one.

This localizes the [half-support](../h-geometry/half.md) and [near-flat](../h-geometry/density.md) lower bounds at an explicitly cheap leaf for a different dense input. The new issue is preserving that leaf and all its answers. The lower bound remains compatible with near-linear HS time.

## A common prefix of observations

Use standard binary indices. Let $W_d[p,j]=(-1)^{p\cdot j}$. The head consists of the $k$ basis columns in order. Read them row by row until both signs are seen or all $k$ have been read. Consider the answers of $W_d$. The number of reads is $d+d+d/2+\cdots+d/2^{k-2}<3d$. Only rows $0$ and $\mathbf1$ (all bits one) see a constant pattern. Read the remaining $d-k$ columns of both. This fixes $\tau$ independently of any weight choices. Addresses and expected replies can be checked in $O(d)$ time by processing the head a column at a time, maintaining the two surviving ranges of binary prefixes. The parity list for the all-ones row is obtained by doubling a list with its negation. The certificate may just use the two actual rows.

Let $w$ vanish on the head and satisfy $1\le w_j\le2$ elsewhere. Consider the inputs
$$
 x(a)=k^{-1/2}1_{\rm head}+a w,\qquad
 a_0=\frac{\lambda-\sqrt k+1/\sqrt k}{\|w\|_1},\qquad
 a_1=\frac{g\lambda}{d},
$$
where $g\to\infty$ and $g\lambda\le\sqrt d$. Here $a_0=\Theta(\lambda/d)$ since $2\ln 2>1$. For the displayed theorem take $g=d^\gamma/\lambda$. Normalization changes the distance bound by at most a factor two since both norms are at least one.

Use all positive mask signs on the head. On $\tau$, each row that saw both signs has peak at most $\sqrt k-2/\sqrt k+a_0\|w\|_1=\lambda-1/\sqrt k$. For the two remaining rows split the tail by whether their entries agree. In each part sign successively against the current sum at the first row. At termination each part contributes at most $2a_0$ in magnitude to either row, so their peaks are at most $\sqrt k+4a_0<\lambda$. This also works for every $0\le a\le a_0$ with the same mask.

On any supplied table apply the [halving rule](stopping.md#a-dense-example-with-linear-work). A row seeing both signs on the head is safe by the same inequality. At most two remain. The same tail balancing argument applies and uses fewer than $5d$ total reads. On the Walsh path each head split after the first is an exact tie, so the positive tie rule gives precisely $\tau$. Without information some column signing can make all entries in a row reinforce the mask. This fails because $\|x(a_0)\|_1=\lambda+1/\sqrt k$ while $\lambda(\|x(a_0)\|_2-1)=O(k^{3/2}/d)$.

## Private matrices behind exactly those answers

Take a power of two $n\ge2$ with $n^3\le g/64$. Set $t=2n$, $B=d/t$. Split the order-$d$ raw table as
$$
 A[(a,y),(b,l)]=W_B[a,b] Q_b[y,l].
$$
Every $Q_b$ will be a sign Hadamard of order $t$. Orthogonality follows by first summing over $a$ for different column blocks and over $y$ within a block. The row index $a$ here has no connection with the scalar in $x(a)$.

The $1+\log_2 B$ blocks with $b=0$ or a basis vector are public, with $Q_b=W_t$. They contain all head columns. In each remaining block choose an arbitrary independent order-$n$ raw Hadamard $C_b$. Change binary coordinates in the common inner row space to $y\leftrightarrow(u,z)$ and dually in the columns to $l\leftrightarrow(v,j)$ so $y\cdot l=uv+z\cdot j$. Here $u,v$ are bits, and the all-ones inner row has $u=0$. For example take as the first new row bit the sum of the first two old bits and keep the others. Define
$$
 Q_b[(0,z),(v,j)]=W_n[z,j],\qquad
 Q_b[(1,z),(v,j)]=(-1)^v C_b[z,j].
$$
The two blocks of rows are orthogonal by summing over $v$, and each is internally orthogonal. All observed cells match $\tau$ since the two fully read rows have $u=0$. Every probe touches at most one private entry.

**What remains hidden at this leaf.** For $n$ the largest power of two below $d^{1/4}$, each private block independently has at least $\exp(\Omega(n\log^2 n))$ options by the [paired-row doubling construction](../kh-sprint-2026-12-19/h1/extensions.md#lower-examples). Each $C_b$ is recoverable from its physical block. Hence even dividing by $2(2^d d!)^2$ for signed permutations and transpose, $\tau$ admits $\exp(\Omega(d\log^2 d))$ inequivalent completions. Determining even the equivalence class needs $\Omega(d\log^2 d)$ additional binary replies in the worst case. This choice of $n$ is only for counting. The transcript is the same for every split.

Fix any $S\subseteq[n]$, using zero-based indices. On the tail take $w_j=1$ except at $v=0,\ j\in S$ in the private blocks where the weight is $1+1/n$ (the index $j$ here is within the half-block). Thus the input is public and independent of all private tables. Let $q_n(S)$ denote the optimal deterministic probe depth of returning **any** signing of $S$ and its exact product under a supplied order-$n$ Hadamard. A smaller promised family could be used throughout.

## Cost of reaching any passing transcript

Use the [remaining-depth adversary](../h-geometry/amplification.md#the-direct-sum) in each private block. After any requested entry at least one nonempty answer branch lowers optimum remaining depth by at most one, by the definition of decision-tree depth. Choose it. The compatible private tables stay a Cartesian product. Public replies including the prefix carry no private information.

At a terminal transcript fix **any** common mask $s$. In a private block, dividing its contribution on row $(0,(1,z))$ by $a_1$ gives the $z$ entry of
$$
 C_b(s_{b,0}-s_{b,1})+n^{-1} C_b(1_S s_{b,0}). \tag{1}
$$
In a block at positive remaining depth the second product before scaling varies somewhere. Otherwise that signing and its fixed product solve the task with zero further probes. At a coordinate where it varies, compare two completions giving different values. The first term changes by a multiple of four, and the absolute difference between the two second terms lies between $2/n$ and two. Hence (1) has range at least $2/n$ there. This arithmetic separation works even at full support.

For a fixed $z$ the independent ranges add exactly, and public contributions are fixed. Every compatible answer must lie in $[-\lambda\|x(a_1)\|_2,\lambda\|x(a_1)\|_2]$. Summing range widths over $n$ values of $z$ shows that at most
$$
 n^2\lambda\|x(a_1)\|_2/a_1\le 3n^2d/g\le(6/64)B
$$
blocks are still at positive depth. We used $\|x(a_1)\|_2^2\le1+4g^2\lambda^2/d\le5$. The public blocks number $o(B)$. Consequently at least
$$
 \tfrac12 B q_n(S)
$$
additional probes are needed in the worst case.

Choose $n=2T^4$ for the largest dyadic $T$ allowed by $n^3\le g/64$. This has $\log n=\Theta(\log g)$. For a half $S$ the [signed-task lower bound](../h-geometry/half.md#padding-the-support-and-returning-only-a-mask) gives $\Omega(n(\log n)^{3/2})$. The resulting lower bound is $\Omega(d(\log g)^{3/2})$ even for arbitrarily slowly diverging $g$. Taking $g=d^\gamma/\lambda$ proves the initial assertion. The chosen direction can vary with $g$ through $n$.

**A worst-direction threshold.** Around $h=k^{-1/2}1_{\rm head}$ the radius for uniform linear work is of order $\lambda/\sqrt d$. Within distance $R$ one has $\|x\|_1\le\sqrt k+\sqrt dR$ and $\|x\|_2\ge1-R$. Thus $R\le(\lambda-\sqrt k)/(\sqrt d+\lambda)$ allows zero reads. Every diverging multiple of $\lambda/\sqrt d$ contains a hard example by taking $g$ tending to infinity slowly enough, since $\|x(a_1)-h\|_2\le 2g\lambda/\sqrt d$. No sharp constant or cutoff for each fixed ray is claimed. See also [the smoothed bound around every center](perturbations.md).

**Why the small differences matter.** With $w$ identically one on the tail, choosing equal pair signs in the private blocks makes the private response on $u=1$ zero. The range argument then gives no bound there. With the two-level tail it forces exact half-products. For a two-coordinate illustration take $n=2$, $S=\{0\}$, equal positive pair signs. The remaining contribution in (1) is half the first column of $C_b$. Reversing that column changes the answer by one. This checks spacing only. It does not invoke the asymptotic signed-task lower bound at $n=2$.

**A necessary condition for this neighborhood alone.** A near-linear selector in probes on just these continuation problems for arbitrary $S$ would give near-linear deterministic probes for every polynomially bounded integer product at power-of-two orders. For arbitrary large dyadic $n$ choose $d$ a power of two polynomial in $n$ with $g=d^\gamma/\lambda\ge64n^3$. The bound gives $q_n(S)=\widetilde O(n)$ uniformly. Invoke the [signed-digit recursion](../h-geometry/amplification.md#removing-the-selectors-signs). This is an implication for decision trees allowing unrestricted computation. It provides neither a fast way of extracting a tree nor a converse.
