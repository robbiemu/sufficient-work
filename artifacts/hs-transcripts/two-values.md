# Signed products at two arbitrary magnitudes

Let $D$ be a positive integer tending to infinity, $h=2^{7D}$ and $t=2^D h$. Write $F(x)=(\log x)^2/\log\log x$ for large $x$, with logs in bits. Fix **any** $0\le a<b$ in $\mathbb R$ and a vector $v$ with exactly half its entries $a$ and half $b$.

Choosing arbitrary signs and returning their exact signed product
$$
                         (s,A(v\odot s))
$$
on an unknown raw sign Hadamard of order $t$ costs $\Omega(t F(t))$ worst-case deterministic adaptive scalar probes, with unrestricted computation. The constant is absolute, including when $b/a$ is arbitrarily close to one. There is a distribution of tables on which the probability of a correct return within a sufficiently small constant times this budget is at most $2^{-\Omega(tD)}$ for any strategy. For $L$ independent such tasks, even with different choices of $a,b$ and placements, replace $t$ by $Lt$ **outside** $F$ and in the probability exponent, requiring all returns correct. Independent random coins are allowed in this distributional statement.

The [single half with zeros](path-spread.md) used parity inside the binary layers. Odd positive levels such as $1,3$ remove that distinction. Instead count the placements **before** exposing the wiring. Almost all placements avoid large zero sets at every intermediate stage, uniformly over the signs. A symmetric finite law on the real line with a fixed fraction away from zero in the sense of *being nonzero* suffices for entropy gain. The magnitude of that fraction of entries can be arbitrarily small.

## Avoiding large zero sets

Take the [signed binary architecture](matched.md) with $D$ layers and lines of length $h$. It permutes each line with independent uniform signs and permutations, then merges pairs by the two by two Walsh transform, processing a fresh bit at each step. A final $W_h$ on every line gives the raw Hadamard. All prefixes are invertible. Each entry probe follows a single path.

Fix a wiring. At any prefix a signed input giving at most $k=\lfloor t/64\rfloor$ nonzero outputs lies in a union of $\binom tk$ linear subspaces of dimension $k$, by specifying $k$ containing positions and inverting the prefix. Each space has at most $4^k$ vectors on the alphabet $\{\pm a,\pm b\}$ by projection to $k$ independent coordinates. Each such vector determines the placement. Thus at most
$$
                 (D+1)\binom tk4^k \ \le\ 2^{-\Omega(t)}\binom t{t/2}
$$
placements admit any such signing, even a signing chosen after the entire wiring is known. The bound follows from $\binom tk\le(et/k)^k$ and $\binom t{t/2}\ge2^t/(t+1)$. Average over wirings to fix a placement such that, with probability at least $1-2^{-\Omega(t)}$, every signing at every prefix has more than $k$ nonzeros. Move this placement to the prescribed one with a fixed column permutation. The analysis uses the original coordinates with this public permutation undone.

## An entropy gain on the real line

Suppose $A,B$ are finite-valued real random variables with symmetric marginals, $\Pr(A\ne0)\ge\delta=1/128$, and put $Z=A+B$. Then for an absolute $\kappa>0$,
$$
 H(Z)-\tfrac12(H(A)+H(B))
 =\tfrac12(I(Z;A)+I(Z;B))-I(A;B)\ \ge\ \kappa-2I(A;B).               \tag{1}
$$

The identity uses $H(Z,A)=H(Z,B)=H(A,B)$. As in the [odd input argument](../h-geometry/spread.md#an-entropy-gain-from-one-odd-input), if all three mutual informations are below $\xi$, then on a finite set $S$ of $A$-mass at least $1-\delta/2$,
$$
      {\rm TV}(\mathcal L(B)+x,\mathcal L(Z))\le\varepsilon
                        \qquad (x\in S)
$$
and some translate of the law of $A$ is within $\varepsilon$ of the law of $Z$. Indeed the mean conditional distances for $B$ and $Z$ given $A$ are each at most $\sqrt\xi$ by the binary relative entropy bound and Cauchy–Schwarz. Apply Markov and use the same calculation exchanging $A,B$. Take $\varepsilon=1/100$ and $\xi>0$ sufficiently small.

Every element of $U=S-S$ moves the law of $B$ by at most $2\varepsilon$, that of $Z$ by at most $4\varepsilon$ and that of $A$ by at most $6\varepsilon$. Hence every element of $U-U$ moves the law of $A$ by at most $12\varepsilon$, so $S$ and that translate of $S$ intersect by their masses. This gives $U-U\subseteq U$. The only finite additive subgroup of $\mathbb R$ is zero. Thus $S$ is a singleton of mass greater than one half, necessarily zero by symmetry, contradicting $\Pr(A\ne0)\ge\delta$. So (1) follows with $\kappa=\xi/2$. Without a nonzero-mass condition the identity always gives gain at least $-I(A;B)$.

## From the gain to probes

Use the symmetric empirical line laws and joint-type estimate [(2) of the half argument](path-spread.md#entropy-in-the-moving-labels), on exact real values. All entries up to the last binary layer are $ka+\ell b$ with $|k|,|\ell|\le 2^D$. Thus even without any identifications the common alphabet has size at most $M=(2^{D+1}+1)^2$. Write $H_i$ for the average symmetric line entropy after $i$ layers and $J_i$ for the average pair divergence from the product of the two symmetric input laws at the next merge. For a fixed signing the conditional type bound iterated over all merges gives
$$
  \mathbb E\,2^{(t/2)\sum_{i=0}^{D-1}J_i}
      \le 2^{O(DtM^2\log(h+1)/h)}=2^{o(t)} .
$$
For any fixed $\eta>0$, except with probability $2^{-\Omega_\eta(tD)}$ all signings have $\sum_i J_i\le\eta D$, by a union over at most $2^t$ signings.

On the intersection with the nonzero event, at least a $\delta$ fraction of input lines at every step have nonzero fraction at least $\delta$, since the total nonzero fraction exceeds $1/64$. Thus at least a $\delta$ fraction of pairs have a qualifying input. For each output, apply a common random sign to the matched pair, reversing the second component first for the difference. Both marginals are the symmetric line laws, and mutual information is at most the pair divergence by convexity against their product. Equation (1) and the basic bound on other pairs give
$$
                      H_{i+1}\ge H_i+\delta\kappa-2J_i .
$$
With $\eta=\delta\kappa/16$, at every $i\ge D/2$ the average **unsymmetrized** entropy is at least $H_i-1=\Omega(D)$. This holds for every signing on this good event, of probability at least $1/2$ for large $D$.

For the claimed distribution condition each independent wiring on its own good event. For the proof, measure the event $E$ of correct short returns **and** all good events in the original independent uniform wirings. Fix the algorithm's coins. If its probability is positive put $B=\log(1/\Pr(E))$. In the [two-draw bound (1)](path-spread.md#reading-the-two-draw-bound-with-empirical-entropy) take $T=Lt$, $m=7D$, $s_0=\lceil4\log D\rceil$ and $r=2^{s_0}$. The bound applies to the disjoint union. There are $Lt/h$ independent line permutations in each layer, each probe uses one route in one copy, the output tails are invertible separately and the signed input in every copy is fixed by the transcript. All permutations are costed together in the same entropy chain. Under $E$ the average on the left of that bound is $\Omega(D)$ by the last half of the eligible prefixes. Hence, with probe cap $Q$,
$$
 \Omega(D)\le O\left(\log^2 D+
      \frac{\log D\,(Q+B)}{LtD}+\frac{DQ}{rLt}+\frac{B}{Lt}\right).
$$
For $Q\le c LtD^2/\log D$ with $c>0$ small enough this forces $B=\Omega(LtD)$. Conditioning the wirings costs at most $L$ bits. This proves the asserted probability bound. Conditioning matters here. The nonzero estimate alone had exceptional probability only $2^{-\Omega(t)}$.

**Boundary.** At $a=b$, one full row costs $t$ reads and its copy as the signs gives exact output supported on that row. For unequal levels this proof concerns *exact signed products*, even if $b-a$ is tiny. [Passing to mask selection](levels.md) requires a quantitative gap.
