# Spreading every signing of a dense or sparse support

The [public first digit](half.md#a-public-first-digit) uses a sparse support whose sums have small atoms. In a much denser support there are many more signings. Here is a construction that allows a small exceptional fraction of outputs, even when the inactive positions are sparse.

**Lemma.** Fix $0<\delta<1$. Let $p,q$ be powers of two, $q\ge p^2$, and $N=pq$. For all sufficiently large $p$ and any prescribed number $p\le a\le N-p$ of active positions there is a raw sign Hadamard of order $N$ and a support of size $a$ with the following property. For **every** signing on this support, at most $\delta N$ output positions have a value occurring more than $Np^{-\beta}$ times, for a constant $\beta=\beta(\delta)>0$. One can move the support to any prescribed positions by permuting columns.

Use base-two entropies. All measures in the proof are finite. We will first measure the empirical distribution of a uniformly selected output reduced modulo $2^m$, with a further independent random overall sign. High entropy of this distribution will suffice. At full support every Hadamard permits a signing copied from one row, with only one nonzero output, so some hypothesis on the support is essential.

## An entropy gain from one odd input

Fix a small $0<\eta<1/4$. Work in the cyclic group of order $2^m$ for large $m$. Suppose random variables $A,B$ both have symmetric distributions under negation, with $A$ supported on odd residues. The variables may be dependent. Write $Z=A+B$ and $I=I(A;B)$, the mutual information. Always
$$
 H(Z)-\tfrac12(H(A)+H(B))
 =\tfrac12\big(I(Z;A)+I(Z;B)\big)-I .                          \tag{1}
$$
In particular the gain is at least $-I$. There is a constant $\kappa=\kappa(\eta)>0$ such that if either marginal has entropy below $(1-\eta)m$, the gain is at least
$$
 \kappa-2I .                                                    \tag{2}
$$

We give the details of the uniform gap in (2). If $I(A;B),I(Z;A),I(Z;B)$ are all less than $\xi$, then except on $A$-mass at most $1/10$,
$$
 \operatorname{TV}(\mathcal L(B)+a,\mathcal L(Z))\le \varepsilon
$$
for $a$ in the remaining set $S$, where $\varepsilon$ can be made arbitrarily small by choosing $\xi$ small. Here $\mu+a$ means the law of a translate. Indeed the mean distance between the conditional and marginal laws of $B$ given $A$ is at most $\sqrt{\xi}$, and the same holds for $Z$. Use the triangle inequality and Markov's inequality. The mean bound follows by Cauchy–Schwarz and $\operatorname{TV}(\mu,\nu)^2\le D_2(\mu\|\nu)$ for relative entropy in bits. To see this last inequality, group points where $\mu>\nu$ versus the rest, using convexity of $z\log z$. Binary relative entropy as a function of the first probability has second derivative at least $4/\ln 2$, and both the value and derivative vanish at equality. Likewise there is some $b$ with $\operatorname{TV}(\mathcal L(A)+b,\mathcal L(Z))\le\varepsilon$.

Take $S$ inside the odd support and put $D=S-S$. Every $d\in D$ moves the law of $B$ by at most $2\varepsilon$ in total variation. The same holds for $Z$ with $4\varepsilon$ and for $A$ with $6\varepsilon$, by comparing with the two translates above. Thus any difference $d-d'$ of members of $D$ moves the law of $A$ by at most $12\varepsilon$. For sufficiently small $\varepsilon$ this forces $S$ and its translate by $d-d'$ to meet, as each has $A$-mass at least $0.9-12\varepsilon$. Hence $D-D\subseteq D$, making $D$ a subgroup. Symmetry and $\Pr(A\in S)\ge0.9$ give an odd $a$ with both $a,-a\in S$. Now $2a$ generates the even subgroup, which must equal $D$.

Averaging each marginal over all even translates changes it by at most $6\varepsilon$ in total variation and yields entropy at least $m-1$. Two laws at distance $t$ on $2^m$ points have entropies differing by at most $1+tm$. Couple their common mass identically, then encode the mismatch flag and, on a mismatch, the new symbol. Therefore both original entropies are at least $m-2-6\varepsilon m\ge(1-\eta)m$ for small enough $\varepsilon$ and large $m$. We have proved the contrapositive. If one entropy is low, at least one of the three mutual informations is at least $\xi$. Equation (1) gives (2) with $\kappa=\xi/2$. We may take $\kappa\le1$. Interchanging the two variables allows either one to be the odd input.

## Enforcing the parity at every merge

Start with a complete binary tree of height $r=\log p$ whose $p$ leaves have width $q$. Assign the root the parity of $a$. Give each even parent **two odd children** and each odd parent one child of each parity. The number of odd leaves is at most $p$ and has the same parity as $a$. Put one active coordinate in each odd leaf and none in the others. Distribute the rest in pairs, possible since the maximum compatible total is $N$ minus the number of odd leaves. This fixes a support before any matrices are drawn.

Use an ordinary Walsh matrix at each leaf. At a node with children of width $l$, take an independent uniform random permutation $\pi$ of their row matching. For each left index $i$ concatenate the two sign rows with a plus or minus on the right row at $\pi(i)$, including both rows. This is the [binary composition](../kh-sprint-2026-12-19/h1/tree.md). By induction it gives a sign Hadamard. For fixed input signs the two parent responses at $i$ are $a_i+b_{\pi(i)}$ and $a_i-b_{\pi(i)}$ in terms of the child responses.

For a node define its entropy to be that of a uniform output with an independent fair sign, reduced modulo $2^m$. In a merge take uniform $i$ and multiply each of $a_i,b_{\pi(i)}$ by its own independent fair sign. These give $A,B$ with exactly the two child laws. Their sum has exactly the parent law. At least one child has odd parity, so every output from it is odd. Denote the mutual information of this joint law by $I_{\rm node}$, a number depending on the actual matching. The independent signs used in defining the laws are just a way to count both parent rows.

## A bound simultaneous over all signings

Conditional on the child matrices, the joint counts $n_{ij}$ of paired **unsigned by the extra fair signs** residues have fixed marginal counts $r_i,c_j$ at total $l$. They occur with probability
$$
 \frac{\prod_i r_i!\prod_j c_j!}{l!\prod_{i,j}n_{ij}!}.
$$
This follows by counting bijections between the labeled positions. The logarithm is at most $-l I_0+O(2^{2m}\log(l+1))$, with $I_0$ the mutual information of those empirical counts. Use $\log(n!)=n\log n-n/\ln2+O(\log(n+1))$ for $n>0$ by comparing with the integral, and $0!=1$. Independent random signs on the two sides cannot increase mutual information. For instance they can be adjoined to the respective inputs without changing the information and then the chain rule permits discarding the original values. Thus $I_{\rm node}\le I_0$. Summing over at most $(l+1)^{2^{2m}}$ possible tables gives
$$
 \mathbb E[2^{l I_{\rm node}}\mid\text{previous matchings}]
 \le 2^{O(2^{2m}\log(l+1))}
$$
in a bottom-up order.

Choose $m=\lfloor c r\rfloor$ for a sufficiently small fixed $c\le1/4$ specified below. There are fewer than $p$ internal nodes. The sum of all error exponents is $O(p\,2^{2m}\log(N+1))=o(N)$ uniformly for $q\ge p^2$. Iterating the conditional bound and applying Markov gives, for one signing,
$$
 \Pr\left\{\sum_{\rm nodes} l I_{\rm node}>3N\right\}\le 2^{-3N+o(N)} .
$$
There are at most $2^N$ signings. Fix one tree for which the sum is at most $3N$ for **every** signing.

## Propagation to the root

Let $H_j$ be the average entropy over nodes $j$ levels above the leaves and $J_j$ the average $I_{\rm node}$ in the merge from level $j$ to $j+1$. Because the child widths at each merge sum to $N/2$ when counting the left children only, $\sum_{j<r}J_j\le6$. Always $H_{j+1}\ge H_j-J_j$. If $H_j<(1-2\eta)m$, at least an $\eta$ fraction of children have entropy below $(1-\eta)m$, by the bound on the average and nonnegativity. At least that fraction of parents has a low child. Equations (1) and (2) give
$$
 H_{j+1}\ge H_j+\eta\kappa-2J_j .
$$
Take $c=\min(1/4,\eta\kappa/2)$. If the threshold were never reached we would have $H_r\ge r\eta\kappa-12>m$ for large $p$. Once it is reached the remaining loss is at most six. In particular $H_r\ge(1-3\eta)m$ for large $p$.

For the signed residue law $P$ the expected information deficit $m+\log P(z)$ is at most $3\eta m$. Its negative part has expectation at most $1/(e\ln 2)$ by maximizing $u\log(1/u)$ for $u\in[0,1]$ after scaling probabilities by $2^m$. Thus the mass of atoms larger than $2^{-m/2}$ is at most $6\eta+O(1/m)$. Each raw value with empirical probability greater than $2\cdot2^{-m/2}$ contributes only to these large atoms under both signs. Take $\eta=\delta/16$ and $\beta=c/3$. For large $p$, $2\cdot 2^{-m/2}\le p^{-\beta}$, proving the claim.

The tree may depend on the support size, but it is fixed before the selector runs. There is no claim of an efficient way to find the matchings by this proof. They can be made entirely public in the [lower bound](density.md).
