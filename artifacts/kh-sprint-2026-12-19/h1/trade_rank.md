# Bounded rank of a bounded-area change to Walsh

Let $d=2^k$, let $W[x,y]=(-1)^{x\cdot y}$ on $G=\mathbb F_2^k$, and let $B$ be any sign Hadamard. Count changed entries, with no restriction on their locations. Put $D=(W-B)/2$.

**Claim.** For every fixed $K\ge1$ there is a constant $r_K$ independent of $k$ such that
$$
 |\operatorname{supp}D|\le Kd\quad\Longrightarrow\quad
 \operatorname{rank}_{\mathbb R}D\le r_K.
$$
The binary rank of the difference in bits is at most the real rank of this integer matrix, by minors modulo two. Thus the dephased binary rank of $B$ is at most $k+r_K$. Simultaneous signed permutations of both matrices preserve the distance and real rank. The constants in the proof are very large. The rank need not be one, and the result alone gives no procedure for finding a changed entry. See the [alignment and access argument](area.md) for the connection to [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Why the changed signs have a short affine expansion

Use the normalized Fourier transform with the uniform expectation. The identity from [local counting](local.md)
$$
 DW^\top=-BD^\top
$$
implies that each row of $DW^\top$ has absolute sum at most $Kd$. Applying this to transposes shows the same for each row of $D^\top W$. Now
$$
 W D^\top W=-dD+2DD^\top W .
$$
The sum of absolute values on the right is at most $K d^2+2(Kd)^2$ by expanding the second product as $D(D^\top W)$. The normalized transform of $D$ on the **two axes together** is the transpose of the left side divided by $d^2$. Thus
$$
 \|\widehat D\|_1\le K+2K^2.                                             \tag{1}
$$
The entries of $D$ are integers. [Sanders, Theorem 1.1](https://arxiv.org/pdf/1804.04050) therefore writes $D$ as a sum of at most $L=L(K)$ indicators of binary subspaces with coefficients in $\{-1,1\}$, allowing repetitions. We may allow affine subspaces throughout. Only existence of a dimension-independent bound is needed. The algorithm later uses constants for fixed $K$, without being given the subspaces. The support indicator is determined by membership in the same flats.

We will also use the following elementary observation. A membership pattern for $L$ affine flats is an intersection $A$ of those required, with the others excluded. If this set is nonempty, fix a point in it. For each excluded flat choose one of its equations violated at that point and enforce the opposite bit. Thus the pattern contains an affine subflat of size at least $2^{-L}|A|$. In particular each pattern on which $D\ne0$ has $|A|\le2^L Kd$. Expand its indicator by inclusion-exclusion and multiply by the value of $D$ there. We obtain at most $N=4^L$ signed flat indicators, each of area at most $Ud$ for $U=2^L K$. Empty terms are dropped. This trimming avoids large terms that merely cancel. The same observation applies after restriction to any individual row or column, with its own support size.

## Two elementary facts

**Flat matrices.** For a flat $F\subset G\times G$ regard $1_F$ as a real matrix. Its nonempty row fibers are cosets of a single direction, hence equal or disjoint. Each distinct row fiber occurs equally often, since the column fibers likewise have common size. After permutations the nonzero blocks are identical all-ones rectangles with disjoint rows and columns. If $a$ is the real rank of this matrix, all its nonzero singular values equal $\sqrt{|F|/a}$. Also $W1_F^\top W$ is supported on $d^2/|F|$ cells by character orthogonality on the transposed direction. Finally the intersection of flats of ranks $\ge S$ and $\le R$ and sizes $\le Ud$ has size at most $Ud\sqrt{R/S}$. Take their Frobenius inner product and bound the operator norm of the first times the sum of singular values of the second.

**Rounding near an inverse.** Suppose $Z$ has real rank $b$ and $\sum_{i,j}|D_{ij}-Z_{ij}|\le\epsilon d$, $\epsilon\le1/6$. Put $C=W-2Z$ and $M=2(D-Z)^\top B/d$. Then $C^\top=(I+M)B^\top$. The maximum absolute column sum of $M$ is at most $2\epsilon$, so
$$
 Y=d(C^\top)^{-1}=B(I+M)^{-1},\qquad
 \|Y-B\|_{\max}\le 2\epsilon/(1-2\epsilon).
$$
This follows by summing the inverse series and using that every entry of $B$ has magnitude one. The matrix $P=(W-Y)/2$ has rank at most $b$ by the inverse-difference identity, since $W=d(W^\top)^{-1}$. Each entry of $P$ is within $1/4$ of the corresponding entry of $D$. Distinct rows of $D$ have representatives in the row space of $P$ of sup norm at most $5/4$ and pairwise distance at least $1/2$. Open balls of radius $1/4$ in that space are disjoint inside a ball of radius $6/4$, so there are at most $6^b$ distinct rows by volume scaling. For $b=0$ all rows coincide. In particular $\operatorname{rank}D\le6^b$. This step works for any sign Hadamard center.

## Getting close with bounded rank

We give the argument quantitatively to make the dependence on $K,L$ independent of the order. Write $\mu=|F|/d$ for each trimmed term. Suppose $0<\eta<\delta\le1$, $1\le R<S$, and the terms split into three signed sums

* $M_0$ with $\mu\le\eta$,
* $Z$ with $\mu\ge\delta$ and rank at most $R$ per term,
* $H$ with $\mu\ge\delta$ and rank at least $S$ per term.

We choose gaps with no omitted terms below. Lowercase $m_0,z,h$ denote these matrices multiplied on the right by $W^\top/d$. Put $Q=DW^\top/d$, $\gamma=\sqrt{R/S}$ and $a=\sqrt K+N\sqrt U$. Orthogonality of $(I-2Q)=BW^\top/d$ gives $Q+Q^\top=2QQ^\top$. By the flat calculation,
$$
 \|Q\|_F\le\sqrt K,\quad \|m_0\|_F\le N\sqrt\eta,\quad
 \|z\|_F\le N\sqrt U,\quad \operatorname{rank}z\le NR,\quad
 \|h\|_{\rm op}\le N\sqrt{U/S}.
$$
We first show that the contribution of $H$ is nearly skew after this right multiplication. Set
$$
 E=z+z^\top-2zz^\top+h+h^\top
   =-m_0-m_0^\top+2(QQ^\top-zz^\top).
$$
Using $QQ^\top-zz^\top=(Q-z)Q^\top+z(Q-z)^\top$ gives
$$
 \|E\|_F\le 2N((1+a)\sqrt\eta+a\sqrt{U/S}).
$$
Let $P_0$ project onto the sum of the column spaces of $z$ and $z^\top$, of dimension at most $2NR$. Then $(I-P_0)(h+h^\top)=(I-P_0)E$. The other part has Frobenius norm at most $2\sqrt{2NR}\|h\|_{\rm op}$. Together,
$$
 \|h+h^\top\|_F\le 2N\sqrt U(1+a+\sqrt{2N})(\sqrt\eta+\gamma).              \tag{2}
$$

A small Frobenius norm alone need not make a trace small in a growing dimension. Here multiply back by $W$ to obtain
$$
 T=(h+h^\top)W=H+WH^\top W/d.
$$
Its support has size at most $Nd(U+1/\delta)$ by the flat transform formula. Also $\langle W,T\rangle=2\langle W,H\rangle$ in the Frobenius inner product. Cauchy–Schwarz **on that support** gives
$$
 |\langle W,H\rangle|/d\le \tfrac12\sqrt{N(U+1)/\delta}\,\|h+h^\top\|_F.     \tag{3}
$$
Outside the other two sums, $H$ equals $D$, and $W_{ij}D_{ij}=|D_{ij}|$. Pointwise,
$$
 |H_{ij}|-W_{ij}H_{ij}\le 2|H_{ij}|(|Z_{ij}|+|(M_0)_{ij}|).
$$
Indeed when the extra terms are nonzero the sum of their magnitudes is at least one by integrality. Summing the products of absolute values costs at most $N^2 Ud\gamma$ and $N^2 d\eta$ respectively by pairwise intersections. With (2), (3) and $\sum |(M_0)_{ij}|\le Nd\eta$ this proves
$$
 d^{-1}\sum |D_{ij}-Z_{ij}|
 \le A\delta^{-1/2}(\sqrt\eta+\gamma),\qquad
 A=N\sqrt U(1+a+\sqrt{2N})\sqrt{N(U+1)}+2N^2 U+N.
$$

Set $\alpha=(12A)^{-2}$. At least one of the $N+1$ disjoint intervals $[\alpha\delta,\delta)$, $\delta=\alpha^j$ for $0\le j\le N$, contains no area ratio. Take $\eta=\alpha\delta$. At least one of the $N+1$ disjoint rank intervals $(R,R/\eta]$, $R=\eta^{-\ell}$ for $0\le\ell\le N$, contains no rank. Take $S=R/\eta$. These choices give the partition above with $\gamma=\sqrt\eta$. The error is at most $1/6$ and $\operatorname{rank} Z\le N\alpha^{-N(N+1)}$. The rounding lemma proves the claim, for instance with
$$
 r_K=\left\lceil 6^{N\alpha^{-N(N+1)}}\right\rceil .
$$
Any larger constant bound also works. This is an existence and asymptotic access result. Evaluating that expression as a practical cutoff would be unhelpful.

## Two boundary cases

Switching a Walsh rectangle $(x+V)\times(y+V^\perp)$ has area $d$. On this rectangle the sign factors into a row sign and a column sign, so the difference has rank one even if both sides have size $\sqrt d$. A disjoint union using disjoint projections on both axes can have rank equal to the number of rectangles. Thus a small area does not imply a constant number of exceptional lines, nor can the rank bound be uniform in $K$.

The choice of center matters. Starting at $A=[1]$, replace it recursively by the block matrix with block rows $(A,A)$ and $(-A^\top,A^\top)$. Direct multiplication gives $AA^\top=dI$ at each new order $d$ and $A+A^\top=2I$. Then $A-2I=-A^\top$ is also Hadamard, differs in just $d$ cells, and the half-difference is the full-rank identity. The [diagonal completion](spectral.md) exhibits the same feature. Such examples preclude using the rank conclusion about Walsh at arbitrary sign Hadamard centers.
