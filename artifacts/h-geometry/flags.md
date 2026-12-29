# Learning a binary network after two unknown affine relabelings

The [known layout algorithm](routes.md) probes a line by holding spectator digits fixed. Here even a single line need not be visible. Let $d=2^k$, label both physical axes by $\mathbb F_2^k$, and encode the entries of the raw sign table by $(-1)^{f(y,x)}$. Suppose that for **unknown independent invertible affine coordinates** $Y=R(y),X=S(x)$,
$$
 f(y,x)=a(y)+b(x)+\sum_{i=1}^k Y_i X_i
       +\sum_{i=1}^{k-1}g_i(Y_{\le i},X_{>i}) .                     \tag{1}
$$
All arithmetic in exponents is binary. The functions $a,b,g_i$ can be arbitrary. Under just this promise there is deterministic recovery from raw entries in $d\,\mathrm{poly}(k+1)$ probes and word operations. The result is a circuit of size $O(d(k+1))$. It gives shared [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) selection on every bank of $m$ real vectors in $\widetilde O(md)$ exact-real time with setup charged. No bound on binary rank is assumed.

This is exactly the fresh binary digit network with independent unknown affine coordinate systems and arbitrary axis signs. An order-two sign Hadamard has exponent $Y_iX_i$ plus a row bit function and a column bit function. The current spectators are $Y_{<i},X_{>i}$. The row and column terms thus fit the cuts at $i$ and $i-1$, allowing pure axis terms at the two ends. Conversely each cut function is a diagonal sign on the intermediate wires after digit $i$. This also proves orthogonality. Arbitrary **nonlinear** permutations of the axes are outside the discovery guarantee.

## Hitting an unknown sequence of cuts

The [affine addresses corollary](../../drafts/rank-dispersers-and-hadamard-signing.tex) gives deterministic lists $T_i\subseteq\mathbb F_2^k$ of size and construction cost $2^i\,\mathrm{poly}(k+1)$ that hit every consistent affine system of rank at most $i$. Use $T_0=\{0\}$. The construction and its cost are taken from the [prior project result](../kh-sprint-2026-12-19/h1/dispersers.md). Form the rectangles
$$
 \mathcal P=\bigcup_{i=1}^k T_i\times T_{k-i}.
$$
Every rectangle costs at most $d\,\mathrm{poly}(k+1)$ to generate and visit.

Here is the useful fact. Suppose $D(y,x)$ is a sum of terms on $(Y_{\le i},X_{>i})$ for $0\le i\le k$ in any one pair of hidden affine coordinates. Assume $D(0,x)=0$. If $D$ is nonzero, let $t$ be the **last essential row bit** in the hidden order. It exists since there is no nonzero row-independent function with this normalization. The difference upon toggling $Y_t$ is nonzero. It is independent of $Y_{>t}$ by maximality, and of $X_{\le t}$ since terms with $i<t$ cancel. Choose a witnessing assignment of $Y_{\le t}$ and $X_{>t}$. On $T_t$ we can realize the two prefixes with opposite bit $t$, possibly with different later bits. On $T_{k-t}$ we can realize the indicated column suffix. At these two sampled points the difference is one, so $\mathcal P$ detects a nonzero entry. In particular no search for $R$ or $S$ is needed. Testing each summand separately would assume information that is absent from the probes.

## Finding a split

Translate the hidden coordinates so the physical origins have hidden labels zero. The resulting extra terms fit (1). Read the two physical anchor lines, and dephase to
$$
 M(y,x)=f(y,x)+f(y,0)+f(0,x)+f(0,0).
$$
Then (1) holds for $M$ with **linear** $R,S$, with no axis terms and with each cut function separately zero when either argument is zero. Seek a nonzero physical direction $v$ satisfying
$$
 D_v(y,x)=M(y+v,x)+M(y,x)+M(v,x)=0,\qquad
 \ell_v(x)=M(v,x)\text{ is linear in }x .                         \tag{2}
$$
Such a direction always exists. The preimage of the final row unit has $\ell_v=X_k$. For any $v$, the bilinear part cancels in $D_v$, leaving precisely a sum on the cuts with $D_v(0,x)=0$.

First recover the space of all directions with $D_v=0$. It is linear since constant differences add under composition of translations. Start with the whole space and test each basis vector on $\mathcal P$ by probing the three terms in (2). When one fails on a column $x$, read that entire column and intersect the current space with
$$
 \{u:M(y+u,x)+M(y,x)=M(u,x)\text{ for every }y\}.
$$
This is a strict cut preserving every true direction. To compute it let $F(y)=(-1)^{M(y,x)}$. The shifts in the displayed space multiply $F$ by a constant sign. Equivalently $u$ is orthogonal over $\mathbb F_2$ to all differences of frequencies in the support of the ordinary Walsh transform of $F$. Use differences against a single fixed supported frequency to span them all. Translation multiplies each frequency by its character at $u$, and conversely equality of these characters implies the stated sign by inversion and $F(0)=1$. A Walsh transform and binary elimination do the cut in $d\,\mathrm{poly}(k+1)$ time. Restart after each cut. There are at most $k$ cuts. At termination exactness follows from the rectangle test.

Read $M(v,x)$ over all $x$ for a basis of the resulting space. The maps $\ell_v$ add with $v$ there. Impose the linear equations
$$
 \ell_v(x)=\sum_j x_j\ell_v(e_j)
$$
for all physical $x$ by elimination on the basis coefficients. Choose any nonzero surviving $v$. Orthogonality excludes $\ell_v=0$, which would give identical dephased rows.

## Why any successful direction recurses

Let $j$ be the **first** nonzero index of $Rv$. Since cut terms earlier than $j$ vanish on $Rv$,
$$
 \ell_v(x)=X_j+\sum_{l>j} c_l X_l
$$
for some bits $c_l$. Indeed the extra function only uses later coordinates and must be linear by (2). We need neither $j$ nor the $c_l$ in the algorithm.

Choose a physical linear complement of $v$ as representatives of the row pairs. Split the columns into the two affine hyperplanes $\ell_v=b$ for $b=0,1$. Use any affine coordinates on each hyperplane and on the representatives, and recurse on the **raw** restricted tables. To see why (1) holds on each child, use instead the theoretical representatives $Y_j=0$. Passing to those representatives changes rows within a pair, and on either column half this affects only a row sign by (2) and the anchor signs. The change of representatives is linear. Now delete $Y_j$ and substitute $X_j=b+\sum_{l>j}c_l X_l$. The bilinear part loses exactly one term. Earlier cuts still use only later column coordinates, and cuts at or after $j$ have lost one row bit. Coincident cuts can be added and end terms absorbed in the axis signs. The surviving coordinates are affine bijections on the child axes. This proves closure of the promise without having to identify a distinguished hidden presentation.

For any chosen representative $y$ the other raw row satisfies
$$
 f(y+v,x)=f(y,x)+f(y+v,0)+f(y,0)+\ell_v(x).
$$
Hence the two recursive outputs combine by sums and differences, with the recorded signs and permutations. At width one read the single sign. At each depth the widths sum to $d$, so all address bookkeeping, generation, probes and linear algebra cost $d\,\mathrm{poly}(k+1)$ in total. Array maps from child labels to physical indices can be materialized at each split. The circuit uses linear work per level. Apply the [charged circuit result](../kh-sprint-2026-12-19/h1/circuit.md) or use [binary weighted composition](../kh-sprint-2026-12-19/h1/compact.md) with the disclosed splits. The latter takes $O(md(k+1))$ additional exact-real work for the mask and all transforms.

## Checks and limits

Run `python3 -B artifacts/h-geometry/flags.py`. At these small widths use the Hamming ball of radius $i$ as $T_i$. It hits every rank-$i$ system by choosing independent pivot columns, but its cost at large widths would defeat the theorem. The script also enumerates directions instead of using the Fourier cut. It checks the eligible space against a full scan, tries every eligible first split and checks all reconstructed entries with no more probes. At seed 37 the four examples per width $2^1,\ldots,2^6$ gave respectively 4, 12, 14, 4, 4 and 4 root choices. Two further examples give ten more.

* At $k=6$ add $y_1y_2y_3x_4x_5x_6$ to the dot product. The defect for $v=e_1$ is $y_2y_3x_4x_5x_6$. The small replay detects it only at cuts 2 and 3. Looking just at the two extreme rectangles can miss it.
* At $k=3$ add $y_1x_2x_3$. All row shifts have constant differences in the row variable. The row $v=e_1$ has nonlinear column value $x_1+x_2x_3$. The admissible nonzero directions are $e_2,e_3,e_2+e_3$, and the first of these deletes a bit strictly earlier than the last.

This reuses the project's affine hitting sets in a different way from [the three hidden Walsh stages](../kh-sprint-2026-12-19/h1/three-walsh.md). Here arbitrarily many binary stages are allowed with consistent affine coordinates. The latter hypothesis is what lets the same small rectangles work at every recursive node.
