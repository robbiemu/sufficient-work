# The price of a repeated column label

Consider the [dense one-cut problem](dense.md), with a known cut position $c$ and $n=c+r$, $d=2^n$, $C=2^c$, $R=2^r$. In hidden coordinates the sign exponent, apart from axis signs, is
$$
 Y\cdot X+g(Y_{\le c},X_{>c}).
$$
The physical row map $Y$ is an unknown affine bijection and $X$ an arbitrary permutation. Each batch fixes all its probes before seeing its replies. Suppose the first batch is a fixed list of whole rows and columns of length at most polynomial in $n$. The second may be any simultaneous set of scalar sign probes. The algorithm is deterministic. Choose the first lines from the public input before any replies, including before seeing the entries on the free lines below. The threshold on $n$ can depend on the fixed polynomial bound.

* For every $r$ the table can be recovered exactly as a linear circuit in two such batches with $\widetilde O(d\sqrt C)$ probes and work. This attains the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on the class in $\widetilde O(d\sqrt C+md)$ exact-real time via the resulting circuit. The near-linear time target follows from this two-batch bound when $\sqrt C$ is $O(m)$ up to logarithmic factors.
* Let $R$ be the first power of two at least $32\sqrt{d\ln(4d)}$. For all sufficiently large $n$ **just returning the mask** on any one prescribed half-support indicator needs $\Omega(d\sqrt C)$ second-batch probes. This is $\Omega(d^{5/4}/(\ln d)^{1/4})$. The lower bound even permits free computation, the two anchor lines, and all unit rows and columns in the fixed first batch.

In the same family [three batches suffice](dense.md) with $\widetilde O(d)$ probes and $\widetilde O(md)$ total time. With distinct unit labels even two suffice at that cost. The restriction to a fixed first set of lines is essential to the lower-bound proof. It does not cover a scattered first batch or an adaptive sequence of preliminary lines. The [two-cut lower bound](lines.md) handles adaptive lines under a wider structural promise.

## Hiding the distinction between two columns

Enlarge the first batch by the free lines. Write $E$ for its rows and $J$ for its columns. Both sizes are polynomial in $n$. Treat the physical row indices as a binary space and the labels as its dual. Choose $u$ outside $E+E$. Pair each active column with one inactive column so that no pair contains two members of $J$. This is possible for large $n$ since $|J|<d/2$.

Give the pairs distinct labels $\lambda$ in $u^\perp$, using each twice among physical columns. Arrange that the pairs meeting $J$ have their labels in a common subspace $D\le u^\perp$ of dimension $\lceil\log_2 |J|\rceil$. Put label zero on the pair containing the anchor column. On all first-batch probes answer $(-1)^{\lambda(y)}$. We can even disclose all labels. This fixes the second request $Q$. The first transcript alone is admissible, as the construction that follows shows with an empty second request.

Suppose $|Q|\le d\sqrt C/1000$. At most $d/10$ pairs have more than $\sqrt C/100$ second probes. Discard them and the pairs meeting $J$, leaving at least $d/3$ pairs. For each remaining pair let $P_\lambda$ consist of $E$ and the row addresses of its second probes. For large $n$,
$$
 |P_\lambda|\le\sqrt C/50 .
$$

Choose $v$ uniformly in $D^\perp\setminus\langle u\rangle$ and extend $\langle u,v\rangle$ uniformly to an $r$-space $V$. For fixed $z\notin\langle u\rangle$,
$$
 \Pr(z\in V)
 \le \frac{2}{|D^\perp|-2}+\frac{R-4}{d-4}\le \frac4C .
$$
The first term covers $v=z,z+u$. The second follows by counting nonzero elements in the quotient by the initial plane. The last inequality uses $2^{\dim D}\le 2|J|=o(R)$. Thus with probability at least $1-4/2500$ the pair under consideration satisfies
$$
 (P_\lambda+P_\lambda)\cap V\ \subseteq\ \langle u\rangle.           \tag{1}
$$
Also $E$ contains no two distinct points in a common $V$-coset as soon as one pair satisfies (1), by the choice of $u$. By averaging, fix $v,V$ with at least $d/4$ good pairs. For each restriction $\tau=\lambda|_V$ there are at most $C$ labels since $|V^\perp|=C$. Choose one good pair for each represented restriction. There are at least $R/4$ chosen pairs.

## Independent choices at a common row

Choose a complement $Z$ to $\langle u,v\rangle$ inside $V$ and any complement $W$ to $V$ in the row space. Write a row as $y=w+\alpha u+\beta v+z$ in these coordinates. Take binary functions of the form
$$
 f_1(y)=\alpha+\beta+a(w),\qquad f_{2,\tau}(y)=\beta+b_\tau(w).
$$
Make $f_1$ and all $f_{2,\tau}$ vanish on $E$. For each chosen $\lambda$ also make $f_{2,\tau}$ vanish on its $P_\lambda$. The first prescription uses distinct cosets. The second is consistent by (1), since adding $u$ leaves $\beta$ unchanged. The functions $b_\tau$ are independent for the chosen pairs. Take zero for unspecified offsets. Since $0\in E$, all offsets at zero vanish.

Within each pair assign the two values $\kappa=0,1$ in either order, with $\kappa=0$ on any column in $J$. Use exponent
$$
 M(y,x)=\lambda(y)+\lambda(v)f_1(y)+\kappa f_{2,\tau}(y).            \tag{2}
$$
This is exactly one legal cut. In row coordinates $(w,\alpha,\beta,z)$ the corresponding column coordinates are
$$
 (\lambda|_W,\lambda(v),\kappa,\lambda|_Z).
$$
These range bijectively over the whole cube since $\lambda(u)=0$. The two extra terms after the dot product are $\lambda(v)a(w)$ and $\kappa b_\tau(w)$, with $\tau$ determined by the suffix. Thus the signs are Hadamard. Equivalently, different suffixes cancel over $V$ and within a suffix different prefixes cancel over $W$.

On every first-batch row the two functions vanish. On a first-batch column $\lambda(v)=\kappa=0$. Hence the first replies are correct. The second replies can be those of any one such completion. Swapping $\kappa$ independently on the chosen pairs leaves them unchanged by the prescriptions on $P_\lambda$.

On the single row $v$ the exponent is $\kappa$ since $f_1(v)=f_{2,\tau}(v)=1$. Every chosen pair contains just one active coordinate. For the common mask output by the deterministic algorithm we can align all those active terms with the sum of the others. The raw peak is at least $R/4>\sqrt{d\ln(4d)}$, exceeding the target for an indicator of weight $d/2$. This is the [independent range argument](amplification.md#the-direct-sum) directly on a single row. It uses one common input and a single observed transcript.

## Matching the probe cost

Run the first two batches of [the dense decoder](dense.md) at $h=0$ with the known cut. This determines the list of possible corrections at each observed label. The decoder would read the signs on a basis of a learned row space $S$ in a third batch. We show how to gather enough information in batch two instead.

Let $K$ be the common constant-difference space of all corrections, computed after batch two by annihilating the differences within each recovered Fourier support. It contains the unknown final $r$-space, and hence $S$. In particular $\operatorname{codim} K\le c$. For all possible dimensions $i\le c$ use the row spaces $P$ of the [rank maps](../kh-sprint-2026-12-19/h1/dispersers.md) with $i$ output bits. Some such $P$ complements $K$, by injectivity on $K^\perp$ at $i=\operatorname{codim} K$. For each candidate split a basis of $P$ into two halves as evenly as possible and let their spans be $P_1,P_2$.

Include the following rows on **every** column in the second batch, for every candidate, before knowing $K$.
$$
 \bigcup_{e\in\{0,e_1,\ldots,e_n\}} (e+P_1)\ \cup\ P_2 .
$$
The total is at most $\sqrt C\,\mathrm{poly}(n+1)$ rows. After learning $K$, find a complement from the list by linear algebra. For each physical unit $e$ solve $e=k_e+p_1+p_2$ for $k_e\in K$, $p_i\in P_i$. The $k_e$ span $K$ by projection along $P$. The two queried row addresses $e+p_1$ and $p_2$ differ by $k_e$. Their sign product in each dephased column is its constant derivative there. Because these derivatives multiply under addition and $A[0,x]=1$, this determines the column values on a basis of $S$ as required. All setup is charged. In particular no search through quadratic lists of row pairs is required.

The two-batch cost is now within logarithmic factors of the lower bound for the displayed parameters. Once $u$ is known from the first replies, probing it can reveal the bits $\lambda(v)$ in (2), which can in turn expose $v$ modulo $u$. The proof places all the later probes simultaneously for this reason.

## Finite tests

Run `python3 -B artifacts/h-geometry/twins.py`. Bits are low first, and $u=7,v=56$. At width 64 use the labels of $u^\perp$ in increasing order, with two copies separated by 32 positions, and use the copy bit as $\kappa$. The complement $W$ has bits 0 and 3 clear. Use $a(w)=[w=6]+[w=48]$ and $b_\tau(w)=[w=48]$. Compare the initial table with two alternatives. All agree on the twelve specified rows and columns $0,1,2$.

* Swap just the pair $4,36$. The table changes in 64 cells and retains 32 rows as full sign strings. On the support $\{0,\ldots,10,32\}$ negate just coordinate 32. The raw peak drops from 12 to 10 across a target of $\sqrt{24\ln256}\approx11.54$. In the new table columns $1,5,4,32$ have pointwise product $+1$. Their mask signs have product $-1$, ruling out complete alignment or anti-alignment. Row zero gives ten.
* Instead swap every pair with $\lambda(v)=1$. This changes 1,024 entries and retains the entire row set. Every mask keeps its peak. The number of changed cells by itself misses the difference between the two tests.

At width 256 add $Z=\langle64,128\rangle$. For the eight restrictions indexed by $\lambda(v)+2\lfloor\lambda/64\rfloor$ add $[w=t]$ to $b_\tau$ with $t=18,20,22,34,36,38,50,52$ respectively. All 256 completions in the script are orthogonal and agree on the zero and unit lines and sixteen scattered entries. At row 56 all 256 sign patterns occur on the eight selected active terms. The parity mask on the first 128 coordinates gives all even sums from $-8$ to $8$. This checks independence at a small width. It does not force a violation at that width.

**Forcing a violation at a concrete width.** Repeat the width-256 test on $B=2^{15}$ column blocks, with separate choices of the eight swaps in each. Use the table
$$
 A[(z,y),(b,x)]=(-1)^{z\cdot b}A_b[y,x].
$$
This remains a single cut at four. Append $z$ to the old row suffix and $b$ to the old column suffix, allowing the swaps to depend on $b$. The width is $d=2^{23}$ and $R=2^{19}$, the power specified above. The zero and unit lines are common to all completions. Repeat the sixteen probes per block at $z=0$. With the first 128 positions active in each block, there are $8B=262{,}144$ independently changeable unit terms on row $(0,56)$. Every fixed mask therefore fails on some completion since the target is $\sqrt{2^{23}\cdot25\ln 2}<15{,}000$. The parity mask from the small test can be made to give $8B$ there by taking its upper endpoint in each block. This uses the verified small calculation and the written product formula. It is one specified schedule, independent of the averaging proof for arbitrary allowed schedules.

The upper-bound check spans every one of the 2,824 nonzero subspaces of six bits by the prescribed differences using coordinate complements. Enumerating all coordinate planes substitutes for the asymptotic list generator only in this finite test.
