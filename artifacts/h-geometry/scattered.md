# What scattered first reads can resolve

Take the [single dense cut](twins.md) with hidden affine row coordinates and an arbitrary permutation of the columns. Use $n$ bits, $d=2^n$, and an upper bound $b\ge1$ on the multiplicity of any unit label after dephasing. Suppose $b$ is polynomial in $n+1$.

**Two deterministic batches suffice to reconstruct the table using $d\,\mathrm{poly}(n+1)$ scalar probes.** This includes the case of two copies used in the [fixed-line lower bound](twins.md#hiding-the-distinction-between-two-columns). Even the position of the single cut can be hidden. The first addresses have near-linear generation time. [One search](tuples.md) uses $2^{O((n+1)^2)}$ operations to choose part of the second batch. [A faster rule](scores.md) covers the specific lower-bound construction. The conclusion therefore concerns **probes**, leaving the [HS total-time requirement](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open in two batches.

The main issue is the order of play. For a fixed table, a few random rows separate every pair with high probability. A deterministic learner has to name rows that work for **all** tables consistent with its first replies. We find a common large set of distinguishing rows for each pair within each guess of the hidden space. There are few enough guesses to hit all those sets at once.

## One hidden space and many copies

Include the axes through zero and the physical unit rows in the first batch. As in [the dense decoder](dense.md#first-batch-and-the-two-hidden-spaces), the dephased exponent is
$$
 M(y,x)=Y\cdot X+g(Y_{\le c},X_{>c}).
$$
Here $Y$ is linear, $X$ bijective, $V=\ker Y_{\le c}$, $C=2^c$, and a column has label $\lambda_x$ given by the linear interpolation of its unit exponents. Its correction is
$$
 F_x(y)=(-1)^{M(y,x)+\lambda_x(y)}.
$$
These signs are known at all probed cells. A fixed suffix $X_{>c}$ occurs on $C$ physical columns whose labels cover a coset $\Lambda$ of $V^\perp$ once each. All have the same correction. Call this a slot. A coset with multiplicity $m$ has $m$ slots and $mC$ columns, with one column of each slot at every label.

Fix a complement $W$ of $V$ in the row space. Each slot has the form
$$
 F_i(w+v)=a_i(w)(-1)^{\delta_i(v)},\quad w\in W,\ v\in V .
$$
Within one occupied coset the linear functionals $\delta_i$ on $V$ are distinct. Indeed, the suffix is the character of the dephased column on $V$, and all labels in the coset have the same restriction to $V$. Thus two different slots in one coset disagree at exactly half the rows in **each** $w+V$. At least $m-1$ slots have a nonzero $\delta_i$.

## A first panel that works before the labels are known

Let $t$ be the least power of two at least $2b$. For each $c$ put $K=\max(1,C/t)$. Give every physical column a list of extra row probes. Require this property simultaneously for all $c$.

> For any $K$ physical columns, any surjective binary linear map from row addresses to $s$ bits with $s\le\min(n,c+1)$ sees **more than $15/16$** of its outputs on the union of their probed rows.

This hits every set of density at least $1/16$ described in those bits. In particular, among the $C$ columns of any slot with $\delta_i\ne0$, fewer than $K$ can look like an uncorrected character on their own probes. Its negative values occupy half the patterns in the $c$ bits of $w$ and the one bit $\delta_i(v)$. Thus the all-character first replies cannot support even one repeated label. This already rules out carrying over that part of the fixed-line proof.

Here are two ways to obtain the panel.

* For probe count alone take $L$ independent uniform rows per column, for fixed $c$. Failure on a given set of columns, map and forbidden output set of relative size at least $1/16$ has probability at most $(15/16)^{LK}$. There are at most $(n+1)2^{nK+n^2+2C}$ such choices. Since $C/K\le t$, a sufficiently large $L=O((n+1)^2+t)$ works. Exhaustive search is finite.
* For generation use [Ta-Shma, Umans and Zuckerman, Definition 1.3 and Theorem 1.4](https://www.cs.tau.ac.il/~amnon/Papers/TUZ.C07.pdf#page=6). With error $1/32$, $d$ left vertices and threshold $K$, use only the weaker parameters of degree $D=\mathrm{poly}(n+1)$, $M_0\ge K/\mathrm{poly}(n+1)$ right vertices and polynomial-time neighbor queries. Every $K$ columns together reach at least $31/32$ of the right vertices. For each $s$ use all the project's [$s$-by-$n$ rank maps](../kh-sprint-2026-12-19/h1/dispersers.md), including the zero map for $s=0$. At each neighbor $i$ numbered from zero enumerate
  $$
     z=(iJ+j)\bmod 2^s,\quad 0\le j<J,\quad J=\lceil 2^s/M_0\rceil .
  $$
  Regard $z$ as $s$ bits and probe $H^\top z$ for each rank map $H$. The full list of $M_0J$ words covers each word at least $\lfloor M_0J/2^s\rfloor$ times. Since $\lfloor q\rfloor>q/2$ for $q\ge1$, deleting at most $1/32$ of the neighbors loses strictly fewer than $1/16$ of the words. For a given surjection $P$, some $H$ makes $PH^\top$ invertible by injectivity on the row space of $P$. This proves coverage. Both $J$ and the number of rank maps are polynomial in $n+1$. Looping over $c,s$ costs only a polynomial factor. Small dimensions can use the full set.

## Stability for an entire set of possible replies

Fix the first replies, a candidate $V$ admitting a completion, and one occupied coset $\Lambda$. Work with **all** completions for this same $V$. Choose any one as reference. Denote its slots by $F_i$, $1\le i\le m$, and their sets of physical columns by $A_i$, of size $C$ each. The labels and their multiplicities are already fixed.

In another completion some slot $G$ receives at least $\lceil C/m\rceil\ge K$ columns of $A_i$. For $K=1$ it is enough that this count is positive. The two functions agree at all probes there. If their derivative characters on $V$ differ, the disagreement has density $1/2$ in at most $c+1$ bits, namely $w$ and the difference character on $v$. This contradicts the panel property. Thus their characters coincide. Now disagreement depends on $w$ alone and has density less than $1/16$. Since the characters are distinct in each list this identifies a unique matching $G_i$ for every $i$.

It is important that this closeness still holds **after taking the union of possible changes**. For any subcollection of completions let $T_i\subset W$ be the union of the sets of $w$ on which the matched $G_i$ differs from $F_i$. Then
$$
 |T_i|< C/16 \quad\text{for every }i.                         \tag{1}
$$
To see this, start with the empty collection and add completions one at a time. If (1) first fails, all $T_j$ at that step still have size less than $C/8$ by the individual bound. For $j\ne i$ consider **all** columns in $A_i$ that went to slot $j$ in any completion so far. None of their probes can be in
$$
 \{w+v:w\notin T_j,\ F_i(w+v)\ne F_j(w+v)\}.
$$
This set has density greater than $7/16$ and uses only the $c$ coordinates of $w$ and one nonzero character bit on $v$. Thus fewer than $K$ such columns ever went from $i$ to $j$. At least $C-(m-1)(K-1)\ge K$ columns stayed at $i$ throughout. The inequality holds also for $K=1$. Their probes avoid **every** change to slot $i$, so applying the panel to $w$ alone gives $|T_i|<C/16$. This contradicts a first failure. The argument applies to the full finite collection.

For any two slots $i,j$ the rows outside $T_i,T_j$ in their $w$ coordinate where $F_i\ne F_j$ have density greater than $7/16$. Every completion with this $V$ distinguishes these two matched slots there. This conclusion allows the assignment of slots to physical copies to vary.

## One simultaneous second batch

There are at most $2^{n^2}$ spaces $V$ by listing padded generating matrices, at most $d$ cosets per space and at most $d^2$ pairs per coset. A list of $O((n+1)^2)$ independent uniform rows misses any one fixed distinguishing set with probability at most $(9/16)^{\text{list length}}$. A union bound gives a **single** list hitting them all.

For deterministic selection enumerate the possible completions and choose the first row list of a sufficient length that separates all pairs of columns with equal labels in each completion. This test uses only the first replies. The proof shows that the search succeeds. Read those rows on every column in the second batch. In parallel make the second request of [the dense decoder](dense.md#second-batch-and-recovery-with-a-given-cut-bound), with $h=0$ and all cut guesses. It recovers the exact correction lists. Compare each observed correction pattern on the separating rows with the recovered patterns at its label. Each physical column has a unique match. Undo the anchor signs. This replaces the third batch and keeps the probe bound.

The preliminary construction is independent of the table and its labeling. The short second list depends on the replies and need only separate the remaining assignments. The [common directions example](directions.md) explains why requiring it to span spaces by differences is a substantially stronger test.

## Rounding boundary

The ceiling matters. At $n=7,c=3$ let $Y=(P,Q)$ take the physical units to $(p,0)$ for $p=1,2,4$ and to $(p'_j,e_j)$ for $p'_j=3,5,6,7$ respectively. This is invertible. Take $X=x$ and $g(p'_j,z)=z_j$, zero elsewhere. Then $Q\cdot z$ cancels the extra term on every unit. The eight observed labels each have multiplicity $m=16$, but $C=8$ and $K=1$. Here $C/m=1/2$.

## Finite check and remaining cost

In [the width-256 example](twins.py) [add](scores.py) $y=x,x+7$ on each physical column, with binary addition. On these 512 cells alone, 160 columns of the base table disagree with their unit character at least once. Of the eight target pairs these probes distinguish $12,44,37,76,108$ in the script's order. The other three swaps survive, leaving eight completions of that family. Replacing 7 by 56 distinguishes all 128 pairs because the second correction bit changes under translation by 56. This hand-sized panel illustrates the difference between detecting a correction and resolving its assignment. It is not the universal construction.

The [tuple test](tuples.md) avoids exhaustive search through tables. Finding the common rows in near-linear time without a promise such as the [frequent correction](scores.md) remains open here. The stability argument also uses a multiplicity bound through $t$. An exponential multiplicity can make the first panel too expensive. Neither limitation is a mask lower bound.
