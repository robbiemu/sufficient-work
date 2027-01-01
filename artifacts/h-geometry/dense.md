# Reading dense interactions in two or three batches

Here a **batch** is a set of scalar sign addresses chosen before any of its answers. We combine [the shuffled labels](shuffle.md) with [the spectral decoder](twobatch.md). A large sign change can affect half the entries. The sparsity used below belongs to two different Walsh transforms, one on rows and another on the **lists of columns sharing a label**.

## Result

Use the [binary network](shuffle.md) with raw signs of order $d=2^n$. Its row coordinates $Y$ are an unknown affine bijection of the physical row bits. Its column coordinates $X$ are an arbitrary bijection. Up to signs of entire rows and columns, its exponent is
$$
 Y\cdot X+\sum_{i=a}^b g_i(Y_{\le i},X_{>i}),\qquad 0\le a\le b\le n .
$$
Only an upper bound $h\le n$ on $b-a$ is supplied. All functions can be dense. For a single cut take $h=0$ regardless of the cut position.

**Claim.** Deterministic exact reconstruction as a linear circuit needs at most three batches and $d\,2^h\,\mathrm{poly}(n+1)$ probes, word operations and circuit size, including generation. If the observed labels defined below are distinct, two batches suffice. When $2^h$ is polylogarithmic in $d$ this yields [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for any real bank by the [charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md), in $\widetilde O(md)$ exact-real time. This improves the round count of the recursive discovery argument on this promise. We do not prove that the third batch is necessary.

## First batch and the two hidden spaces

Read the two axes through zero and every physical unit row. Dephase all reads using the anchors and call the resulting table $A=(-1)^M$. As in [the earlier reduction](flags.md#finding-a-split), we can take $Y$ linear, $X(0)=0$, and every $g_i$ zero when either argument is zero. Undo the anchor signs in the final circuit. Label each column $x$ by the physical linear functional $\lambda_x$ with $\lambda_x(e_i)=M(e_i,x)$ on the row units. For each column define a correction and for each possible label a multiset
$$
 F_x(y)=A[y,x](-1)^{\lambda_x(y)},\qquad
 \mathcal F(\lambda)=\{F_x:\lambda_x=\lambda\}.
$$
Empty lists count. The members of any one list are distinct by column orthogonality.

Set $r=n-a$. Let $U$ be the kernel of the first $a$ hidden row coordinates and $V$ the kernel of the first $b$. Thus $V\subseteq U$, $\dim U=r$, and $\dim U-\dim V\le h$.

1. At fixed $X_{>a}$, varying the remaining coordinates multiplies the column by exactly the characters with frequencies in $U^\perp$. The observed label runs once through an affine coset of $U^\perp$ and $F_x$ stays fixed. Hence $\mathcal F$ is constant on each coset of $U^\perp$. Any scalar coding of these lists as a function of $\lambda$ has Walsh support inside $U$.
2. Each $F_x$ is a character times a function constant on cosets of $V$. Its Walsh support lies in an affine translate of $V^\perp$, of dimension at most $c(r)$ where $c(j)=\min(n,n-j+h)$.

The first property bounds how many labels one must inspect. The second bounds the rows needed at each inspected column. Their product before logarithmic factors is at most $2^r 2^{c(r)}\le d2^h$.

## A reusable sampling rule

For $0\le i\le n$ let $P_i$ include all
$$
 H^\top z+e,\qquad z\in\mathbb F_2^i,\quad e\in\{0,e_1,\ldots,e_n\}
$$
for the [rank-disperser family](../kh-sprint-2026-12-19/h1/dispersers.md) of $i$-by-$n$ maps $H$. Include the zero map at $i=0$. This list has size and construction cost $2^i\,\mathrm{poly}(n+1)$. A scalar function with Walsh support in an unknown affine subspace of dimension at most $i$ is recovered from these values in the same work for the integer data used below.

Indeed use a map injective on a linear space of dimension $i$ containing all differences of the support. Its unshifted restriction transform has one occupied bucket per supported frequency. Any map with a collision has fewer. Pick a maximizing map, then use the shifted ratios to recover each frequency bit and the unshifted coefficient, exactly as in [the second batch](twobatch.md#second-batch--learn-all-corrections). For a zero function every list is empty. The argument works on a translated list by shifting the function first and undoing the known character signs on its coefficients. The values on the sample uniquely specify the function within the class even if two proposed containing spaces differ.

## Second batch and recovery with a given cut bound

Use every guess $j=0,\ldots,n$ simultaneously. For each choose a translate $q_j+P_j$ of the label sample that minimizes the number of physical columns it selects. Average cost is $|P_j|$ for the deduplicated set, counting all occurrences of a repeated label. All translate counts are found with one binary group convolution on the multiplicities as in [the shuffled algorithm](shuffle.md#using-the-observed-labels). Read **all** columns having those labels on $P_{c(j)}$. Construction and probing cost $d2^h\,\mathrm{poly}(n+1)$ over all guesses. In transforms use every sample occurrence with its multiplicity.

First consider the true guess $j=r$. For each selected column recover the full spectrum of $F_x$ by the row rule. At each sampled label sort the resulting lists of frequency-coefficient pairs to give a canonical multiset of spectra. Give each distinct multiset its own integer code, including the empty multiset when it occurs. Sorting variable-length descriptions can use a binary trie in time linear in their total bit length. Every true multiset occurs on this sample since the unshifted planes of the label rule hit every coset of $U^\perp$, even after translation. All coefficients can be scaled by $d$, and codes and sums need $O(n+1)$ bits.

Apply the same sampling rule in the label variable to the code. Its spectrum spans a space $S\subseteq U$ of row directions. By Walsh inversion the code and hence the multiset depends only on the key $\lambda|_S$. This determines all labels, in $O(d(n+1))$ further work by a full Walsh inversion. We may use one pointer to the sorted description per key. Write $m_k$ for the number of corrections at key $k\in S^*$. There are $d/|S|$ labels per key, so
$$
 \sum_k m_k=|S|.
$$
Call each pair $(k,F)$ with $F$ in this key's list a slot. Thus each slot has exactly one column at every label extending $k$. We still need to identify those physical columns.

## A small local transform on each row class

Compute $T\subseteq S$ by annihilating all differences **within** each slot's spectral support. It suffices to use differences from one supported frequency per slot. This gives the common space inside $S$ on which each $F$ has constant multiplicative derivative. It contains $S\cap V$. Therefore
$$
 u=|S|/|T|\le 2^h .
$$
Choose linear complements $W$ to $S$ in the row space and $D$ to $T$ in $S$. For each slot and a supported frequency $\xi_F$ we have
$$
 F(w+z+t)=F(w+z)(-1)^{\xi_F(t)},\qquad w\in W,\ z\in D,\ t\in T.
$$
The table of $F$ on $W+D$ for every slot costs $|S|\cdot d/|T|=du$ signs. Prepare it by grouping spectral coefficients by their restrictions to $W+D$ and inverting there. There are at most $|S|2^{c(r)}\le d2^h$ coefficients over the slots. This also allows any later individual lookup in polynomial time in $n+1$.

For fixed $w\in W$ form conceptually the square sign matrix
$$
 L_w[v,(k,F)]=(-1)^{k(v)}F(w+v),\qquad v\in S.
$$
It is Hadamard. For two different slots choose extensions of their keys to the full row space with **arbitrary** restrictions on $W$. The corresponding physical columns are distinct. Their inner product is the Walsh coefficient, up to normalization, of the inner product of the two $L_w$ columns as a function of $w$. We can obtain every frequency on $W$ by choosing the two extensions. All coefficients vanish by orthogonality, so the two local columns are orthogonal for every $w$.

Within $L_w$ each slot has the character
$$
 \theta(k,F)=k|_T+\xi_F|_T
$$
along $T$. The space of functions with this character has dimension $u$. Orthogonality permits at most $u$ slots per character. Counting all $|S|$ slots forces exactly $u$ at each. The restricted columns in one such group are orthogonal already on $D$, since products are constant over each $T$-coset. At $h=0$ the routing to characters is a permutation.

## Third batch and applying the circuit

For each physical column with an ambiguous key, probe the row directions of a basis of $T$ and all of $D$. Dephasing gives $F(0)=1$. Thus the basis probes give $\theta$, and the $D$ probes distinguish the $u$ columns of the corresponding group in $L_0$. Prepare a lookup by these signatures. All addresses are fixed by batch two. This costs $O(d(n+u))$ probes. If every label occurs once there is no ambiguity.

For each slot the input consists of one value per frequency $\lambda|_W$. Take the Walsh transform on $W$ for each slot. At each $w$, multiply the resulting vector by $L_w$ by first using the order-$u$ sign matrices on $D$ within each character group. Then take a Walsh transform on $T$ for each fixed $z\in D$. This is exactly the sum of the physical columns weighted by the input at the rows $w+z+t$. Setting up and applying all the small sign matrices costs $O(du)$, and the Walsh stages cost $O(d(n+1))$. No dense $L_w$ storage is needed.

## Why a hidden cut position causes no extra batch

After the second replies, process guesses $j$ in increasing order. For a guess use the construction above, with $j,c(j)$ in place of $r,c(r)$. Reject a guessed decoding if any nonzero unshifted bucket of a chosen maximizing map has a unit-shift ratio other than $\pm1$, if the recovered frequency misses its bucket or if the decoded spectrum fails to reproduce the samples. To check the samples, accumulate the proposed coefficients in each map's buckets with the signs for each shift, then compare with the restriction transforms already computed. This costs $2^{c(j)}\,\mathrm{poly}(n+1)$ per sampled column. For the code transform one can also use a full inversion on the $d$ labels. Before accepting, require the following checks.

* The code inversion uses only sampled integer codes and $\dim S\le j$. Its predicted list lengths match the observed multiplicities at **every** label. Check these lengths before expanding the descriptions over slots.
* Require $u\le2^h$ for the proposed lists before preparing the $W+D$ tables. Check the slot counts per character and the distinct signatures used in the third batch.
* For each guess $l\ge j$ compare at every label sampled for $l$ the predicted and actual **multisets of joint patterns** on $P_{c(l)}$. For a column the whole row pattern stays together when sorting. Compute the observed $F_x$ using the known labels. Compare without looking up an unknown assignment to the individual columns.

A true guess passes. We need only analyze $j\le r$. Every correction decoded in such a guess is exact because $c(j)\ge c(r)$. Every proposed correction comes from a sampled column, so even at an incorrect guess it belongs to the true row class of functions with spectral support in a translate of $V^\perp$. Comparing joint patterns at $l=r$ therefore forces equality of the **full** multisets of corrections on every label sampled there, by uniqueness in the row rule.

Give both multiset functions the same injective scalar coding. The proposed function depends only on $\lambda|_S$ with $\dim S\le r$. The truth depends only on $\lambda|_U$ with $\dim U=r$. Both are recovered uniquely from the same translated $P_r$ values by the label rule, so they coincide everywhere. Taking the first passing guess is sound. This avoids having to certify an arbitrary prediction on unsampled cells.

The checks fit the bound. For example a spurious code inversion can be discarded by an exact full transform, using only integer sums and known denominators. Once the multiplicities match, there are exactly $|S|\le2^j$ slots with at most $2^{c(j)}$ frequencies per slot. Pattern construction and sorting for the last check cost at most a polynomial in $n+1$ per second-batch sample, using the prepared lookups. Summing over guesses adds only polynomial factors.

## Example and boundary

Run `python3 -B artifacts/h-geometry/dense.py` for six dephased order-64 examples with one cut at three, seed 37 and row basis $1,2,11,4,21,38$. Columns are shuffled. Each nontrivial correction uses all eight possible frequencies in its affine space. The first three examples have distinct labels and take no third batch. In the second, $\dim S=2<3$ and three of four slots move. In the last example eight physical columns share each occupied label. The second batch selects 56 columns and the replay uses 24 additional scalar reads for the remaining eight. All 64 basis vectors and a mixed integer vector reproduce the raw action in every example. The script uses a known cut, explicit spans, coordinate projections and exhaustive translations. It tests the case $h=0$ of the proof.

For a hand check with $h>0$, let $n=4$, $X=x$, $Y=(y_1+y_3,y_2+y_3,y_3,y_4)$, $g_2=Y_1Y_2X_3$ and $g_3=Y_1Y_3X_4$. The labels are $(x_1,x_2,x_1+x_2+x_4,x_4)$, so every even-parity label occurs twice. The corrections for these two choices of $x_3$ are
$$
 (-1)^{x_3(y_3+Y_1Y_2)+x_4(y_3+Y_1Y_3)} .
$$
The multiset depends on the parity test and on $x_4$. Each changes the list, so $S$ is spanned by the bit masks $7,8$ in low-bit-first order. Direction $7$ changes $Y_3$ only and the second term has a nonconstant difference there. Direction $8$ has constant difference, giving $T=\langle8\rangle$ and $u=2$. The sign at row $8$ gives $x_4$, and row $7$ distinguishes the two choices of $x_3$.

For a lower bound explaining the role of repeated labels in a fixed first panel see [the twin-column construction](twins.md). With two widely separated arbitrary cuts, the row and label sample sizes can multiply to much more than $d$ times polylogarithmic factors. The [sparse changes](twobatch.md) allow another decoder at that boundary. Neither argument assumes this structure for general Hadamards.
