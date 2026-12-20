# Two hidden Walsh stages with arbitrary wiring between them

Let $d=2^k$. Suppose that before unknown signed permutations of both axes the bit table has the form
$$
 a\cdot c+N_c(u,v),\qquad
 N_c(u,v)=f_c(u)+\sigma_c(u)\cdot v,
 \qquad a,c\in\mathbb F_2^p,\quad u,v\in\mathbb F_2^q,\qquad p+q=k. \tag{1}
$$
Each $f_c$ is **arbitrary** and the $\sigma_c$ are **independent arbitrary permutations**. The dimensions, the physical locations, the phases and all permutations are hidden. This includes every row-decorated, independently permuted inner Walsh table. Column decorations are absorbed in the outer physical signs. Orthogonality follows by summing over $a$ between different $c$ and using the permutation for columns with equal $c$.

**Theorem.** Deterministic scalar sign access suffices for $\widetilde O(d)$ discovery, followed by $O(md(1+k))$ exact-real operations for a shared sign mask and all transforms with the stronger $\log(2md)$ peak. The [H1 time and peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) also hold if either (1) or its transpose is promised, without naming which. The latter guarantee uses [large exact registers](circuit.md) in general.

This removes the polynomial-degree premise of the [interpolation result](polynomial-grid.md). Unlike [two large translation groups](two-groups.md), only one axis needs many global translations. The new ingredient is finding affine pieces **within** the column groups while the groups themselves are still unknown.

## 1. One projected orbit

Dephase in bits. After changing origins this preserves (1). Indeed for anchors $(a_*,u_*),(c_*,v_*)$, translate $a,c$ by their anchors and choose a new origin for $v$ in each group. The new $v$ coefficient is $\sigma_c(u)+\sigma_c(u_*)$, still bijective. All remaining terms independent of $v$ beyond the outer pairing give a new $f_c$. Thus row translations in $a$ act by adding the linear form in $c$. Within each fixed $c$ the physical column vectors in bits form a $q$-dimensional affine space.

Assume $p$ given at first. Write $P=2^p$, $Q=2^q$. As in [the singleton step](two-groups.md#1-separating-one-point), label rows on at most $k$ physical columns, obtain a singleton label $z$, and find the full period group $G$ of this **multiset** of labels. In the projected coordinates the $a$-translations give an injective image $D\le G$ of dimension $p$. For each $g\in G$ let $r(g)$ be the unique row with label $z+g$. Write $M$ for the dephased table. For every physical column $y=(c,v)$ form the function
$$
 h_y(g)=M_{r(g),y}+M_{r(0),y}.
$$
For $b\in D$ corresponding to $a_b$ one has $h_y(g+b)=h_y(g)+a_b\cdot c$. Thus $h_y$ is affine on each $D$-coset. For fixed $g$ it is affine in $v$ on each true column group. We will shrink $G$ while preserving $D$ until **every** $h_y$ is linear on $G$.

## 2. Making the whole orbit linear

At the present $G$ of dimension $t$, obtain $\lambda_y\in G^*$ by evaluating $h_y$ only on a basis and extending linearly. This costs $O(d(1+k))$. A mismatch anywhere gives a strict cut. For the offending $y$ find all $b$ for which $h_y(g+b)+h_y(g)$ is constant in $g$. This is the annihilator of differences of frequencies of nonzero Walsh coefficient of $(-1)^{h_y}$, by translation and inversion. It contains $D$. If it were all of $G$, then $h_y$ would be linear since $h_y(0)=0$, contradicting the mismatch. Replace $G$ by this smaller subspace, keeping the same base label $z$. It still acts on the multiset. Each cut takes $\widetilde O(d)$ and there are at most $k$ cuts.

First test the counts of $\lambda_y$ for uniformity on $G^*$. If unequal, find a nonzero $g$ with nonzero Fourier coefficient. The true sum of $(-1)^{h_y(g)}$ over $y$ vanishes by row orthogonality. Comparing both sums on all columns at this $g$ locates a mismatch.

For uniform counts use two [affine hitting lists](dispersers.md). Let $R_0\subset G$ affinely span each coset of every $p$-space, and $J\subset G^*$ affinely span each coset of every $(t-p)$-space. To get the first, hit every $(p-1)$-flat, using the whole space for $p=0$. Use the corresponding convention on the second axis. The sizes and generation costs are $\widetilde O(2^{t-p})$ and $\widetilde O(2^p)$ respectively. Check
$$
 h_y(g)=\lambda_y(g)\quad(g\in R_0,\ \lambda_y\in J)
$$
using **all** columns with these observed labels. Uniformity gives $d/2^t$ columns per label, so this costs $\widetilde O(d)$.

Why is a pass exact? For any tested column the difference is affine on each $D$-coset and vanishes on the spanning list, so the equality holds on $G$. Write $\pi:G^*\to D^*$ for restriction, identifying $D^*$ with the true $c$-coordinates. Consequently $\pi(\lambda_y)=c$ for all tested columns. For fixed $c$ let $H_c$ be the image of all its $v$ under $v\mapsto\lambda_{(c,v)}$. This image is affine by construction. It contains $J\cap\pi^{-1}(c)$ since every observed label occurs and **all occurrences** of a tested label have the indicated $c$. Hence $H_c$ contains the entire flat $\pi^{-1}(c)$. If it also contained a point over $c'\ne c$, its direction would still contain $\ker\pi$, so it would contain all of $\pi^{-1}(c')$. This contradicts the test on that flat. Thus $H_c=\pi^{-1}(c)$.

It follows that all tested columns of each $c$ together affinely span its $v$-space. The full preimage of an affinely spanning set under a surjective affine map spans, since its differences include the kernel and span modulo the kernel. For each $g$, the difference $h_y(g)+\lambda_y(g)$ is affine in $v$ and vanishes on these columns. It vanishes everywhere. In particular each observed label fiber is now a known physical sublist of a single column group, affine in $v$ and of size $N=2^{k-t}\le Q$.

## 3. Learning a short spanning sample on the columns

On the row side use [the sample with all multiplicities](two-groups.md#2-short-samples-which-span-each-orbit) for this $G$ on the original projected labels, with lower dimension $p$. Call the sample $R$. It has size $\widetilde O(Q)$, contains a representative of every true $a$-orbit, and includes whole label fibers. On the columns, for each $\lambda\in J$ choose just an affine basis of the $N$ physical columns at this label. This is possible at cost $\widetilde O(Q)$ per label, as follows.

Columns of the fiber remain distinct on $R$ since their differences are independent of $a$. On the restricted columns begin with empty labels, compare two colliding columns on $R$ and use a differing row to extend the labels on all $N$ columns. Each coordinate is an affine function on the true fiber and is independent modulo constants of those previously selected, by this collision. After at most $k-t$ pivots the labels are distinct. They fill their cube, so use the origin and the unit labels as an affine basis. The case $N=1$ uses just the one column.

Let $S$ be the union of these bases. It has size $\widetilde O(P)$, costs $\widetilde O(d)$ to find and affinely spans every true column group by the full-preimage argument. Read $R\times S$.

## 4. From one orbit to the whole table

The [greedy panel construction](two-groups.md#3-separating-all-rows-and-columns) on $R$ now works with this $S$. Distinct rows differ on half the columns, hence on at least $P/2$ true groups. The difference is affine within each group and is detected there by $S$. Greedy separation therefore needs at most $\lceil 2|S|(1+2\ln d)/P\rceil$ columns. Any original label collision translates into $R$ under a common $a$-shift with the pair difference unchanged. Thus extending the original labels by this panel separates all rows. The [generator tests and subgroup cuts](two-groups.md#4-discovering-the-full-translation-groups) for row shifts work on the same rectangle. The tested difference is constant on the original $a$-orbits of rows and affine within each column group.

For unknown $p$, try all values from zero to the initial group dimension. Abort a guess on any inconsistency, on dropping below dimension $p$, or on exceeding its stated cut, pivot or panel limits, imposing the same caps even on invalid guesses. Such guesses still have the same cost bounds by the multiplicity rule, the uniformity test before using the small rectangle and $t\ge p$. Take the union of all completed row-separating panels and run the generator tests against **each retained rectangle separately**. At least the true guess succeeded. A true shift passes every additional test, since all tests compare actual entries. The original row group of size $P$ is contained in the recovered full row translation group $K$.

Group the physical columns by their restriction to $K$, evaluated on its generators. As in the [period factorization](tensor.md#compiling-a-nontrivial-period), all $|K|$ groups have size $d/|K|$ and restricting to row representatives gives square Hadamard tables. Each group is contained in one $c$ by restriction to the original translations. The further conditions on $v$ are affine since the generators use differences of two physical rows. Each restricted inner table therefore has signed characters as rows on an affine space, with all characters distinct by orthogonality. It is signed permuted Walsh. Dephasing, binary collision pivots and dual coordinates recover each Walsh table in time near-linear in its order, hence $\widetilde O(d)$ together. The common outer table is Walsh on $K$. Use [weighted composition](compact.md#composition-work-and-peak) and restore signs and normalization for the stated bound.

## 5. Orientation and boundary

If either orientation is allowed, run both procedures within their bounds. Return only syntactically valid descriptions with explicit row and column permutations, signs and Walsh groups of the specified sizes. Check these properties in near-linear time. Every such description defines a sign matrix, even for a wrong guess. At least one is correct. To compare two candidates, apply their transposed unnormalized circuits to $(1,3,\ldots,3^{d-1})$. Their integer outputs agree exactly where the columns agree since the highest differing power outweighs all lower ones. For a disagreement read that one actual column and discard the false candidate. If no difference occurs either description suffices. This comparison uses $\widetilde O(d)$ exact-real operations, including forming the powers. A transposed choice gives the [circuit selector](circuit.md) and exact transforms. It need not give the stronger logarithm of the forward orientation.

At $p=q=2$ use $\sigma_c(u)=u$ and $f_c(u)=u_1u_2 c_1 c_2$. Using the four unit columns and the origin singleton, the projected group is the whole four-bit cube and $\lambda_{c,v}=(c,v)$ is uniform. Yet every column with $c=11$ gives a nonlinear $h_y$, and the constant-derivative cut leaves exactly the $a$ directions. Uniformity alone would lose the switch. The proof also needs the common row translations. Allowing unrelated outer permutations for each $u$ can destroy these, and arbitrary inner Hadamards need not be affine on $v$.

Run `python3 -B group_recovery_check.py` here. In addition to the [common checks](two-groups.md#6-exact-transforms-and-examples), the replay checks the uniform four-bit example above. Across the 84 grid instances it made 24 cuts on nonuniform counts, 11 after the uniformity test passed and 13 in the global group tests. One artificial incorrect guess leaves four labels $0,3,2,2$ at the two-pivot cap. The replay rejects it before reading a third pivot. It does not run the orientation comparison or signing walk.
