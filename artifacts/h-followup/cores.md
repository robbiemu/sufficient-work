# Where the edits to a Hadamard core go

[John Colvin, *How far are large sign determinants from a Hadamard core?*](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean) gives the determinant threshold, the construction and a distance lower bound. We keep his border and his count of individual sign changes. Write $d=q^2$, $q$ even, $q\ge8$. A **core** is the $d$-square sign block left after deleting one row and one column of a sign matrix $X$ of order $d+1$. The threshold is
$$
|\det X|\ \ge\ d^{d/2}(q+2-6/q).
$$

* Colvin's `SignDistance.result` forces more than $q^{3/2}/8$ changes from any sign Hadamard for every such core. [Keeping the determinant loss](border.md) improves this to more than $d/6$.
* For **the designated core in his construction**, the nearest sign Hadamards are exactly six labelled matrices at distance $3d/4$. Every nearest repair changes exactly $d/4$ signs in each of three rows. One mask passes on all six Hadamards and fails on the core.
* [H1c](../../records/e6ba0bed-2407-4ff2-ac9c-2875237d1318.md) concerns a different set of alternatives. With Walsh as center it already has a reviewed common-mask radius of order $d\sqrt{\log d}$ among sign Hadamards. The proof below uses its comparison identity to infer the location of edits. A determinant lower bound on the larger matrix does not put the core in that set.

## A localized comparison

Let $K,M$ be sign Hadamards, $s$ a sign mask and $T$ three rows on which $Ks$ vanishes. Suppose $\|Ks\|_\infty\le2q$. Let $D$ be a sign table agreeing with $K$ off $T$ and satisfying $|(Ds)_i|=d/2$ for $i\in T$. Write $e_r$ for the number of differences between $M_r$ and $D_r$ and $u=\sum_{r\notin T}e_r$.

For $i\in T$, expand in the rows of $K$ and use orthogonality of the rows of $M$ as in the [common-mask proof](../kh-sprint-2026-12-19/h1/cube.md#the-sufficient-radius). Keeping the factors before taking a maximum gives
$$
d(Ms)_i
=\sum_{r\notin T}\langle M_i,K_r-M_r\rangle(Ks)_r,\qquad
|(Ms)_i|\le \frac{2}{d}\sum_{r\notin T}e_r |(Ks)_r|\le 4u/q .
$$
Each changed entry moves a signed sum by at most two. Hence $2e_i\ge d/2-4u/q$. Summing over the three rows gives
$$
\operatorname{dist}(D,M)\ \ge\ 3d/4+(1-6/q)u. \tag{1}
$$
This estimate only uses orthogonality at the two Hadamard endpoints. It gives a positive penalty for edits outside $T$ as soon as $q>6$.

## Apply it to the construction

Use Colvin's `SignMatrices.result` construction whenever a Hadamard of order $q/2$ is available, in particular `SignMatrices.powers` for $q$ a power of two. Denote its `finalH` by $F$ and its three marked rows by $T$. In the [construction](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean#L297-L338), `pair_sum` makes these rows balanced, with every row sum in $\{0,q,2q\}$ and some attaining $2q$. The lemma `triple` gives columnwise product $+1$ on $T$.

Let $J$ be the columns where all three signs are positive. Then $4\,1_J=\mathbf1+\sum_{i\in T}F_i$, so $|J|=d/4$. Set
$$
s=\mathbf1-2\,1_J,\qquad K=F\operatorname{diag}(s),\qquad
D=K+2\,1_T1_J^\top.
$$
These are [`negBlock` and `core`](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean#L362-L402). The border is a $+1$ corner with a negative top row to its right and a positive left column below it. Colvin's [`lift_det` and `result`](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean#L483-L565) attain the threshold for this border. Any simultaneous relabelling used to pass to finite indices preserves the identified core up to row and column labels.

Here $Ks=F\mathbf1$ while $(Ds)_i=-d/2$ on $T$. The raw all-ones peak limit $b=\sqrt{2d\ln(4d)}$ obeys $2q<b<d/2$ for $q\ge8$ (check $q=8$, then $q^2/8-\ln(4q^2)$ increases). Thus the mask crosses the limit. All $3d/4$ changes between $K$ and $D$ are in three rows. Equation (1) proves this distance is minimal and forces $u=0$ in every equality case.

## All nearest repairs

Every minimizing $M$ agrees with $K$ outside $T$, hence its remaining rows lie in the span of the three $K_i$ there. If $\sum_{i\in T}a_i K_i$ is a sign row, its entrywise square is constant. Each cross product $K_iK_j$ for distinct marked rows is the remaining marked row of $F$, since the common column signs cancel and the triple product is one. These three rows are mutually orthogonal and balanced, so $a_i a_j=0$ for each pair and exactly one coefficient is $\pm1$. Orthogonality now requires a signed permutation of the three rows.

For $i,j\in T$, $\langle D_i,K_j\rangle=d\,1_{i=j}-d/2$. Each permutation has exactly one sign choice giving distance $d/4$ in all three rows, positive on fixed points and negative elsewhere. This gives $3!=6$ labelled nearest tables. The marked responses stay zero under every such signed permutation, so the same mask works on all six. By (1) the core itself is not Hadamard. Nothing here asserts a three-row description for other deletions or all threshold matrices.

## Check at order 65

Run `python3 -B artifacts/h-followup/core_check.py`. It builds the two joins from the order-four Walsh matrix and checks the Grams, signed row sums and the full integer determinant by fraction-free elimination. The determinant divided by $64^{32}$ is $37/4$. The mask goes from 16 to 32 across $b\approx26.64$. Of the 48 signed permutations exactly six have distance 48. The proof above excludes all other matrices. The [verification notes](verification.md) distinguish the external Lean run, local theorem and written arguments.
