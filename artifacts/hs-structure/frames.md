# Two arbitrary repeated factors from one observed group

Consider raw scalar access to a sign Hadamard of order $d=t^2$ for a power of two $t$. Supply just the positions of one column group of size $t$ (or one row group). Before independent signed permutations of both axes assume
$$
 A_{(y,a),(b,j)}=U_{ab}\,\epsilon_{yb}\,V_{yj}.                        \tag{1}
$$
Here $y,a,b,j$ run from $0$ to $t-1$. Groups fix $y$ or $b$. The raw order-$t$ Hadamards $U,V$ can differ and the $t^2$ signs $\epsilon$ are arbitrary. All three tables are unknown. Summing first over $j$ proves row orthogonality for different $y$ and summing over $b$ handles the other distinct rows.

**Result.** Deterministic discovery costs $\widetilde O(d)$ work and scalar probes. The following costs include discovery in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).

* Compute the exact row sums or any polynomially bounded integer product in either orientation in $\widetilde O(d)$.
* Solve the [two-half problem](halves.md) for every pair of physical halves in $\widetilde O(d)$, with nonnegative score and $\Omega(d/\log(2d))$ exact input faces.
* Select and certify one [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for any real bank of size $m$ in $\widetilde O(md)$.

These are separate operations. The signing algorithms use long registers. The claim for products concerns polynomial integers.

### Prior scope

The [rank-one grid algorithm](../h-geometry/blocks.md) recovers both partitions from one group even with independent factors in every group. It solves the flat bank by copying one row per group. Here repetition of the two factors lets us read enough to handle **arbitrary** banks. The [translation algorithm](../kh-sprint-2026-12-19/h1/two-groups.md) can work without any group supplied when both translation spaces together are large. Repeated factors need not have large translation spaces. The [bounded-order tensor result](../kh-sprint-2026-12-19/h1/tensor.md) also dispenses with the pilot under a different promise. In (1) both factor orders grow as $\sqrt d$.

### A short panel which tolerates hidden shifts

Read a single raw $t\times t$ sign Hadamard $F$. We want to learn $t$ more copies of it, each with an arbitrary row permutation and independent signs on both axes. The column order is common. This costs $\widetilde O(t^2)$ in total.

Use bits for signs, negative equal to one, and add the first column's bit to each entry of its row. This removes row signs and makes column zero vanish. The distinct row set $X$ now translates as a whole under column sign changes. First find $O(\log(2t))$ coordinates separating $X$. With rows partitioned by current labels, a uniformly chosen column separates half the still-unseparated pairs in expectation by orthogonality. Choose a best one greedily. Counts of each bit in each class compute all scores in $O(t^2)$ per iteration. Include column zero.

Strengthen this panel so that every translation of the panel labels preserving their set extends to a translation preserving $X$. Such translations form a binary space of order at most $t$, since each is determined by the image of the first label. Enumerate them by trying those $t$ images, testing translated labels by sorting, and take generators by binary elimination. A generator permutes rows uniquely. It extends precisely when the full bit difference from each row to its image is the same for all rows. If a generator fails, append a column witnessing two different bits of that difference and restart. The enlarged stabilizer restricts injectively to the old one, since distinct labels were already separated. Its image misses the failed generator and therefore its order at least halves. Passing generators suffice by composition. This [translation test](../kh-sprint-2026-12-19/h1/two-groups.md#4-discovering-the-full-translation-groups) costs $\widetilde O(t^2)$ here.

Let $X_0$ be the final panel labels. Build a dictionary of the sorted lists $X_0+u$ for all $u\in X_0$, storing one $u$ per distinct list. This takes $\widetilde O(t^2)$ including lexicographic comparisons and storage. For each copy read the panel on every row. Normalize at column zero, translate by the first observed label, sort and look up the resulting list. A binary search takes $\widetilde O(t)$ even with full list comparisons. Matching labels using the returned $u$ identifies a row permutation. Relative to the true matching it may differ by a panel translation, but this extends to a common full translation by construction. Read one full row of the copy to obtain the remaining translation against the matched row. Restore the observed first-column signs. This gives every entry, represented by one row label and sign per row and one sign per column of the copy. It never expands $t$ full copies.

### Recovering the hidden factors

Use the [repeated-pattern sampler](../h-geometry/sampler.md) twice as in the grid algorithm, first on the supplied column group and then transposed on one recovered row group. Each application has $t$ orthogonal patterns of length $t$ each repeated $t$ times up to sign. This gives the classes $y$ and $b$ up to renaming in $\widetilde O(d)$ work. A supplied row group reverses the order.

Choose one physical row $p_y$ and column $c_b$ per group. For $p$ in group $y$ and $c$ in group $b$, consider
$$
 F_y[p,b]=A[p,c_b],\qquad G_b[c,y]=A[p_y,c],\qquad D_{yb}=A[p_y,c_b].
$$
All $F_y$ are row-permuted copies of the same $U$ in the common order of the $b$ groups with independent signs on both axes. All $G_b$ have the analogous property for $V^\top$. Learn the two lists by the panel algorithm, taking the first member of each list as reference, and read $D$ directly. Every group rectangle has rank one, hence
$$
             A[p,c]= F_y[p,b] D_{yb} G_b[c,y].
$$
In particular the recovered representation is of the form
$$
             A[p,c]=\alpha_p\beta_c F_{u(p),b} M_{yb} G_{v(c),y},       \tag{2}
$$
where $F,G$ are the two references and $M$ absorbs $D$ and the column signs of the two alignments. Labels $u,v$ are permutations within each group. The charged discovery needs only short words, assuming the cited sampler construction. There is no assumption that a particular latent labeling is unique.

### Computing with the representation

For a [common subset query](../kh-sprint-2026-12-19/h1/scan.md#1-common-subset-queries) let $E_p$ be the integer that is one at physical row $p$ and zero elsewhere modulo the row moduli of the [CRT calculation](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis). Form
$$
 L_i=\sum_{p:u(p)=i} E_p,\qquad N_z=\sum_{p:y(p)=z} E_p,\qquad
 C_c=\beta_c\left(\sum_p\alpha_p E_p\right)
       \left(\sum_i F_{ib}L_i\right)
       \left(\sum_z M_{zb}N_z\right)
       \left(\sum_z G_{v(c),z} N_z\right).
$$
The three tables of sums take $O(t^2)$ operations each since they depend only on $b$ or only on $v(c)$. Modulo the row-$p$ modulus one gets exactly $A[p,c]$. Do not reduce each code separately. Each parenthesis has absolute value at most $d$ times the product of the moduli. This changes the [single root division bound](../kh-sprint-2026-12-19/h1/factor-codes.md#substituting-row-bits-in-a-residue-calculation) by at most a constant factor over a single packed sign, as the code has four factors. The entire calculation uses $\widetilde O(md)$ operations, with $\widetilde O(d)$ bits per integer for polylogarithmic degrees.

A degree-one query gives all entries of a bounded integer product. Transposition exchanges the two factors. The [charged scan](../kh-sprint-2026-12-19/h1/scan.md) and its [final check](../kh-sprint-2026-12-19/h1/circuit.md#checking-the-result) give the sharp shared-mask bound. The [discounted walk](discount.md#from-the-comparison-to-faces) gives the separate arbitrary-halves result.

### Why separation alone is insufficient

At $t=16$ take the dephased bit table
$$
      f(a,b)=a\cdot b+a_2a_3 b_0b_1
$$
on four-bit strings. If two rows have different $a_2a_3$, summing over $b_2,b_3$ gives zero inner product. When they agree use ordinary character orthogonality. The zero and unit columns separate all rows, with the full four-bit cube of labels. The shift by $e_2$ therefore preserves the panel. At $b=e_0+e_1$ its difference is $a_3$, so no full translation realizes this permutation. That single column witnesses failure. The panel refinement is needed before accepting an arbitrary match.

The initial group and the repeated factors do real work. Independent unrelated factors in each group still permit the earlier flat mask, but the common panel dictionary can fail and the three compact sums in (2) need not exist in that form. This result gives no way to infer a first group from an unrestricted table.
