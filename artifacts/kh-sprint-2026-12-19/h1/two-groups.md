# Learning two translation groups at the cost of one representative rectangle

Let $A$ be a sign Hadamard of order $d$. Write $M$ for the dephased binary table, with $-1$ encoded by one and both anchor lines zero. Reading and retaining the two original anchor lines costs $O(d)$ and leaves all later scalar probes at constant cost. Use the [translation spaces](parallel.md) of the **sets of full bit vectors**
$$
 K=\{h:\mathrm{rows}(M)+h=\mathrm{rows}(M)\},\qquad
 L=\{h:\mathrm{cols}(M)+h=\mathrm{cols}(M)\}.
$$
Their sizes $P,Q$ divide $d$. These are invariants of the signed permutation class. They need not be named on input. A zero space has size one.

**Theorem.** Given an integer upper bound $U\ge d^2/(PQ)$ with $U\le d^2$, raw scalar access suffices for deterministic recovery of an exact compact description in
$$
 \widetilde O(d+U)
$$
word operations including probes. One can select a shared mask and certify the [H1 peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for any fixed bank of $m\ge1$ rows in $\widetilde O(md+U)$ [exact-real operations](scan.md#statement), including setup. It suffices to know the upper bound, with neither individual space size nor its generators given. In particular H1 holds whenever $PQ\ge d/m$ and also at a known polylogarithmic relaxation. $U=d^2$ recovers the time order of the general scan. The theorem makes no test of an unsupported smaller budget.

The algorithm combines [group refinement](parallel.md#exact-subgroup-recovery) with the [uniform affine hitting construction](dispersers.md), and uses an extension of [integer column codes](factor-codes.md). Large rank is allowed. The key to the probe bound is that one isolated label suffices to start each axis.

## 1. Separating one point

Use a list of physical columns to label the rows by their bits on that list. Start with the empty list and all rows in one cell. From the current cell choose two distinct rows if possible. Read both in full, find a differing column and read it on all rows. Append the column to the list and continue in the smaller nonempty child of the current cell. Within $\lfloor\log_2 d\rfloor$ steps there is a singleton label, since the rows are distinct. There is no assertion about the size of the other cells. Make column labels independently by the transposed procedure.

Any true row shift acts on these labels by adding its restriction to the chosen columns. This restriction is injective **on $K$**. A shift with zero restriction would preserve the singleton, whereas a nonzero translation has no fixed row. Thus in each true $K$-orbit the observed labels are distinct and are a coset of a single projected space $K'$, of size $P$. Analogous facts hold on the columns.

Compute the group $G$ of translations preserving the **multiset** of row labels, so $K'\subseteq G$. One may form the frequency array on the label cube of size at most $d$. A shift is a period precisely when every frequency with nonzero Walsh coefficient annihilates it, by Fourier inversion. Take the null space by binary elimination. This costs $\widetilde O(d)$. Every occupied $G$-orbit has constant multiplicity per label. Compute the column analogue too.

## 2. Short samples which span each orbit

For a guessed lower bound $2^p\le P$, put $g=\dim G$ and identify each occupied $G$-orbit with $\mathbb F_2^g$ by translation and a basis. If $p\ge1$, use a list hitting every affine flat of dimension $p-1$ in this space. By [Corollary 2](../../../drafts/rank-dispersers-and-hadamard-signing.pdf) its generation cost and length are $2^{g-p+1}\,\mathrm{poly}(1+g)$. For $p=0$ take the whole space. In each orbit take **every physical row** over every selected label. Remove repetitions. Call this set $R_p$. For a column guess $2^q\le Q$ obtain $S_q$ similarly.

By constant multiplicity,
$$
 |R_p|\le(d/2^p)\,\mathrm{polylog}(2d),\qquad
 |S_q|\le(d/2^q)\,\mathrm{polylog}(2d).
$$
The estimate holds even if a guess is too large, skipping guesses exceeding the respective observed dimension. Under a valid guess, within each true row orbit the selected rows affinely span the orbit in its translation coordinates. Indeed each half defined by a nonzero linear functional there contains a $(p-1)$-flat when $p\ge1$. Both halves are hit, and taking entire label fibers retains the right physical rows. Singletons are included for $p=0$. The same holds on the columns.

Use all pairs of nonnegative guesses within the observed dimensions with $2^{p+q}\ge d^2/U$. The true dimensions are among them. Read the rectangles $R_p\times S_q$. Their total size is $\widetilde O(U)$.

## 3. Separating all rows and columns

Use the rectangle for the **exact** dimensions first in the analysis. Any two distinct rows differ on exactly half the columns. On each $L$-orbit the difference of those two bits is an affine function of the translation. It is nonzero somewhere on at least $d/(2Q)$ orbits, hence on at least $d/(2Q)$ members of $S_q$ by the spanning property. This is at least an inverse-polylogarithmic fraction of $S_q$.

Greedily choose columns of the rectangle to separate all rows of $R_p$. At each step maximize the number of still colliding pairs separated. For each candidate column this count is the sum over current cells of the product of the two child sizes, so one pass over the rectangle suffices. Averaging over the columns shows that the remaining count drops by an inverse-polylogarithmic fraction until zero. Thus the number of steps is polylogarithmic. For an explicit common cutoff let $H_q$ be the hitting list size on one column-label orbit divided by $2^{g_c-q}$ where $g_c$ is the observed column group dimension. Then $|S_q|\le H_q d/2^q$. Use at most $\lceil 2H_q(1+2\ln d)\rceil$ steps or an integer upper bound of the same order. Even a wrong guess has this polylogarithmic cap.

Append these columns to the original row labels by reading whole columns. Two rows previously colliding at label $z$ can be simultaneously moved by a true shift to a label sampled in $z+K'$. Both translated rows then lie in $R_p$ because the whole fiber was retained. Their bit differences in every column are unchanged. Thus separating the sampled rows separates **all** rows when combined with the original labels.

Do this on both axes and take the union of the panels from all guesses, retaining the original panels too. At least the exact pair succeeds. All labels are now distinct and have polylogarithmic length. The guesses never have to be certified individually. The full cost so far is $\widetilde O(d+U)$.

## 4. Discovering the full translation groups

Compute the stabilizer of the new row labels by the [sparse trie procedure](fingerprint.md#a-deterministic-subroutine-on-sparse-binary-sets), since their ambient cube may now be large. Every true shift is still represented. Initialize $F$ to this stabilizer. An element $g\in F$ gives a known permutation $\pi_g$ of the rows by label addition. With row 0 the dephasing anchor, the test for a true shift is
$$
 D_g(i,j)=M_{\pi_g(i),j}+M_{i,j}+M_{\pi_g(0),j}=0
 \qquad\text{for all } i,j .
$$
Indeed a genuine shift adds the same vector on every row, equal to the image of row zero. Conversely the identity exhibits a translation of the entire row set.

For each generator of $F$ check the identity on the **original sampled rectangles** for all guesses, querying the necessary additional entries at the indicated images. This is exact. For each $j$ the function $D_g$ is constant on true row orbits since translations in the observed coordinates commute and the two added shift bits cancel. For each $i$ it is affine on every true column orbit as a sum of three physical entries. Therefore a failure would appear on the rectangle of the exact guess. The cost for a generator is $\widetilde O(U+d)$.

After a failure at $(i,j)$ use the [one-column cut](parallel.md#exact-subgroup-recovery). On $F$ form
$$
 h(x)=M_{\pi_x(i),j}+M_{\pi_x(0),j}.
$$
Every genuine row shift is a period of $h$, whereas $h(g)\ne h(0)$. Replace $F$ by this strictly smaller period space and restart. Since $|F|\le d$ this costs $\widetilde O(d)$ by a Walsh transform. At most $\log_2 d$ cuts and quadratic-logarithmic many generator tests suffice. When all pass the genuine group is known. Apply the transposed argument to find the other group. These operations use binary elimination, short labels, exact integer counts, comparisons and indexing.

## 5. The representative rectangle and the mask

Find representatives $i,j$ of the two sets of orbits by dictionary lookup and write their translated points as $(i,a)$ and $(j,b)$ in bases of $K,L$. Read the $d^2/(PQ)$ entries $B_{ij}=M_{(i,0),(j,0)}$. The exact description is
$$
 M_{(i,a),(j,b)}= B_{ij}+a\cdot y_j+x_i\cdot b+a^\top T b. \tag{1}
$$
For each row shift the bit added is a function of the physical column only, linear in the shift. The column counterpart holds too. Taking a mixed difference therefore gives a bit independent of the starting row and column, linear in each shift. These are the entries of the pairing $T$. Single differences at the representatives give $x_i,y_j$. Querying each basis shift on the anchor and its opposite representatives and using the two-shift differences costs $\widetilde O(d)$. In particular the orbits need not be mutually orthogonal.

The three terms beyond $B$ in (1) are an inner product of $O(\log(2d))$ bits. In the [residue construction](factor-codes.md#substituting-row-bits-in-a-residue-calculation), with original anchor signs $\alpha_i=A_{i0}$ and $\beta_j=A_{0j}A_{00}$ on physical indices, replace the common packed row sign $D$ by
$$
 D_j=\sum_i(-1)^{B_{ij}}\sum_a \alpha_{i,a} E_{i,a}.
$$
Use this for all physical columns $(j,b)$. The inner sums cost $O(d)$ and the outer ones together cost $O(d^2/(PQ))$. The factors for the remaining binary inner product and the original column signs are unchanged. Each $D_j$ is still bounded by $d$ times the product of the moduli. The size, single root division and enclosure arguments therefore apply with only logarithmic overhead. This is an exact-real selection and certificate result, allowing large integer registers.

## 6. Exact transforms and examples

Put $t=\operatorname{rank}T$. The subspace $L_0$ of column shifts pairing trivially with every row shift has size $Q/2^t$. Group the columns by their restriction to $K$, meaning the functional giving the bit added under a row shift. Each group has $d/P$ columns by Walsh inversion and row orthogonality. It is a union of $L_0$-orbits by definition. Thus
$$
 h=d\,2^t/(PQ)
$$
is an integer. In each group keep rows indexed by the $d/P$ representatives of $K$. The resulting square inner table is Hadamard by column orthogonality, since summing over the full row orbits would multiply inner products by $P$. It has a column translation subgroup of size $Q/2^t$, acting freely even after restriction since the inner columns are distinct. Group its rows by the corresponding functional to get $h$ rows per group, again by orthogonality. There is a Walsh transform on the column shifts per column orbit, then one $h$ by $h$ sign transform per functional, followed after all inner groups by the outer Walsh transforms on $K$. To see the middle transform directly, for a row of restriction $\eta$ the signs on each column orbit are the representative sign times the character $\eta$. Apply the Walsh transform there and multiply the resulting list for $\eta$ by the table of representative signs. This costs $\widetilde O(mdh)$ overall, with all addresses and signs obtainable from (1). For large $h$ the earlier selection guarantee does not require these exact outputs.

For example, before arbitrary signed permutations consider
$$
 M_{(a,u),(c,v)}=a\cdot c+u\cdot v+f(u,c),
 \qquad a,c\in\mathbb F_2^p,\quad u,v\in\mathbb F_2^q,
$$
with **arbitrary** $f$. Orthogonality follows by summing in $v$ for different $u$ and in $c$ otherwise. The $a$ and $v$ translations give mutually annihilating spaces with sizes multiplying to $d$. Hence $U=d$ works. Also $t\le \log_2 P-p+\log_2 Q-q$ by writing the pairing in bases extending these spaces. Thus $h=1$ and all transforms are fast. At $p=q$ and $f(u,c)=\mathbf 1_{0\ne u=c}$, the slice $a=v=0$ already contains an identity of size $\sqrt d-1$ in dephased bits, so the rank can exceed every polylogarithm.

Conversely, tensor any order-$n$ sign Hadamard with Walsh of the same order. The repeated Walsh part gives $PQ\ge n^2=d$ although the other factor is arbitrary. If that factor has no periods in either axis then $P=Q=n$, $2^t=n$ and $h=n$. This explains why the selection proof uses the representative rectangle only once per query. At the opposite extreme a table with no translations at all has $P=Q=1$ and this method charges a full scan. It leaves unrestricted H1 open.

Run `python3 -B group_recovery_check.py` here. The combined replay checks this algorithm and the [one-sided version](two-walsh.md) on 84 scrambled grid instances, counting 9,748,485 raw reads including repeats, plus four Paley products. It compares every reconstructed sign and the packed column residues in the two-group cases. It uses exhaustive periods on the small supports and weight-bounded lists meeting all the required flats. Their size is unsuitable as an asymptotic substitute for the rank disperser.

The order-512 regression has true group sizes 4 and 128. Only 244 distinct labels were present on the first row panel. The chosen rectangle has 384 rows and 32 columns. The replay starts the greedy row separation from one cell containing all sampled rows. The number of column parts is $d/Q=4$. Substituting $Q$ permits only seven columns, too few to distinguish 384 rows. The corrected cap is 207 on this sample using its logarithm instead of the larger table logarithm. The greedy rule uses nine. Starting with the existing labels can reduce this count. An integer test for the short-word model is given in [Lemma 6](../../../drafts/learning-hidden-hadamard-structure.pdf#page=4). Both orientations are checked.
