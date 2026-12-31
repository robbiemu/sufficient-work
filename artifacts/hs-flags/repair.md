# Repairing a predictor with a near-linear number of changes

Let $A$ be a supplied raw order-$n$ sign Hadamard, $B$ a predicted sign table of that size, and suppose their Hamming distance is at most $nK$, for known $1\le K=\operatorname{polylog}(n)$. Assume deterministic production in $\widetilde O(n)$ charged work including setup of $B$ as a linear circuit of size $\widetilde O(n)$ supporting the [packed exact-real operations and transposition](../kh-sprint-2026-12-19/h1/circuit.md). Use adaptive probes of $A$.

**First result.** If $B$ is Hadamard, the following single decision service suffices for deterministic recovery of **all** changes in $\widetilde O(n)$ charged work, provided each decision costs $\widetilde O(n)$.

* Given a row set and the public prediction with a list of already confirmed changes patched, do those rows agree with $A$ in every column?

This is equality on a rectangle with the full column set. The list is sparse and contains only actual changes. The **patched** sign table can fail to be Hadamard. A service returning one difference in the rectangle, if any, also suffices. We do not assume the decision can be made by testing the unpatched pair and ignoring hits on known cells. No product oracle on $A$ or flag measurements are needed for this result.

**Extension.** For arbitrary sign $B$ the same conclusion holds with the decision and exact products by $A$ on polynomially bounded integer vectors, each at cost $\widetilde O(n)$. Both results give a fast circuit for $A$ by sparse patching, hence [sharp shared sign selection](../kh-sprint-2026-12-19/h1/circuit.md) for any bank at the corresponding near-linear cost.

**Ordinary comparison variant.** With cheap predictor cell access, [one full comparison per pass](#strengthening-to-one-ordinary-hadamard-comparison) suffices in both results. The two tables in that comparison are always Hadamard. The service must return a differing cell when they differ. This removes the need for decisions on a nonorthogonal patched table.

For dyadic widths the [coarse flag search](equality.md) implements the decision under its hypothesis if the original predictor is a raw sign Hadamard with cheap scalar access, or is available through a compatible public circuit as specified below. The comparison is the only use of that search. The predictor assumption is substantive. These are conditional results for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## A row of minimum priority

Write
$$
 D=(B-A)/2,\qquad e_i=\|D_{i,:}\|_2^2,\qquad \sum_i e_i\le nK .
$$
Keep a list of confirmed changes, with $c_i$ in row $i$. Their entries of $D$ are known, since each equals the sign of $B$ there. Initially the list is empty. Call a row unresolved if it has an unconfirmed change.

In the first result give row $i$ priority $c_i$. In the extension we add a fixed nonnegative quantity to each priority. The decision on the full set tells whether we are done. Otherwise sort by increasing priority, breaking ties by index, and bisect using the decision on prefixes to find an unresolved row $p$ of **minimum** priority. Only $O(\log n)$ decisions are needed. Read the row and compute $d=e_p$ by comparison with the corresponding circuit output. Use the counts from before this read in the step below. Add all newly verified changes, including this row, at the end of the step.

Why take a minimum? If $c_p$ is already a good estimate of $d$, every row of substantially smaller count is known exactly. This allows a single repair step to treat an entire range of counts. If $c_p$ is much too small, the row must expose many previously unused indices, as we show next.

## The Hadamard predictor

Set
$$
             F=DA^\top=-BD^\top,\qquad F A=nD .
$$
Thus $|F_{ia}|\le\min(e_i,e_a)$ and $\sum_a F_{ia}^2=n e_i$. These are the identities from [repair with one affected row](../hs-actions/seed.md#why-one-row-sees-enough-of-the-change). We will use the following operation, justified below. For an index set $I$ and a positive bound $E$ with $E|I|\le n\,\operatorname{polylog}(n)$, find and confirm every change in a row with $e_i\le E$ at which
$$
                \left|\left(F_{:,I}A_{I,:}+Z\right)_{ij}\right|
                                      \ge n/2.                      \tag{1}
$$
Here $Z=0$ or is the exactly known contribution from the complementary rows. The cost is $\widetilde O(n)$ even though the degrees are unknown and there can be rows of larger degree. Only confirmed changes are added.

For each power of two $1\le t\le n$ maintain a set $I_t$ initially empty, consisting of indices $a$ known to have $e_a\ge t/2$. Whenever the set grows, perform (1) on the entire updated set with $Z=0$ and $E=32Kt$. This is affordable since $|I_t|\le2nK/t$.

### A count below half the degree

If $c_p<d/2$, take $t$ the largest power of two at most $d/(16K)$, or one if this would be smaller. Then $d\le32Kt$. Put $I=I_t$. At each of the more than $d/2$ unconfirmed changes of row $p$ the absolute partial sum from $I$ is less than $n/2$ by the most recent application of (1), also true when $I$ is empty. The full sum there has magnitude $n$. Thus
$$
    n\sum_{a\notin I}F_{pa}^2
       =\|F_{p,I^c}A_{I^c,:}\|_2^2\ge n^2d/8 .
$$
Entries with $|F_{pa}|<t$ contribute at most $nd/16$ to the sum of squares on the left before multiplication by $n$. For $t=1$ they vanish by integrality, and otherwise use $t\sum_a e_a\le nd/16$. We add every index with $|F_{pa}|\ge t$, allowing extra indices with $|F_{pa}|\ge t/2$. Indeed for $S_p=\{j:D_{pj}\ne0\}$, the known support of the read row,
$$
                 F_{pa}=-\sum_{j\in S_p}A_{pj}A_{aj}.
$$
Use the column sample below to estimate this within $t/4$ for every $a$, and add indices whose estimated absolute value reaches $3t/4$. This matters because reading row $p$ only gives a **column** of $F$ directly via $-BD^\top$. The new indices have
$$
                \sum_{\rm new}e_a\ge n/16
$$
because $F_{pa}^2\le d e_a$. There can be at most $16K$ additions of groups per scale.

### A count at least half the degree

Otherwise take $t\le c_p<2t$ dyadic. Every row in $U=\{a:c_a<t\}$ is completely known by minimality. Thus
$$
              Z=-B D_{U,:}^\top A_{U,:}
$$
has a fast circuit, since $D_{U,:}$ is a known sparse matrix and $A_{U,:}$ is obtained by patching $B$. Take $I=U^c$, so $|I|\le nK/t$. Perform (1) with $E=4t$. The sum with $Z$ is exactly $nD$, so every row with $e_i\le4t$ is repaired. At any later iteration in this same count range an unresolved row must have degree greater than $4t$, so its count is below half its degree. This case occurs at most once per scale.

## Computing the candidate lists

Here are the sampling and extraction details, also used in the extension. Write $L=A$ for the first result. In the extension $L=B$. In both cases $F=DL^\top$. We need the **columns** of $F$ at the sample positions, and the rows of $L$ there.

For any specified nonempty set of rows of $B$ we use the [deterministic panel construction](../hs-actions/seed.md#correlations-transfer-to-the-unknown-table) with any inverse-polylogarithmic accuracy $\xi$. In $\widetilde O(n)$ charged work it chooses a multiset of $O(\xi^{-2}\log n)$ rows matching every mean of $B_{aj} B_{ab}$ on that set within $\xi$. The [packed conditional sums](../hs-actions/stability.md#choosing-rows-without-knowing-the-changes) use the predicted circuit. This step only needs signs and the circuit. It also works on the transpose.

For the first result $A=B V$ with $V=B^\top A/n=I-2B^\top D/n$. Since $B^\top D=-D^\top A$, every absolute column sum of $V$ is at most $1+2K$. Thus a sample at accuracy $\xi=\epsilon/(1+2K)^2$ gives all corresponding means for $A$ within $\epsilon$. The transpose argument is identical. In particular the set update uses a sample of **columns** in $S_p$ with target accuracy $t/(4d)$, an inverse log power or larger. Read those columns of $A$ in full. This gives the required estimates of $F_{pa}$.

For (1) denote the target matrix by $Y=F_{:,I}L_{I,:}+Z$ and use a sample $\Pi$ of rows of $I$ giving accuracy
$$
                  \epsilon=\min(1/2,n/(16E|I|))
$$
for the means of $L_{aj}L_{ab}$. Round accuracies down to powers of two. Use
$$
        \widehat Y_{ij}= Z_{ij}
             +\frac{|I|}{|\Pi|}\sum_{a\in\Pi} F_{ia}L_{aj}.
$$
Use just $Z$ for $I$ empty. In the first result read the sampled rows of $A$ and compute each $F_{:,a}=-B D_{a,:}^\top$ by a predictor product. In the extension the sampled rows of $B$ come from the circuit and $F_{:,a}=D B_{a,:}^\top$ uses one product by $A$. Expansion of $F_{ia}=\sum_b D_{ib}L_{ab}$ gives
$$
               |\widehat Y_{ij}-Y_{ij}|
                     \le |I|\epsilon e_i\le n/16
                         \quad\text{when }e_i\le E.                \tag{2}
$$
No estimate on larger-degree rows is needed.

In all applications $\|Y_{i,:}\|_2\le15nK\sqrt{e_i}$, immediately by orthogonality in the first result. Use the [packed interval moment test](../hs-actions/seed.md#reading-only-the-candidates) with $k=\lceil\log_2(2n)\rceil$. Start with the full column interval per row, bisect passing intervals, and pass $J$ if
$$
                   \sum_{j\in J}\widehat Y_{ij}^{\,2k}
                                      \ge(3n/8)^{2k}.
$$
At any depth abandon a row if it has more than $\lceil 2^{15} K^2 E\rceil$ passing intervals. For a row with $e_i\le E$, each entry of magnitude at least $n/2$ in $Y$ passes with all its ancestors by (2). Every passing interval contains an entry of $\widehat Y$ of magnitude at least $3n/(8\sqrt 2)$, hence one of $Y$ of magnitude at least $n/8$. There are at most $64\cdot15^2 K^2 e_i$ such disjoint intervals. Thus the cap never loses a required row. For $e_i>E$ the cap bounds the number of intervals to expand by $O(K^2 e_i)$ as well. Consequently only $\widetilde O(n)$ intervals are tested in all, including failed children and initial intervals. Read the surviving singletons on $A$, obtain the predictions by [packed singleton queries](../hs-actions/repair.md#extracting-the-two-lists), and confirm changes.

For clarity, $|\Pi|\widehat Y$ has an integer-output linear circuit given by the known $Z$ and the sampled outer products. Its entries are polynomially bounded. In a batch of at most $n$ row-interval requests use one Chinese remainder idempotent per request, with prime powers exceeding twice the maximum possible integer moment after clearing the denominator. Sum the idempotents by row to give $u$ and on their intervals by prefix differences to give $v$. Decode the single integer
$$
              \sum_j v_j\left[\left((|\Pi|\widehat Y)^\top u\right)_j\right]^{2k},
$$
where the power is of the $j$th coordinate. Each residue contains just its requested moment. For $I$ empty use denominator one. This takes $\widetilde O(n)$ per batch including [setup and decoding](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding) with $\widetilde O(n)$ bits per encoded integer outside the supplied circuit. As above the number of batches is polylogarithmic.

## Extension to a general sign predictor

We give details because using $F=-BD^\top$ for a nonorthogonal predictor would give the wrong answer. Here the additional products by $A$ are used on ordinary polynomially bounded integer inputs. All packed operations still use public circuits.

Put
$$
 G=(BB^\top-nI)/2,\qquad R=(B^\top B-nI)/2,\qquad
 L=B,\qquad F=DB^\top=G-A D^\top .
$$
Then $F B=nD+2D R$, $|F_{ia}|\le e_i$ and $|F_{ia}|\le |G_{ia}|+e_a$. From $B=A+2D$ and $\|D\|_F^2\le nK$ we get
$$
 \|B\|_{2\to2}\le3\sqrt{nK},\qquad
 \|G\|_F,\|R\|_F\le4nK .
$$

### A fixed addition to the priority

Use $T=R/n$. Compute an orthogonal projection $P$ of rank $O(K^4)$ with
$\|(I-P)T\|_{2\to2}\le1/128$. Here is one way using only public circuits. Maintain the span of selected original columns of $T$, initially empty. Write $J=(I-P)T$. For nonzero columns $J_{:,j}$ consider the ratios
$$
                \frac{\|J^\top J_{:,j}\|_2^2}{\|J_{:,j}\|_2^2}.
$$
If the largest is at least $128^{-4}/(16K^2)$, add that original column of $T$. This decreases $\|J\|_F^2$ by the chosen ratio, so there are $O(K^4)$ additions. Otherwise $\|J^\top J\|_F^2\le128^{-4}$ by summing with the denominator weights and using $\|T\|_F^2\le16K^2$. This proves the bound, including $J=0$. The projection onto selected columns $V$ uses $V(V^\top V)^{-1}V^\top$. Use the corresponding integer columns of $R$ for $V$. The Gram determinants and cofactors have polylogarithmic bit lengths by the rank and entry bounds. Clearing common denominators therefore allows all squared column norms above to be computed by the same [packed squared-norm queries](../hs-actions/repair.md#extracting-the-two-lists), enlarging the bits per residue to polylogarithmic size. The chosen columns themselves are available by ordinary products. Computing $\|D_{i,:}P\|_2^2$ for all rows uses $DV$ and the small inverse Gram. This is where products by $A$ are needed.

For $C=2^{20}$ use priorities
$$
              w_i=c_i+C K\|G_{i,:}\|_2^2/n+
                            C K^2\|D_{i,:}P\|_2^2 .
$$
They are nondecreasing, with $\sum_i w_i=O(nK^3)$. The last two terms let us treat a row with substantial Gram error as having known positive priority even before many individual errors are located.

### Low priority

If $w_p<d/2$, then
$$
 \|G_{p,:}\|_2^2<nd/(2CK),\qquad
 \|D_{p,:}R/n\|_2
 \le\left(1/128+4/\sqrt{2C}\right)\sqrt d\le\sqrt d/64 .
$$
Take $t$ the largest power of two at most $d/(4096K^2)$, or one if smaller. Use the same growing sets $I_t$, now with $E=8192K^2t$ and known $e_a\ge t/2$ on $I_t$. For $I=I_t$ the most recent candidate list with $Z=0$ gives $|Y_{pj}|<n/2$ at each unconfirmed change. The full sum is $nD+2D R$. Therefore
$$
 \|F_{p,I^c}B_{I^c,:}\|_2
      \ge n\sqrt{d/8}-2\|D_{p,:}R\|_2\ge n\sqrt d/4,\qquad
 \sum_{a\notin I} F_{pa}^2\ge nd/(144K).
$$
Compute row $p$ of $F$ using $D_p B^\top$. Discard indices with $|G_{pa}|>|F_{pa}|/2$, costing at most $4\|G_{p,:}\|_2^2$ in squared mass. The rest have $|F_{pa}|\le2e_a$. Among these, entries with $|F_{pa}|<t$ cost at most $nd/(2048K)$ by integrality at $t=1$ or by $2t\sum_a e_a$ otherwise. Add all remaining indices to $I_t$ and rerun the candidate operation. Newly added entries have squared mass at least $nd/(256K)$, so they cost at least $n/(512K)$ of the degree sum since $F_{pa}^2\le2d e_a$. There are $O(K^2)$ such steps per scale.

### High priority

If $w_p\ge d/2$, choose dyadic $t\le w_p<2t$, possibly $t=1/2$. Now $U=\{a:w_a<t\}$ consists of completely known rows. Put $I=U^c$, so $|I|=O(nK^3/t)$. Run the candidate operation with $E=4t$ and the known circuit
$$
            Z=(G_{:,U}-B D_{U,:}^\top)B_{U,:}.
$$
In this case
$$
       Y=F_{:,I}B_{I,:}+Z=nD+2D H,\qquad
                       H=R-D_{U,:}^\top B_{U,:}.
$$
Indeed the term $A D_{U,:}^\top$ in the identity for $F$ has been replaced by $B D_{U,:}^\top$. We have $\|H\|_F\le7nK$, hence $\|Y_{i,:}\|_2\le15nK\sqrt{e_i}$ as required. In the low-priority operation the bound follows directly from $\|B\|_{2\to2}^2\le9nK$.

Additionally read every cell in rows $t\le w_i<2t$ and columns with $\|H_{:,j}\|_2^2>n^2/(1024t)$, comparing to the predictor and confirming differences. These columns are located by packed squared norms. The number of cells is $O((nK^3/t)(K^2t))=\widetilde O(n)$. In the remaining columns of a row with $e_i\le4t$ the term $2D H$ has magnitude at most $n/8$. Thus all rows in this priority range with $e_i\le4t$ are repaired. As priorities only increase and $t$ was chosen at the minimum unresolved priority, a later unresolved minimum in the same range must have degree greater than $4t$. This again gives at most one high-priority step per scale.

## Using the comparison and checking the boundary

There are only $O(\log n)$ relevant dyadic scales in either proof. Row priorities, set updates, samples, candidate extraction, checks and all decisions together take $\widetilde O(n)$ work.

For a [flag implementation](equality.md#a-verified-search) of the decision, use $M=(B-2D'-A)/2$ masked to the requested rows, with $D'$ the confirmed part of $D$. The new term is a known sparse matrix with $\widetilde O(n)$ entries. The equality proof only uses that each nonzero column of $M$ consists of signs on its support, that (4) there can be compiled, and that the final transpose product is available. Sparse gathers, signed sums and fanout take logarithmic depth with near-linear total size including padding. A raw Hadamard predictor with near-linear setup and polylogarithmic cell access can remain a private gate alongside $A$. Alternatively, use a public [compiler-compatible](../hs-actions/dense.md#compiling-linear-constraints) circuit for $B$ with short dyadics, polylogarithmically many vector registers, logarithmic depth, polynomial gains and near-linear setup. The latter also works for general sign $B$. Use [exact products](fixed.md#result) for $A$ and the predictor circuit and sparse patches for the public part of verification. The clock and independent verification convention of the equality search still applies. A fast packed circuit alone need not satisfy the extra condition for compiling the comparison.

For example negate rows zero and one of a Walsh predictor $B$. Here $K=2$, $D$ is supported on those two rows and $F=DA^\top$ has just the two diagonal entries $-n$. The first set update from row zero sees no signal from row one. With exact row means, taking just the first diagonal position in the set recovers row zero and leaves the second one invisible. The next minimum count is still zero and row one supplies a fresh group. This is the boundary where [one seed](../hs-actions/seed.md#shape-below-three-halves-and-two-boundaries) can lose its margin. The new proof pays for a sequence of discoveries by the total error count. Can the masked decisions be replaced by observations or products on the unpatched pair alone?

## Strengthening to one ordinary Hadamard comparison

In fact **finding a differing cell or certifying equality on two full sign Hadamards** suffices in place of the decisions on patched row sets, in both results. In the first result this still uses no product oracle on $A$. Assume the predicted Hadamard has polylogarithmic cell access for this version, and likewise the general predictor if using the extension. Sparse patches then retain cheap access. A differing-cell service on rectangles of Hadamard pairs suffices, as does a yes/no rectangle service by bisection. We do not infer a cell from a single yes/no decision on the full pair.

The problem is that a partially corrected prediction can have a bad Gram. A Gram test easily finds **some** unresolved row in that case, whereas the proof used minimum priority. Instead we process the high-priority cases speculatively, and show how a remaining discrepancy either gives a low-priority step or reveals one on a strictly lower scale.

### A pass with frozen priorities

Use the same sets $I_t$ for low-priority steps as above. At the start of a pass freeze all priorities $w_i$ at their current values, taking $w_i=c_i$ in the first result. Process the dyadic ranges $t\le w_i<2t$ in increasing order, starting at $t=1/2$ and stopping at the maximum priority. Smaller priorities can only be low in an unresolved row. In each range use the high-priority calculation with $U=\{a:w_a<t\}$ and $I=U^c$, replacing the supposed complete rows of $D$ on $U$ by the **currently confirmed** part $D'_{U,:}$. Use $C=B-2D'$ for the corresponding current prediction. In the first result this gives $Z=-B D'_{U,:}{}^\top C_{U,:}$. In the extension use $D'$ in the formulas for $Z$ and $H$, including the additional reads in the high-priority calculation. Keep the samples and the circuits for $\widehat Y$.

In this pass run the capped interval procedure and patch verified changes **only in the current range**. The claimed row energy bound for $Y$ may fail because $U$ could still contain errors. Nevertheless the cost bound holds. There are $O(nK^3/t)$ rows in the range by the sum of frozen priorities, and each expands at most $O(K^2t)$ intervals per depth. Equation (2) still holds when $e_i\le4t$ since $Z$ is used identically in $Y$ and $\widehat Y$. Also $U$ has its **final** patches for this pass when used in any range, because all subsequent patches concern other rows.

At the end find any unresolved row or stop. Test $C C^\top=nI$ by packed squared row norms of the difference, using the public patched circuit. On failure read one nonzero row of the difference by a circuit product. Since $C$ is a sign table it gives two distinct nonorthogonal rows. Read both rows of $A$ and compare to $C$. At least one differs. On success $C$ is Hadamard, so the assumed full comparison on $A,C$ applies. This is the only place that uses the service.

### Descending from a discrepancy

During the descent keep the patches fixed. Write $E'=D-D'=(C-A)/2$ for what remains after the pass. Read the unresolved row $p$ on both tables and determine $d=e_p$ using the original prediction. If its **frozen** $w_p<d/2$, run the low-priority step and start a new pass. Its mass argument uses the unconfirmed changes at the **start** of the pass, when there were more than $d/2$ of them. The growing sets and their already checked candidate lists have not changed. Thus the same group charge applies even if some of the changes have since been found.

Otherwise use the range $t\le w_p<2t$ with $d\le4t$. First compute
$$
               E'_{U,:} A_{p,:}^\top=C_{U,:} A_{p,:}^\top/2 .
$$
This uses a public circuit product on the read row, since $p\notin U$ and $A$ is Hadamard. If nonzero, a nonzero position gives an unresolved row in $U$. Continue from it.

Suppose this product vanishes. In the **general predictor** extension,
$$
       Y=nD+2D H+A E'_{U,:}{}^\top B_{U,:},\qquad
                    H=R-D'_{U,:}{}^\top B_{U,:}.
$$
The last term vanishes in row $p$. Hence that row has the stated energy bound and its risky columns were already scanned. In every other column a change meets (1) with $L=B$. The row could not have remained unresolved. This proves the descent for the extension.

For the **Hadamard predictor** the role of the two right-hand tables is different. We have
$$
              nD-Y=-B E'_{U,:}{}^\top A_{U,:}
                            +2B D'_{U,:}{}^\top E'_{U,:}.           \tag{3}
$$
Compute the full row $p$ of the stored $\widehat Y$ by its circuit. Some column $j$ has
$|\widehat Y_{pj}-nD_{pj}|>n/4$. Otherwise every changed singleton passes, and any interval of clean entries fails because $n^{1/(2k)}\le\sqrt2<3/2$. There are then at most $d$ passing intervals per depth, so the cap could not have prevented repair. By (2), $|Y_{pj}-nD_{pj}|>3n/16$ for the selected $j$.

Read column $j$ of $A$ and compare to $C$ on $U$. Any difference gives the desired lower row. Otherwise the second term of (3) vanishes at $(p,j)$. Since $B_p=A_p+2D_p$ and the product at the start of the descent vanished, some $h$ in the known support of $D_p$ satisfies
$$
        \left|\langle E'_{U,h}, A_{U,j}\rangle\right|>3n/(32d).
$$
We can find a column with a nonzero such correlation despite the restriction to $U$. Indeed
$$
 2\langle E'_{U,h}, A_{U,j}\rangle
       =\langle C_{U,h},A_{U,j}\rangle-n[h=j]
                                       +\langle A_{I,h},A_{I,j}\rangle .
$$
Compute the first inner products for all $h$ by one public transpose product. Use the stored sample on $I$ for the last ones. After division by two the uniform error is at most $n/(32\cdot4t)\le n/(32d)$ by the chosen sample accuracy. Maximizing the estimated absolute correlation on the support of $D_p$ therefore gives a genuinely nonzero one. Read that column and compare to $C$ on $U$ to locate a lower unresolved row.

Each descent reduces the dyadic range strictly, so it costs only polylogarithmically many reads of whole lines and near-linear circuit evaluations. Apart from the terminating pass, each pass adds a charged group to one of the growing sets. This proves the claimed bound with comparisons only on full Hadamard pairs. The [charged equality search](equality.md) can supply them directly without compiling any patched nonorthogonal prediction.
