# Which ambiguity actually costs work?

In the [prime Paley problem](../../../docs/hadamard-paley.md), assume two independent hidden orders, a known marked border and an exact template after dephasing. Write $q$ for the prime core size, $q\equiv3\bmod4$, and $d=q+1$. A label list uses distinct rows. Simultaneous translation and multiplication by a square on the two axes preserve the template. In an ordered list we normalize the first two labels to $(0,1)$ or $(1,0)$ by that symmetry, keeping both cases. Each orbit of ordered lists has exactly one representative since $-1$ is nonsquare.

A **history** on ordered positions means the statistics observed on every subset of these positions from a specified family. Use one of these three tests throughout a search.

* Triples use the common-plus count $T$ on every triple.
* Through four uses these counts and all signed fourth moments $G$. Equivalently use all common-plus counts through degree four.
* Full uses the whole histogram of column patterns. This determines and is determined by all intersection counts by inclusion-exclusion.

For a fixed input, $M_s$ is the number of surviving normalized assignments on its first $s$ positions. Write $L$ for the longest two-anchor list. By the [elliptic curve bound](../decoder.md#a-uniform-bound-on-the-first-lists), $M_3\le 2L=\widetilde O(\sqrt q)$. The old [branching estimate](../batch.md#what-slow-growth-would-buy) multiplied worst extension sizes. The following bound adds collisions, and only collisions compatible with the **same observed data**.

## The same count measures swaps and branching

For a fixed history $h$ of length $s+1$, and each normalized $s$-prefix $P$ giving its initial history, let $n_P$ count the unused labels that extend it to $h$. Put
$$
 B_s(h)=\sum_P\binom{n_P}{2},\qquad B_s=\max_h B_s(h).
$$

**Identity.** $B_s(h)$ equals the number of ordered lists $A$ of $s$ distinct anchors outside $\{0,1\}$ such that $(A,0)$ and $(A,1)$ both give $h$.

Indeed normalize the unordered pair of different children to $\{0,1\}$. Its image of $P$ is $A$. Conversely normalize the first two entries of $A$ as an unordered pair to recover $P$ and the unordered pair of children. These maps are inverse because the multiplier must be square. No stabilizer factor is needed for ordered anchors.

Every such list gives a genuine ambiguity on $s+2$ rows by exchanging 0 and 1 while keeping $A$ fixed. Subsets containing both disputed positions are unchanged as sets. For the full test, within each anchor block the two rows have equal numbers of pluses. Hence the counts of $(+,-)$ and $(-,+)$ in that block coincide. No nonidentity affine map can fix both first positions. In particular a uniform identifying length $k$ makes $B_s=0$ for $k-2\le s\le q-2$ for the **same** test, by restriction to $k$ positions including the swap.

For the actual history at this step,
$$
 \sum_P n_P^2=M_{s+1}+2B_s(h),\qquad
 M_{s+1}\le M_s+B_s(h),\qquad
 M_{s+1}^2\le M_s\big(M_{s+1}+2B_s(h)\big).
$$
These follow by expansion, $n\le1+\binom n2$, and Cauchy–Schwarz. More precisely for any integer $t\ge1$, the two consecutive integers $n-t,n-t-1$ have nonnegative product, giving
$$
 M_{s+1}\le \left\lfloor B_s(h)/t+(t+1)M_s/2\right\rfloor .
$$
Thus a large $\rho$ alone is insufficient evidence for exponential branching. A single fiber of size $r$ contributes $\binom r2$ to one history. It also gives a swap, but possibly a different history from any other large fiber.

## A joint decoder criterion

Let $k\ge5$ be polylogarithmic. For tests through four or triples alone, the [packed extension algorithm](packed.md) lists every normalized labeling in
$$
                  \widetilde O\left(q+\sum_{s=3}^k M_s\right)
$$
exact-real operations for polynomially bounded widths. Read the $k$ rows, obtain the statistics by direct intersections, start with the two orientations and extend once per position. If full counts are needed only at the end, add $\widetilde O(q+2^kM_k)$ for the [exact batch comparison](../batch.md), with the stated polynomial cost restriction. A constructive sufficient bound through four is
$$
        D_k=2L+\sum_{s=3}^{k-1} B_s,\qquad
        \widetilde O(q+D_k)
$$
for the search, or $\widetilde O(q+2^k D_k)$ including the final full test. $D_k$ is for analysis. No preliminary enumeration of the template's collisions is necessary.

**Without packed shifts.** Maintain the admissible next-label list for every remaining position at each prefix. To fix position $i$ and update position $j$, try pairs in these lists. The cost in trials across all prefixes at level $s$ is at most
$$
   \sum_P n_P(i)n_P(j)
    \le \frac12\sum_P(n_P(i)^2+n_P(j)^2)
    \le M_s+3B_s .
$$
Each separate position uses a single common history across all prefixes. Reject repetitions and check the tests newly involving both positions. This preserves exactly the lists required at the next stage. At two anchors, $O(kL^2)$ trials suffice for all lists after fixing a third row. Use [normalized lookups](packed.md#testing-a-quartic) for triples and quartics. After preparing the two tables, this uses small integers and gives the same $\widetilde O(q+D_k)$ bound. It can also use **full** tests at every step by checking the proposed $(s+2)$-lists in [batches](../batch.md), giving $\widetilde O(q+2^k D_k)$ with $B_s$ now computed for full histories. For the last level simply emit the stored choices.

**Consequence for HS.** If every $k$-panel is identified by the chosen statistics, the unique ordered labels permit [deterministic completion](../completion.md), since a repeated full extension profile after $k-2$ correct anchors would give a full swap at $k$. A full swap preserves all weaker statistics too. The resulting circuit and the [shared-sign selector](../../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) give the HS bound for this family in $\widetilde O(md)$ including setup whenever the stated decoder work is $\widetilde O(q)$. Here $m\ge1$. The same conclusion holds for an individual panel if a single labeling survives and the original blocks distinguish unused rows, which completion checks. This extra test matters when identification is known only on the input. The proof uses no unproved AIRR hypothesis.

## Two simpler sufficient conditions

### Count only ties on four anchors

For tests through four let $W_s$ count **unordered** $s$-sets on which swapping 0 and 1 is invisible. Thus $W_3$ counts fully tied triples of anchors and $W_4$ tests all four three-subsets. For every $s\ge4$,
$$
              B_s\le s!W_s\le(24W_4)^{s/4}.
$$
The first inequality drops the history constraint. For the second, every four-position projection of the ordered $s$-tuples has at most $24W_4$ values. For a nonempty set of tuples, put the uniform distribution on it. By the entropy chain rule, the sum of the four-coordinate entropies is at least $\binom{s-1}3$ times the joint entropy. Each coordinate occurs this often and conditioning on only the preceding coordinates in the projection can only increase its conditional entropy. Bound each projected entropy by $\log(24W_4)$ and exponentiate. An empty set satisfies the inequality directly.

Start at $M_4\le2L^2$ and apply the packed bound, bypassing **all** third-anchor multiplicities. Thus for $k=O(\log\log q)$, full identification and
$$
            \max(1,24W_4)^{(k-1)/4}=\widetilde O(q)
$$
suffice. At eight rows the allowed $W_4$ grows as $q^{4/7}$ up to logarithms. There is no need for a constant list bound. If $W_5=0$, $W_4=\widetilde O(q)$ suffices for any polylogarithmic $k$ identified through four, or for full identification with $k=O(\log\log q)$. Even $W_5=0$ says nothing by itself about labelings that disagree on almost every position.

The [incidence estimate](arithmetic.md#two-pencils-of-lines) improves the starting exponent from 1 to $11/12$. For instance with $W_5=0$ and $W_4=\widetilde O(q^{11/12})$, a **full** identifying panel of up to $(\log_2 q)/12$ rows suffices. The exponent $15/16$ from the older incidence theorem gives $(\log_2 q)/16$ instead. In both statements we test full counts only at the end.

### Measure a second moment directly on the eight observed rows

Fix the orientation $(0,1)$. Let $a$ range over third labels with $I(a)=t$. For a specified extension vector $v$ let $d_a(v)$ be the number of possible fourth labels $z$ giving $v$. Use the three new triple counts and optionally $G(0,1,a,z)$. Put
$$
      K(t,v)=\sum_{a:I(a)=t}d_a(v)^2,\qquad K_2=\max_{t,v}K(t,v).
$$
This is exactly the width of the four-row history **in this orientation** plus twice its number of child collisions in this orientation. Thus $K_2\le L+3 B_3$ for the same tests. The reversed orientation only exchanges coordinates of $v$ and obeys the same maximum.

Split the six positions after the first two into two groups of three. For one such group with its own third label $a$, and next two extension vectors $v,w$, the number of five-position candidates is at most
$$
            \sum_a d_a(v)d_a(w)\le\sqrt{K(t,v)K(t,w)} .
$$
The ignored comparisons involving both new labels can only shrink this list. Each orientation therefore costs at most $K_2^2$ trials to combine its two groups. Filter repetitions and all remaining counts, testing full counts in a batch if necessary. Preparing the lists for all $a$ costs $\widetilde O(q+L^2)$ per group by trying the first two-anchor lists. Enumeration and final filtering cost $\widetilde O(q+K_2^2)$ altogether. For any fixed input the four actual $K$ values per orientation suffice. One can try every position order at constant overhead for eight rows.

In particular $K_2=\widetilde O(\sqrt q)$ suffices at eight, permitting individual $d_a$ up to $\widetilde O(q^{1/4})$. This criterion uses four-row measurements only. For tests through four it implies the same eight-row cost even if the ultimate disambiguation needs full patterns. The [measurements](arithmetic.md) and [swap census](ties.md) provide two ways to study the condition. Neither proves uniform growth.
