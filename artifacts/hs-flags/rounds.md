# One hidden switch needs adaptive reads and can be found

In the [external assessment](../../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md), ChatGPT 6.3 Pro adapted the [hidden child](../kh-sprint-2026-12-19/h1/hidden.md) to exact regularity. We give the argument and a matching **charged** round upper bound on the specified layouts. The public reference prescribes the sums. It need not be the actual table on the equality branch.

## The lower bound

Write $R_4=\mathbf1\mathbf1^\top-2I_4$, $R_{4^a}=R_4^{\otimes a}$ including $R_1=(1)$. All sums are the positive square root of the order. Given a raw order-$n$ sign Hadamard with $n$ a power of four, decide whether its row sums agree with those of $R_n$. A negative instance can be promised to arise by flipping a single rank-one rectangle of area $n$ in some regular table, changing its sums. This is minimum nonzero change area by [the difference identity](../hs-structure/masks.md#from-short-descriptions-to-paths).

Let $L\ge1$ be a power of four, $Q=nL$. An $r$-round deterministic solver needs more than $Q$ scalar probes if
$$
                   (16L)^{2^r-1}\le n .
$$
All addresses within a round are fixed before its replies. Computation between rounds can be unlimited. At the current order $N$, define $P=4Q/N$, $h=N/(4P)$. Give the columns the public layout $(c,j,e)$ of widths $P,h,4$. Use arbitrary row order on
$$
 A[(w,a,b),(c,j,e)]=R_4[w,e] R_P[b,c] B_{cw}[a,j].
$$
The row indices have widths $4,h,P$. Orthogonality follows by summing over $e$, then $j$, then $c$. With regular children $B_{cw}$, every row sum is $2\sqrt{hP}=\sqrt N$.

Among addresses of this round that still depend on the private table, some $c_*$ occurs at most $Q/P=N/4$ times. Place the $N/4$ rows with $w=3$ away from them. Fill all children with $R_h$ except $B_{c_*,3}$, which remains entirely unqueried. This fixes the batch. Any later read reaching this child is one entry times a known sign. Orders obey
$$
 N_0=n,\qquad N_{i+1}=N_i^2/(16Q),\qquad N_i=n/(16L)^{2^i-1}.
$$
All required parameters are powers of four through the final child by the hypothesis. There take $R_{N_r}$ or negate one row. On lifting a changed rectangle, the row count grows by $P$, the column count by four and the signs still factor. Every affected row-sum difference is multiplied by $2R_P[b,c_*]$. Thus the two completions disagree on the answer.

At constant $r$ this costs $\Omega_r(n^{1+1/(2^r-1)})$ by taking the largest admissible $L$. Near-linear cost requires $r\ge\log_2(\log n/\log\log n)-O(1)$. At radius $1/4$ the [integer tests](../hs-actions/code.md) centered at the public reference force exact agreement at each coded integer. More than one quarter disagree when the sums differ, by [distance after removing a common power of two](../hs-actions/one.md#making-a-nonzero-difference-visible). Arbitrary errors in at most one eighth of the answers leave the two answers disjoint. This counts adaptive rounds **inside** a batch of coded answers.

## Charged upper bound with the public column layout

Use the displayed dimensions at each of $r$ levels. In the lower-bound construction only $w=3$ can continue at a node. Allow **every** $c$ to continue for this $w$, and let all other children be arbitrary signed row permutations of $R_h$. At depth $r$ also allow arbitrary signed row permutations of the specified regular tensor. Permit independent row signs and permutations at every node. The physical rows, signs, exceptional path and any switch location are hidden.

A deterministic algorithm recovers a product circuit in $r+1$ batches with $O(n(1+\log n))$ probes and charged operations, using ordinary word indices. We can allow **all** $w$ to continue at an extra factor $1+r$ in work and probes. This uses the [binary tree fingerprints](../kh-sprint-2026-12-19/h1/tree.md#fingerprints-on-a-fixed-chain) but can skip a growing number of binary levels in a single batch here. The [general tree result](../kh-sprint-2026-12-19/h1/tree_sparse.md) uses uncharged computation for its doubly logarithmic batch count.

On binary column labels, every ratio of two rows of $R_P$ is a signed Walsh character. In $R_4$ it is either constant or negative at exactly two positions, an affine line over the two-bit field. The tensor statement follows. Distinct rows give distinct characters modulo sign by orthogonality. A first column and all binary unit columns therefore recover any signed row of the terminal table, and its entire product circuit uses Walsh with signed permutations.

Here is a single batch on a nonterminal node. All positions refer to its own local columns. Read, on **every** physical row,

* $(0,0,e)$ for the four $e$,
* $(0,j,0)$ for $j=0$ and the binary unit indices,
* $(c,0,0)$ for $c=0$ and the binary unit indices.

Ratios in the first list give $w$. Within that group the second list modulo its first sign gives $a$ up to relabelling. Indeed by induction the anchor and the unit columns of $B_{0w}$ distinguish its projective rows. For each recovered group choose a representative $i_0$. For any member $i$ of that group, the ratio at any column to $i_0$ is independent of $j,e$ and equals
$$
          m_i(c)=\sigma_i\sigma_{i_0}R_P[b_i,c]R_P[b_{i_0},c].
$$
It is a signed Walsh character recovered by the last list. The frequencies run through the whole group of $P$ characters. In particular two different $b$ within the group have different projective fingerprints. This completes the induction since every read except the optional $e=3$ is an anchor or binary unit column. Group indices can be assigned by binary tries.

For each $c,w$ pass the representatives in that group order with child access
$$
      B'_{cw}[a',j]=R_4[w,0] A[i_0(w,a'),(c,j,0)].
$$
These children are signed row permutations of the original children. No sign of an unknown $b$ needs to be guessed. Each representative inherits a root row, one sign and a public column offset and stride, so a later scalar read still takes one original probe. The reconstruction formula is
$$
 A[i,(c,j,e)]=R_4[w,e] m_i(c) B'_{cw}[a',j].
$$
Products apply $R_4$ along $e$, the recovered children along $j$, then the signed and reordered Walsh stages along $c$. Reverse the three stages and transpose them for the opposite product. Each node of width $N$ costs $O(N(1+\log N))$ outside the children, including making the child maps. Across one continuing level the total width falls by four in the stated layout. The immediate terminal children consume the other three quarters. If every $w$ may continue, total width per level is at most $n$. Terminal batches can coincide with the next continuing batch.

The public order matters. An arbitrary input column permutation can change every requested ratio. Applying this algorithm to an unknown layout without learning the layout first would not be justified.

## Actually locating the switch

This last step applies to **arbitrary** regular centers $A$. Suppose the observed $B$ is obtained by flipping a rank-one rectangle $I\times J$ of area $n$, with $|I|=a$, $|J|=b$ and $A|_{I\times J}=u v^\top$ for signs extended by zero outside those sets. On $I$, $Av=b u$. These coordinates already use the entire squared norm $nb=ab^2$. Likewise $A^\top u=a v$ everywhere. Regularity of the rows implies regularity of the columns by orthogonality. Writing $U=\sum u_i$, $V=\sum v_j$ gives
$$
     bU=\sqrt n\,V,\qquad
     B\mathbf1-\sqrt n\,\mathbf1=-2V u,\qquad
     B^\top\mathbf1-\sqrt n\,\mathbf1=-2U v .
$$
A nonzero defect thus determines both sets as the two supports. It also determines the original table by flipping the recovered rectangle. This is unique under the promise. A balanced restriction can instead preserve both sums, in which case the location is not identifiable by this rule. Two products by the recovered circuit give the required supports in the claimed cost. Merely deciding equality does not directly give those products.

For example, negate one row in an order-four terminal child. At the next level with $P=4$ the support becomes $4\times16$ at order 64. The absolute defects are 8 on the affected rows and 4 on the affected columns. At order four, flipping the two columns where two rows **disagree** on those two rows just exchanges them. Both defects vanish.

This matches the order of the round bound at near-linear cost for the specified family. The proof provides no inexpensive way to acquire the necessary two products for arbitrary hidden regular centers and no unrestricted-round lower bound beyond near-linear cost.

Run `python3 -B artifacts/hs-flags/rounds_check.py`. At order 4096 with $L=1,r=2$ one budgeted strategy sees identical replies in two batches of 2048. Starting afresh, the decoder uses 57,344, 37,888 and 1,024 reads per input. One answer differs in its third batch. The two products locate the $256$ by $16$ switch. This contrast illustrates the algorithm. The lower bound separately quantifies over every budgeted strategy. The script also tests signed layouts at 64 and a sums-preserving switch at four.
