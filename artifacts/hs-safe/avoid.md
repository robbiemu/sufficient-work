# Why the block amplification can be avoided

Take the [free first block](free.md), with $d$ dyadic, $k=\lfloor d/(8L^5)\rfloor$, $L=\lceil\ln(128d^2)\rceil$ and $c=\sqrt{2\ln(4d)/d}$. It suffices that the raw signed subtotal at every row has absolute value at most $1/(32c)$ before the fixed anchor. Indeed adding that anchor costs at most $c$ in scaled units, leaving every argument in the flat interval of radius $1/16$. The real score is at most $d$, so the [rounded packet](first.md#pass-and-fail-criteria) passes. Row normalizations preserve the absolute subtotal.

The [padded amplification](align.md#one-mask) has $d/2$ public columns. For any publicly known placement, choose any $k$ of those outside the anchor. Independent signs keep the required subtotal simultaneously with positive probability by the sign tail and union bound, since $c^2 k=O(L^{-4})$. Exhaustive search on public data needs no private probes beyond any paid anchor.

Even removing the padding can fail. Suppose the layout is known,
$$
           M=(W_B\otimes I_t)\operatorname{diag}(A_b),\quad d=Bt,\qquad t^2\le k
$$
with arbitrary private sign Hadamards and outer raw Walsh. Absorb known inner row permutations in $A_b$. Known row and column signs and permutations can be undone. Omit the entire block containing the anchor. Take $\lfloor k/t\rfloor$ whole other blocks and, if needed, the remaining sites from one more block. These fit for large $d$. Assign the whole blocks cyclically to inner row indices $y$. Read the assigned row of each chosen whole block and copy it as the signs there, up to a free overall sign for that block. One physical row restricted to that block suffices. Orthogonality forces its inner image to be $t e_y$ up to that sign, on **all** surviving private tables.

For each outer output and inner row the subtotal from whole blocks is a sum with squared coefficients at most
$$
                t^2\lceil k/t^2\rceil\le 2k.
$$
Thus independent block signs achieve simultaneous absolute subtotals at most $1/(64c)$ with positive probability, by the same union bound. Choose such signs deterministically by exhaustive search on the public outer matrix and assignments. The partial block can use arbitrary signs since $t\le\sqrt k=o(1/c)$. The total number of reads beyond normalization is at most $k$.

This is a probe strategy on a promised visible layout. It shows why width counting alone on these families cannot force the returned action to fix a desired product. A general algorithm for an arbitrary supplied matrix need not know or have this layout. A reduction hiding the placement from that algorithm would need a separate argument.
