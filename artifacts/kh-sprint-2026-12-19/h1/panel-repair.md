# Repairing the last 15 conflicts, then separating the completion

Take the [order-256 example](panels.md#finite-checks) with the specified mask, the probe $y=x\mathbin{\mathrm{XOR}}16(x\bmod4)$ on each row and the given two panels. The last 34 committed rows include the violating row 128. The second enlargement gave a genuine sign Hadamard but still disagreed on 15 of the 256 probes.

**All 256 answers can be honored at once for this mask and this transcript.** Reassign only the 15 bad rows. In each of the following cycles the new row at an index is the old row at the following index, wrapping at the end.
$$
 (174,177,175),\ (162,178),\ (163,170),\ (166,182),
 (167,171),\ (176,185),\ (183,187).
$$
A permutation preserves orthogonality. All probe signs now match Walsh. For example, at row 174 the probed column is 142. Its old value $-1$ becomes $+1$ via row 177. Row 128 remains unchanged, with score 64 above $\sqrt{512\ln(1024)}$, whereas Walsh has peak 16. Every initially wrong row has to move under a permutation, so eight swaps are necessary and these cycles attain eight. Even trying disjoint swaps on those rows alone meets a conflict. Rows 162 and 177 each have only row 178 as a mutually compatible partner.

## What extra observations would do

Here is an exact test for a different order of play. Let $A$ be a known sign Hadamard of order $d$, let the original probes agree with $A$, and let $C$ be the proposed complete sign rows on positions $E$, consistent with these probes. Put
$$
 D=C^\top C-A_E^\top A_E .
$$
If $D=0$, fill all remaining rows with $A$. The full column Gram matrix is $dI$, as required. If dephasing is required, assume the prescribed rows already respect both anchors. If $D\ne0$, choose a nonzero entry $D_{ij}$, necessarily off the diagonal. Revealing **two more columns** on the remaining rows with the replies from $A$ excludes every completion of $C$. The inner product of those columns would have to be both $D_{ij}$ and zero. This test assumes permission to ask for new signs after seeing $C$.

There is no need to scan a square matrix to find this pair with a small panel. For $p=|E|$, form the $d$ vectors consisting of the two proposed and reference column restrictions stacked in dimension $2p$. The form with diagonal blocks $I,-I$ evaluates to $D_{ij}$ on the corresponding vectors. A basis drawn from those vectors by elimination and all its pairings cost $O(dp^2)$ arithmetic for $p\ge1$. If all these pairings vanish then so do all of $D$. This charges the reference panel and assumes its entries are available at unit cost. The new queries cost at most $2(d-p)$.

For the example take columns 0 and 32. Column zero is fixed positive by dephasing. The proposed sum on the 34 rows at column 32 is zero, versus 32 in Walsh. The remaining rows have 127 Walsh negatives and 95 positives. To reach sum zero at least 16 negatives must turn positive. Row 32 is already probed at 32. Query 111 more of these negatives and accept the Walsh replies. Only 15 negatives can still change, so this fixed panel now has no completion. This last test assumes a positive column zero. Without that promise one can pay to read it as well. The repaired table itself agrees on 110 additional negatives, so 111 is sharp for a guarantee independent of which negatives are queried.

Run `python3 -B panel_repair_check.py` in this directory. The matching is confined to the specified example. The general adaptive panel proof still does not enforce probes on every remaining row. Conversely the two-column test sees proposed rows before choosing probes. In [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) the selector has to choose one mask against **all** completions without being handed such a panel. Neither conclusion settles that problem.
