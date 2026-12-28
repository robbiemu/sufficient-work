# Two activation recipes with repeated inputs

This precheck for the [joint nearest comparison](../../plans/private-menus.md) needs only the exact input classes, their counts by batch, whether their two decoded vectors differ, and one weight-rank witness. It covers zero columns and a batch made entirely of repeated prompts. No product errors or budget enter the test.

## How many activation choices can be realized?

Delete zero columns of $B=[B_1\ B_2]$ and merge identical columns across **both** batches. Check that the remaining distinct columns $c_1,\ldots,c_r$ are linearly independent. This condition is appropriate when the inner width is much larger than the total input count. The condition fails on some exact linear relations other than repetitions. A nonzero rational minor of the columns restricted to even a small set of coordinates proves independence. Failure to find one is inconclusive.

Compute the two alternatives $v_{j0},v_{j1}$ once for each distinct column by the same deterministic, columnwise, zero-preserving rules in both batches. Collect those classes with $v_{j0}\ne v_{j1}$, called active here. Two different integer and scale descriptions of the same decoded vector count as equal. Let $N$ have two rows, giving the counts of each active class in the two batches. Omit the inactive columns of this count matrix. Each batch uses ordinary nearest distance between the two complete candidate **matrices**, with a tie favoring 0. A repeated column may not choose separately within a batch.

Assume the first rank condition of [the private-words theorem](private-words.md). Then for each possible pair of batch choices in the following table, **all** shared weight masks are realizable, and no omitted pair is realizable even with a different weight. A bit pair lists the choice of batch 1 followed by the choice of batch 2.

| Count rows | Possible choices |
| --- | --- |
| Both zero | 00 |
| First row alone nonzero | 00, 10 |
| Second row alone nonzero | 00, 01 |
| Both nonzero and proportional | 00, 11 |
| Independent | 00, 01, 10, 11 |

**Proof.** A single change of basis preserves every repetition and every zero. Temporarily drop the requirement of an invertible change and let $y_j$ be the freely chosen transformed column for class $j$. This is exactly the row-space constraint on the private inputs by independence. Each active class gives a scalar
$$
 z_j=\langle y_j-(v_{j0}+v_{j1})/2,v_{j1}-v_{j0}\rangle .
$$
It can assume any real value, independently by class. For each batch the strict bit is just $[(Nz)_t>0]$, by expanding the squared errors and summing over columns. An identically zero comparison always selects 0. On the other rows every pattern reached at a tie is reached strictly as well, by subtracting a sufficiently small common positive number from all $z_j$. Nonzero proportional count rows are positive multiples, giving exactly the diagonal choices. Two independent rows map onto the plane. This proves the table as a necessity. Removing constant choices, each admitted pattern has a strict preimage. The interpolation proof for [the joint transform](private-words.md) makes the private preimages compatible with an invertible gauge and any weight mask. This proves sufficiency.

For more batches the same map $z\mapsto Nz$ gives a feasibility test by one linear system per requested pattern after removing zero rows. All nonconstant masks are possible exactly when the remaining rows are independent. Indeed a dependence excludes at least one strict orthant by taking signs from its coefficients. This test is different from requiring every input column independent.

**Small example.** Use $c_1=e_1,c_2=e_2$ in width four, $A=I$, weight book $I,I+e_1e_4^\top$, and private column alternatives $c_j,2c_j$. The weight rank is one on perturbations annihilating the columns. Take the two batches to have counts $(2,1)$ and $(1,2)$. Choosing $z=(1,-1)$ gives bit pair 10. With counts $(1,2)$ and $(2,4)$ the same number of active classes only permits 00 and 11. A third distinct column $c_1+c_2$ would invalidate the independence precheck. Assigning arbitrary transformed columns to those three classes is then unsound.

## Optimizing both products and checking the result

For an admitted bit pair fix its two decoded batches. For every output group and each weight option its first cost is read from the table for the first bit, and its second cost from the table for the second bit. This uses exactly two two-product tables regardless of the number of groups. It is valid because the decoder shares only the selected weight, and the proof above provides the simultaneous gauge. Use the [additive covering argument](../solver.md) with both selected columns of costs. If the stored curve for 00 is already present, rescale its ticks exactly. Compute the other curves and merge the admitted lists in increasing second loss, keeping strict improvements in first loss. The last recorded point up to the budget is optimal since each feasible competitor belongs to one of the admitted lists and is covered there. Its bit pair and weight mask give a construction. Below the first point every choice is infeasible. If the rank condition is unknown, the union over all four choices gives only an optimistic bound. A calculation stop is distinct from either conclusion.

To find whether a mixed assignment is necessary **somewhere**, compare the first loss at each breakpoint against the minimum on the admitted uniform lists at the same second budget, using infinity for infeasibility. This test is complete because between consecutive breakpoints the optimum remains constant while the uniform answer can only improve. To detect ties among batch policies check every arm at each reported breakpoint, not just the first mask retained in the merge. A tied arm may use a different amount of the second budget.

The two batch rank and proportionality tests add at most $O(kb^2+kb)$ operations in a direct implementation with $b$ original columns. The dense part forms one new exact target and two W4A8 products for the /128 candidates in addition to retrieving the saved /127 table. The program groups rows immediately. Deterministic searches cover at most three new binary-choice tables and the merge, with the same potentially exponential dependence on the number of weight conflicts as before. The [general construction](private-words.md) gives an explicit algorithm for the inner basis once the choices are known. Solving for it on these large inputs is a separate expense from certifying existence. The masks suffice to reproduce the transmitted fields directly. No inference or calibration speed claim follows from the rank test.
