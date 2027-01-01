## A sharp price for approximate reports

Use the [missing-label transcript](report.md#a-label-can-be-missing-anywhere) at the HS threshold with $m=n/4$ and
$$
                r=\left\lfloor (T-2\sqrt n)/2\right\rfloor .
$$
For all sufficiently large orders in that construction, the following two statements hold.

1. With **zero additional reads** one can give a sharp signing and estimate its raw product with maximum error at most $2r$. Use the given word and report $Af$, dropping the $r$ unknown changes.
2. Any deterministic rule that always gives a sharp signing and reports its product to maximum error **strictly below** $2r$ needs at least $n/4-O(T)$ additional scalar reads in the worst case. The word can depend on every observation. Even one full column label per additional read does not change the lower bound. In particular, for any fixed $\epsilon>0$ the same lower bound holds for maximum error at most $(1-\epsilon)T$ at sufficiently large orders.

Thus the exact minimum worst-case report radius stays at $2r$ for a linear range of remaining probe budgets. Even with this much uncertainty the word itself is already safe. Errors here are in raw units for a sign input, so divide by $\sqrt n$ for the raw transform on a flat **unit** input. The statement concerns a promise and the cost **after** the specified observations. It does not require a selector to provide an estimate for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

### Two completions suffice at the last step

Run the adversary of [the exact statement](report.md#even-changing-the-output-word-costs-extra) for $q<m-4T$ new reads. The positions called untouched below are those with no **new** read. Untouched sites of $J$ can take any remaining $00$ and $11$ labels plus any $r$ of the remaining $10$ labels. The other remaining $10$ labels fill untouched $L$. Recall that $L,H,J$ have sizes $m-r,m,2m+r$.

For any word meeting the constant-row constraint each sign occurs at least $2m-T/2$ times. We will find two compatible label assignments on which **one** row differs by $4r$.

* If both signs occur at least $r$ times on untouched $J$, pair $r$ sites of each sign there. Use $r$ labels of type $00$ and $r$ of type $11$. There are at least $m-q$ left of each type. The raw row $(-1)^t$ takes opposite signs on these two types. First put all $00$ on the positive sites and $11$ on the negative ones. Then interchange within the pairs.
* Otherwise take the majority sign on untouched $J$. At least $2m-T/2-(m+q)-r\ge r$ untouched sites of $L$ have the opposite sign, since at most $m+q$ positions are outside untouched $J,L$ together. Pair $r$ of them with majority sites of untouched $J$. There are at least $m-q$ unused $10$ labels. Make $2r$ disjoint pairs of them, possible since $4r\le m-q$. Some row separates at least $r$ of these pairs, by column orthogonality and averaging over the row. Use $r$ separated pairs, placing the label with row entry $+1$ at the positive position each time. Interchange them all. Each assignment uses exactly $r$ labels of type $10$ on $J$.

Complete all unassigned slots with identical choices in the two assignments, respecting type counts. The resulting two products at the specified row differ by $4r$, so one coordinate of any common report has error at least $2r$ on at least one assignment. This proves the lower bound.

### What the radius means

At order 64 the no-read word at $r=5$ has error at most 10 around the stated center. To see the radius attained for that word, choose a nonconstant first-group row with $d=0$. Among the sixteen $10$ labels eight have each sign in this row. Taking five of one sign or five of the other moves the product by $+10$ or $-10$ respectively. This small illustration does not use the asymptotic lower bound on $q$.
