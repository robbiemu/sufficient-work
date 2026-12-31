# A single anchored quartic comparison can cost identification

For raw $A$ of dyadic order $d=4t$ with columns in four consecutive blocks, fix the public scalar
$$
       C(A)=\sum_{j=0}^{t-1} M(\{(0,j),(1,j),(2,0),(3,0)\}),
       \qquad
       M(S)=d^{-1}\sum_p\prod_{k\in S}A_{pk}.
$$

**Claim.** In deterministic scalar probes with free computation, deciding $C(A)>t-1$ costs at least as much in the worst case as identifying an arbitrary labelled order-$t$ sign Hadamard. Even distinguishing the two promises $C=t$ and $C\le t-2$ suffices. Conversely, identifying the order-$4t$ input suffices, so near-linear costs at dyadic orders are equivalent. All coefficients are one. This is one specified contraction of the [row correlations](parity.md), independent of the unknown table.

Use four independent-block slots as in the [basis argument](../hs-cube/access.md). For arbitrary raw $t$-tables $P,Q$ put $A_{(a,y),(b,j)}=W_4[a,b] A_b[y,j]$ for $A_0=P,A_1=Q,A_2=A_3=W_t$, using raw Walsh in the public slots. This is a sign Hadamard since summing in $j$ first gives $t$ times the inner row equality, then summing in $b$ uses outer orthogonality. The two anchor columns are public. The product of the four outer signs is always one, so
$$
        C(A)=\frac{1}{t}\sum_{y,j}P_{yj}Q_{yj}
             =t-\frac{2}{t}\operatorname{dist}_{\rm Ham}(P,Q).
$$
A nonzero difference changes at least $t$ positions. If row $i$ changes in $w$ places, its difference is orthogonal to every unchanged row. In the orthonormal basis of rows of $P/\sqrt t$, every coefficient has magnitude at most $2w/\sqrt t$, and the sum of squares is $4w$. Thus at least $t/w$ rows change. Take a changed row of minimum positive $w$. This proves the promise gap. Negating a single row attains it.

Run a comparison algorithm on the diagonal $P=Q$ simulating any private scalar query directly from one unknown $P$. If two distinct diagonal tables survived, mixing the first block of one with the second of the other would preserve every observation on that path, yet change the required decision. Hence the transcript identifies the entire labelled table. The argument also holds with bounded-integer products in both orientations. Retrieve the two private block answers from the one unknown table using at most two products, with the public Walsh postprocessing or preprocessing. Those answers would still agree under mixing.

For $t=4$ the diagonal gives four quartets of mean one. Negating the first row just in the second block makes each mean $1/2$, so $C$ falls from four to two. None of the individual comparisons requires inspecting a second private column pair.

This is a constraint on a **universal evaluator** of aggregate tests. It need not occur among the [seed comparisons](seed.md), which have their own trajectory argument. It also distinguishes finite-precision conventions. On the two promises an error below one on the sum is harmless, but on the average of the $t$ terms the proved gap is only $2/t$. The conclusion gives neither a charged-time decoder nor a negative resolution of [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
