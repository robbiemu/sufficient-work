# What the Hadamard hypothesis buys

The [H1 criterion](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for a peak bound with all access and setup charged. Write the input as $A/\sqrt d$, with $A$ a sign table. A sign Hadamard satisfies $AA^\top=dI$. For Walsh comparisons take $d=2^k$ and let $C$ be Walsh with independent row and column signs and permutations.

| Input | What survives | Cost or boundary |
| --- | --- | --- |
| Any raw sign table | The [scan](../../../drafts/shared-signs-from-a-table-or-circuit-v3.pdf) selects one mask for all $m$ vectors. | $\widetilde O(d^2+md)$ exact-real operations including setup. This meets the H1 time target for every supplied Hadamard when $m\ge d$, also when $d/m$ is polylogarithmic. |
| Raw **sign Hadamard** within $ad$ cells of a hidden $C$ | The real rank of $A-C$ is bounded in terms of $a$ alone. At exactly $d$ cells its [sharp maximum](minimum.md) is $\min(d,8)$. | With supplied integer $1\le a\le d$, [reconstruction](../../../drafts/reconstructing-hadamards-near-walsh.pdf) costs $d\,\mathrm{poly}(a,k+1)$. Polylogarithmic $a$ gives near-linear signing even for $m=1$. The output is a circuit. When $d>16(2aD_0+800a+3)(k+1)$, $D_0=10^4(k+1)^2$, it also returns a center and edit list. The center need not be closest. Below or at the cutoff a dense circuit suffices. |
| $C$ supplied by its labels and signs, plus the exact list of $t$ flipped cells | Arbitrary flips are allowed for signing. Start with the signed, permuted Walsh circuit. At each listed $(i,j)$ add $-2C_{ij}x_j$ to output $i$. | Reading and building costs $O(d(k+1)+t)$ by tabulating the signs of the dot products separately on the two halves of each label. Each table has at most $2d$ entries. Two lookups and a product suffice per edit. The circuit selector then meets the target for $t=\widetilde O(d)$ even for $m=1$. Obtaining this representation from a raw table is a separate charge. |

Thus the correction to the rank headline leaves the general scan and the entire promised reconstruction family intact. The gap remains raw, arbitrary **Hadamards** with small banks. A peak guarantee alone does not give a product identity. Preserving all inner products via the same normalized transform on both sides also needs orthonormal columns.

## Two changes of size 16

Let $W_{ij}=(-1)^{i\cdot j}$ using four-bit indices. In each example set $\Delta=(W-A)/2$.

* Negate the diagonal. Then $\Delta$ is diagonal with entries $\pm1$ and rank 16. Rows 0 and 3 of $A$ have inner product $-4$. The same diagonal construction gives full difference rank at every Walsh order.
* Instead, for $0\le i<8$, negate the two entries with $j\bmod 8=p_i$ where $p=(0,1,3,6,7,4,5,2)$. Now $AA^\top=16I$ and $\Delta\Delta^\top$ has eight twos and eight zeros on the diagonal and vanishes elsewhere. The difference has rank eight.

The first example refutes the unqualified headline. The second attains the bound under its actual hypothesis. See the [rank review](../../../records/5c847934-a782-48f6-a3b8-4fb37d9c283c.md) and [reconstruction review](../../../records/729f9523-dc36-41cd-b306-90d030664029.md).

## Why a raw list of signs is different

Even with $W$ known, a raw sign table allowing arbitrary changes in one unknown row can force quadratic probes **for the mask alone**. This holds even though the difference has rank at most one.

Take $m=1$, $x=\mathbf1$ and $b=\sqrt{2d\ln(4d)}$. The required unnormalized row sums have magnitude at most $b$. Run a correct deterministic entry-probe selector on $W$ and call its output $s$. In each row orient the products $W_{ij}s_j$ by a common sign so their sum is $u\ge0$. There are $(d-u)/2$ negative products and $u\le b$. If more than $\lfloor(b-u)/2\rfloor$ negatives are unread, flipping just $\lfloor(b-u)/2\rfloor+1$ of them leaves the entire transcript unchanged and makes this sum exceed $b$. This forces at least $\lceil(d-b)/2\rceil$ distinct probes per row, even for the promise of **at most** $\lfloor b/2\rfloor+1$ flips in at most one row.

Allow arbitrary flips within one row. The exact number of probes needed **on the Walsh transcript** is then $2\ell$ per row for $\ell=\max(0,\lceil(d-b)/2\rceil)$. If $p$ positive and $n$ negative products were read, completing the rest with either common sign gives worst magnitude
$$
d-p-n+|p-n|=d-2\min(p,n).
$$
So at least $\ell$ of each sign must have been read. Conversely, compute a valid mask for the known $W$. Each row has at least $\ell$ products of each sign. Check $\ell$ of each against the supplied table, switching to a full scan and a new mask on the first disagreement. With no disagreement the same formula certifies the original mask. This counts probes on $W$, with computation unrestricted.

Both lower bounds are asymptotically quadratic over the table. These possible completions need not be Hadamard, so neither argument is a lower bound for H1.

For example, at order 16 the mask $s_j=(-1)^{j_0j_1+j_2j_3}$ has every Walsh peak of magnitude 4. If only columns 0 through 3 of row 0 were read, completing its other entries with $s_j$ takes five flips and gives 14, above $b\approx11.54$.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/scope_check.py` for both Gram matrices, the one-row witness and the scale calculation for the scan. The remaining question is how to use orthogonality for arbitrary small banks without learning the entire matrix.
