# Two products can need more axes than their joint rank

**Supported.** This independent Codex review checks the [obstruction](../../axes/two-product-obstruction.md) at SHA-256 `3e6bb5d8565fa4886979b9463ccbbfc15304d93ef9d118de93cae5a826dd0ede` under the [conditional shared-axis model](../../../tc-overnight/shared/theory/nuclear-axes.md#model). At $B=N_2=495/256$ the first-loss optima satisfy
$$
D_{1,\mathrm{free}}^*\le10875/4096
<54383/20480\le D_{1,\mathrm{compressed}}^* .
$$
Both policies retain $m=k=15$ and $n_1=n_2=10$. Compression requires the rotated joint image to occupy fourteen coordinate axes. The gap is at least $1/2560$.

## Checking the sum over simplex edges

In the centered box of radius one, move two interior entries apart at fixed sum until one reaches an endpoint, choosing the direction that increases squared norm. Four endpoints force a zero fifth entry and squared norm four. Thus a centered unit row has largest magnitude $a\ge1/2$, and projection gives $a\le2/\sqrt5$. Reversing the row to make the selected entry positive preserves every absolute difference and orthogonality, including ties. The four incident differences sum to $5a$. The remaining entries have centered squared norm $1-5a^2/4$. On sorted four-vectors the difference sum is linear and the three centered step generators have squared cost-to-norm ratios $12,16,12$. This proves the stated row bound by the triangle inequality.

For each selected index, the signed normalized projection has inner product $1-x$ with its row. The sum of the first $j$ pairings is at most the nuclear norm of the projection columns since the test matrix has orthonormal columns. With distinct indices the Gram is $(5I-ss^\top)/4$ for the sign list $s$. Repetition, including opposite signs, gives rank at most $j-1$ and squared Frobenius norm $j$ for the column matrix. Cauchy–Schwarz then gives the smaller bound in the note.

The [exact replay](check.py) verifies all 210 signed distinct subsets through size four, the repeated-index bounds and the lower prefix sums $0,3/200,11/200,21/200$. It checks all four knots and the final endpoint by squaring with sign checks. Concavity of the row bound covers the chords. The interpolant is $447/100$ plus capped linear functions with caps $3/200,1/25,1/20$ and respective weights $374/15,22/5,6$. The sum at each cap is the minimum of the prefix sum plus the cap times the remaining count. Hence all three comparisons run in the claimed direction and the total is at least $401/20$.

## The second floor and private rotations

Stack $aI_{10}$ above $bD$ in $C_1$, with $a=1/2$ and $b=1/128$. The identity $DD^\top=5I-\mathbf1\mathbf1^\top$ gives rank four. The second product spans the top ten coordinates, so the joint rank is fourteen. The squared operator norms are $4101/16384$ and $25/64$. With identity transforms, one uniform threshold on 128 points suffices for every adjacent draw. The shared weight stays deterministic. The replay checks each product mean and sums the variances at the stated 1050 scalar bits. Real axes are free.

Integer outputs and conditional product means imply the entrywise lower bound. Equality at the second nuclear floor forces its oriented nonzeros to match unit entries of a dual contraction, at most one in each row and column. Thus its left Gram is diagonal. Its ten distinct positive eigenvalues force each original top axis separately onto a signed coordinate axis. After reordering and signing, the remaining orthogonal block sends $E$ onto four coordinates. The unused row must be parallel to $\mathbf1$, leaving an orthonormal basis $W$ of $E$. Changing the inner gauge preserves both oriented products.

Write $R=R_1^\top$ and $H=WD$. The manuscript's diffuse-column estimate includes equality at $1/\sqrt2$. Above this threshold the matched entries occupy distinct rows, and $1-M\le1-1/l\le l-1$ proves the stated distance bound. An independent check uses $H=(HR)R^\top$. Each column of $HR$ has length at most $\sqrt5$ and four entries. With $l_j=\|R_{:j}\|_1\ge1$, expanding into rank-one terms gives
$$
\|H\|_{1,e}\le\sum_j l_j\|(HR)_{:j}\|_1
\le\|HR\|_{1,e}+2\sqrt5(\|R\|_{1,e}-10).
$$
Since $a>2\sqrt5 b$, a signed permutation minimizes the cost for every fixed $W$. Subtracting $\|C_1\|_F^2=10245/4096$ proves the gap. Compressed policies exist at this budget. Extend $W$ orthogonally, keep the top axes and private rotations fixed at identity and use $G=L^\top$. This gives identity weights and in-range inputs. In a compressed mixture the second floor holds almost surely by nonnegative conditional excess. Two supplied modes cost one extra bit under the stated convention.

## Boundary and scope

Replace the upper block of $C_2$ by $I_{10}/2$. Its new floor $5/2$ fixes only the top subspace. The rows of $H$ are orthogonal with squared norm five. Complete the columns of $H^\top/\sqrt5$ to $Q\in O(10)$. Take both right factors $R_t^\top=Q$ and the common top block $Q^\top$, with the bottom block extending $W$. This gives a diagonal second target, first upper block $aI$, and first lower block $b\sqrt5[I_4\ 0]$ with a final zero row. The two block nuclear bounds give the same first entrywise minimum $10a+4\sqrt5 b$ with or without compression, attained using $G=L^\top$. The replay checks the row identities on an explicit centered basis.

The example rules out extending [rank-three compression](../../axes/compression.md) to every two-product rank. The smallest failing rank and exact unrestricted optimum remain open. The result covers one budget with per-mode product means and unclipped ternary scalar rounding. Averaged-only means, charged axes and the broader [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) require separate analysis.

Run from the repository root with Python 3.11 and its standard library. [Pinned inputs](inputs.sha256) · [Transcript](check.txt)

~~~sh
set -eo pipefail
q=artifacts/tc-followup/reviews/two-product
shasum -a 256 -c "$q/inputs.sha256"
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | cmp - "$q/check.txt"
~~~
