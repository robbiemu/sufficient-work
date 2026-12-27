# Equality in the commutator bound

**Supported under both tests.** This internal Codex audit checks the [contact theorem](../../axes/commutator/README.md) at `3cfee5fa847f` and its bundle at `f4841204c830`. The [input digests](inputs.sha256) pin the full revisions. The sentence about one invertible Gram after (3) still needs test 2. The supplied replay matched.

## Proof checks

In the [stated model](../../../tc-overnight/shared/theory/nuclear-axes.md#model), integer products with the correct conditional means give $E_i\ge f_i=\|M_i\|_{1,e}-\|M_i\|_*$. Both weights are positive since $K\ne0$. Equality forces every deficit in (4) to vanish. A dual contraction attaining the sum of column lengths has the normalized nonzero columns in those slots. Their Gram is bounded by the identity with unit diagonal, so they are orthogonal.

For a unit column of absolute sum $L$, the [column bounds](../../axes/stability.md#a-sharp-cost-certificate) $L^2-1,L^2/2,2$ give strictness on $(1,\sqrt2),(\sqrt2,2],(2,\infty)$ respectively. The middle bound follows from $1=\sum x_j^2/(\lambda+x_j^2)\le L/(2\sqrt\lambda)$ for the sole positive eigenvalue of the off-diagonal outer product. At $\sqrt2$ equality of nuclear and entrywise norms forces at most one nonzero per off-diagonal row by duality. Thus a tilted column has two equal magnitudes and length $s_i$. Two such supports meeting once contradict orthogonality. Coincident supports cancel off-diagonal terms and lose equality. Each tilt therefore contributes $s_i\beta$ and forces a zero eigenvalue.

Expanding the commutator in **both orders** forces the other Gram's diagonal entries on each tilt to differ by its full width. Extreme Rayleigh quotients force coordinate eigenvectors there. The tilted planes are disjoint across tasks and each gives one skew pair of magnitude $\Delta_1\Delta_2/2$. This proves necessity. Since $\beta\|K\|_*\ge(2-\sqrt2)\|K\|_F$ is strict for two or more nonzero pairs, Frobenius contact additionally requires $p=1$.

Conversely $S=\operatorname{im}K=(\ker K)^\perp$. Under test 2 the normalized commutator doubles length on $S$. Equality through both products of contractions gives the four square identities and anticommutation in the note. The formulas for $[P,Q]Pz$ and $[P,Q]Qz$ then prove invariance of $S$ under both maps. Pairing a positive $P$ basis with its $Q$ images gives the $p$ planes. The complement commutes, with arbitrary intervening eigenvalues.

Only a singular Gram can take a tilt. Within a task distinct blocks use orthogonal private directions, totaling $\operatorname{rank}C_i\le n_i$. The planes lie in $\operatorname{im}A$ since $S$ does. Complete through that image and lift its basis through $A$, then scale a kernel basis enough for **both** inputs. The partial identity and $s_i\le1$ permit adjacent rounding at the original width with one shared weight.

For a fixed pair the image of $(f_1,f_2)$ on the outer orthogonal groups is compact. Its convex hull is compact too. Approaching equality forces both nonnegative differences $E_i-f_i$ to vanish in mean. The equality face of the hull is the hull of the tight image points. This proves the limit statements without compact gauges. With $l_1=l_2=0$ and test 2, dividing (1) by $\Delta_1\Delta_2$ gives $E_1/s_1+E_2/s_2\ge p\beta$. Mixing endpoints attains (3). Between knots, approaching that price would require a deterministic limiting contact with $E_2=b$, excluded by (2).

## Examples and boundaries

* In the six-row example the widths start at $9/16,4/9$. Filling the second then first missing lines gives successive commutator magnitudes $1/8,3/32,1/12$ and three, one, zero deterministic contacts. The scalar fields cost 168, 192, 216 bits. In the first case mixing the $E_2=0$ and $E_1=0$ endpoints with weights $3/4,1/4$ gives $(9\beta/8,\beta/3)$. A slope $t$ changes the affected ratio to $2|t|/(1+t^2)$, so testing only the largest singular value misses both perturbations.
* Under test 2, $l_1=0<l_2$ forces all $p$ tilts onto task one. Without test 2 take $A=I_2$, $B_1=(3/5,4/5)^\top$, $B_2=\operatorname{diag}(1,1/2)$. The commutator magnitude is $9/25<3/8$. Identity axes give $E_2=0$ and $E_1=2/5<\beta$.
* Full widths matter. Use $H_1=\operatorname{diag}(1,0)$ and $H_2=\left(\begin{smallmatrix}5/8&3/8\\3/8&5/8\end{smallmatrix}\right)$. Appending a common zero row and column preserves magnitude $3/8$ but raises the test threshold from $3/8$ to $1/2$.
* [Averaging product means](../../axes/averaged.md#two-exact-consequences) changes the conclusion. For two lines of length $1/4$ at $45^\circ$, choose an active line uniformly and align it. With $A=I_2$ and $G=L^\top/2$ the centers are $I_2/2$ and $2T_i$. Round the weight to identity or zero with equal probabilities. On identity round the active input from $4T_i$ and set the other to zero. On zero reverse these roles. Scalar means hold and both restored products attain their floors on average, violating (1) under this weaker contract.

The [independent check](check.py) uses $C=4K$, $f=\|C\|_F^2$, $q=\|CC^\top\|_F^2$ and the paired singular values to obtain $\|C\|_*^2=2f+\sqrt{8(f^2-2q)}$ in four dimensions. Of 1,680 ordered noncommuting frame pairs, 912 pass both tests. In the displayed axes 384 attain the trace bound and 192 the Frobenius bound. A separate rectangular lift with $(m,k,n_1,n_2)=(4,3,1,2)$ and rank-two $A$ gives active columns $(1/2,1/2)^\top,(3/5,0)^\top$ plus a zero column. All 32 draws together restore the means and give losses $(1/2,6/25)$, hence excesses $(\beta/\sqrt2,0)$ at 42 bits. [Output](check.txt)

The $O(m^3)$ numerical work concerns the output matrices. Forming products and Grams adds $O((mk+m^2)(n_1+n_2))$ dense work. Exact certificates, transforms, sampling and decoding have separate costs. The fixed fields cost $2k(m+n_1+n_2)$ bits plus one bit for two supplied modes. This addresses [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) for unclipped ternary reuse with free real axes. General deterministic interiors, charged transforms, clipping, vector and nested-lattice codes remain open here. How does a small spectral deficit control the price gap near a knot?

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/commutator
q=artifacts/tc-followup/reviews/commutator
shasum -a 256 -c "$q/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
python3.11 -B "$q/check.py" | diff -u "$q/check.txt" -
~~~
