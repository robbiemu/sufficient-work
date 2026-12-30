# Measuring a kernel can force identification

The [diagonal method](section.md) asks for all the leverage scores, the diagonal of the projector onto the kernel of a square half-submatrix $C$. How cheaply can this work in **deterministic scalar probes**? Even one bit about these scores can force exact identification across dyadic orders. We give two versions. One has only two positive singular values and well spread leverage on **both** sides. The other tolerates **constant additive error** with an inverse-polynomial gap. Both have a public long vector.

In these statements cheap means $\widetilde O(n)$ depth including setup for $C$ of side $n$ in a supplied normalized sign Hadamard of order $2n$. Computation between reads is free. Exact identification means the entire labelled table is fixed by the transcript. With identification, the diagonal can of course be computed in this model. The reductions below concern the converse. They do not rule out cheap identification.

## Two singular values and a public vector

For $t\ge2$ dyadic, $d=2t$, let the raw $A$ have alternating pairs of columns from two private raw order-$t$ sign Hadamards $P,Q$,
$$
         A_{i,(j,\cdot)}=(P_{ij},Q_{ij}),\qquad
         A_{i+t,(j,\cdot)}=(P_{ij},-Q_{ij}),\quad i,j<t .
$$
Put $H=A/\sqrt d$, $V$ normalized Walsh of order $d$, and let $J$ be the $t$ Walsh modes constant within each consecutive pair. Use the [graph construction](../hs-cube/raw.md#reading-the-image-from-the-second-input-block) with
$$
 F=2^{-1/2}\begin{pmatrix} V&H^\top\\V&-H^\top\end{pmatrix},
 \quad D=\operatorname{diag}(I,-I),\qquad
 \mathcal H=2^{-1/2}\begin{pmatrix}DF&F\\DF&-F\end{pmatrix}.
$$
Select the bottom half of the outputs, and in the first input half select $I$ corresponding to $J$ in the first $d$ coordinates. In the second half select $I^c$. Order the resulting $2d$ inputs as $J,J^c,[d]$. Call this square submatrix $C_1$.

Since $F^\top D F$ maps the first $d$ coordinates to the second by $HV$, the kernel is
$$
    (z,0,HV_J z),\qquad z\in\mathbb R^t ,
$$
with squared norm $2\|z\|^2$. In $2C_1^\top C_1$ each diagonal block for $I,I^c$ is the identity and the cross block or its transpose is a negative isometry from $I$ into $I^c$. Thus the positive singular values of $C_1$ are $1,1/\sqrt2$. The left kernel is spanned by $F_{:,I}$, so the left leverage is constantly $1/4$. The right leverages in the three groups are $1/2,0$ and
$$
              \frac12\|(HV_J)_{i,:}\|^2
                  =\frac{1}{4d}\sum_{j<t}(A_{i,2j}+A_{i,2j+1})^2 .   \tag{1}
$$
In the last group the first $t$ values equal $1/2-\operatorname{Ham}(P_i,Q_i)/d$. This is the length-two case of the [block energy](section.md#a-direct-application-to-raw-tables). In general, modes constant on blocks of length $h$ give the sum of squares of those block sums divided by $2dh$.

Here is a version avoiding exceptional leverage. Take $C_2$ from a second public copy with $P$ raw Walsh and $Q$ obtained from that Walsh by multiplying column $j$ by $(-1)^j$. Swap its first two selected groups in the input order. Its last group has leverage $1/4$ throughout. In fact its map $HV_J$ has two blocks $(I+T)/2,(I-T)/2$, where $T$ flips the low bit. Apply the corresponding permutations within the full tables, bringing the selected halves to common positions. Multiply their block diagonal sum on the right by normalized two-point Walsh tensored with identity. Each output sees a single table, so this is a normalized sign Hadamard and each cell needs at most one private read. The new $C$ has side $n=4d$, with $C_1,C_2$ side by side in orthogonal input coordinates.

* The dimension of the kernel is $n/4$, the left leverage is $1/4$ and the right leverage is in $[1/8,3/8]$ by averaging corresponding positions. The two positive singular values are unchanged.
* Use zero in the private branch and $z=\sqrt2\,\mathbf1$ in the public branch. Undoing the two-point input change gives a known exact vector in the unit box of squared length $4t=n/2$.
* At the indicated $t$ positions the new leverage is $3/8-\operatorname{Ham}(P_i,Q_i)/(2d)$. Even the bit asking if **all** equal $3/8$ tests equality.

Run the bit algorithm with both inputs the same unknown table. Any other table agreeing with all observed signs could replace just the second copy without changing that path. Hence this run identifies the original at cost at most the bit depth. This uses the **independent** $P,Q$ promise, also when they differ.

Even estimates with error $O(n^{-\epsilon})$ for any fixed $\epsilon>0$ suffice for cheap identification if their depth is cheap. On the diagonal path any two surviving tables have row distances $O(t^{1-\epsilon})$ by comparing their mixture to a diagonal input with the same answers. One surviving table as a list of rows gives the [aggregate approximation criterion](../hs-transcripts/learning-boundary.md#when-a-robust-certificate-costs-as-much-as-identifying-the-table) with any smaller positive exponent below $1/2$. Apply its direct sum. Only the leverage of the specified positions is used.

## Constant error on a set of coordinates

Allow all the [dense promises](dense.md#a-sufficient-problem), including an inverse-polynomial lower bound on the positive singular values. Here the kernel dimension is $\widetilde\Theta(n)$, its full space works as the witness, and the supplied $s$ can equal that dimension. We only ask for the mean right leverage on a specified set to **absolute error $10^{-4}$**. No answer is requested elsewhere. Even distinguishing two ranges separated by a fixed gap will suffice.

We first arrange for many independent changes to have many directions. For sufficiently large dyadic $t$, fix $B=t^3$, $M=Bt$, and raw Walsh $W$ of order $t$. All diagonal matrices below are public, with positive integer entries at most $t^{20}$. We can choose $G,D_1,\ldots,D_B$ such that for **any** set of at least $B/2$ indices and any nonzero ternary words $u_b\in\{0,1,-1\}^t$ on these indices, the matrix
$$
      \sum_b r_b r_b^\top,\qquad r_b=D_b W G u_b                   \tag{2}
$$
has at least $t/8$ eigenvalues at least one.

First choose $G$ with independent uniform entries. For a given word of support $s_0$ and a specified set of $t/2$ Walsh rows, the restriction of these rows to the support has rank at least $s_0/2$. Its squared Frobenius norm is $ts_0/2$ and its squared operator norm at most $t$. To avoid a union bound over arbitrary row sets, note that if at least $t/2$ outputs vanish there are $\lceil s_0/2\rceil$ independent vanishing rows on this support. Guess just these rows. The probability for the resulting equations is at most $(t^{20})^{-\lceil s_0/2\rceil}$ by solving for pivots. Summing over at most $(2t)^{s_0} t^{\lceil s_0/2\rceil}$ choices for each $s_0$ gives probability $o(1)$ of any failure. Fix a good $G$.

Now every $WG u$ has more than $t/2$ nonzeros, all of magnitude at least one. Choose the $D_b$ independently in the same manner. For a fixed real matrix $P_0$ of rank at most $t/8$, the probability that **some** such $r_b$ is within distance two of its range is at most $\exp(-\Omega(t\ln t))$. Indeed for fixed $u$ consider the columns of an orthonormal basis of the range, arranged as a tall matrix. Choose a maximal absolute determinant square row minor of full size. Each other row is a combination of these pivot rows with coefficients bounded by one, by Cramer's rule. If distance is at most two, then after exposing coordinates at the pivots each other coordinate is constrained to an interval of length at most $4(1+t/8)$. At least $3t/8$ independent diagonal choices with nonzero integer multipliers remain. The bound follows even after multiplying by $3^t$. Rank zero needs no pivots.

To make this simultaneous, round the entries of each orthonormal basis matrix to mesh $t^{-50}$. There are $\exp(O(t^2\ln t))$ rounded matrices of widths up to $t/8$. A vector $r_b$ within one of the original space is within two of the rounded space, since $\|r_b\|\le t^{42}$ and the operator error is at most $t^{-49}$. The probability some rounded space works at $B/3$ or more indices is at most
$$
  \exp(O(t^2\ln t))\,2^B\exp(-\Omega(Bt\ln t))=o(1).
$$
Fix good choices. If (2) had fewer than $t/8$ eigenvalues at least one, the sum of squared distances to their span would be at most $t$. At least $B/2-t>B/3$ indices would be within one, a contradiction. These public choices require no private reads. They may be found by finite search, for instance testing (2) by rational inertia on every finite choice. No efficient preprocessing claim is needed.

Without the first diagonal, choosing all $u_b=\mathbf1$ leaves every $D_b W u_b$ on the constant-frequency axis. The second diagonal alone does not give (2).

### A graph of simultaneous tests

Use independent pairs of raw order-$t$ sign Hadamards $P_b,Q_b$ and the linear map
$$
       Lx=\left(\frac{P_b-Q_b}{2}\,G W D_b x\right)_{b=1}^B,
              \qquad x\in\mathbb R^t .                             \tag{3}
$$
Its rows include the transposes of the vectors in (2) whenever we choose one differing row per changed block. Thus if at least $B/2$ blocks differ, $L^\top L$ has at least $t/8$ eigenvalues at least one. On the diagonal $L=0$.

Compile $x$, $y=Lx$ and a completely free padding register $f\in\mathbb R^M$ as the main variables of the [equation graph](dense.md#compiling-linear-constraints). Support $x$ only on its $t$ positions. Use register length $M$ throughout. Broadcasting costs $\log_2 B$ layers of copies and permutations. The diagonals use binary addition and masking, the parallel Walsh layer uses the standard parallel gate. To apply the private $P_b$ in parallel, the two sign Hadamards
$$
    (S_B\otimes I_t)\operatorname{diag}(P_b),\qquad
    (S_B^\top\otimes I_t)\operatorname{diag}(P_b)
$$
sum to $2\operatorname{diag}(P_b)$ for the [skew matrix](../hs-cube/equations.md#arithmetic-on-the-vectors) $S_B$. The same works for $Q_b$. Each sign uses at most one private cell.

Use identical halving chains of length $h=O(\log M)$ on $x,y$ before computing (3) and imposing equality at scale $2^{-h}$. Give all variables an additional tied copy, whether needed or not, so including slots and doubling the two main variables and their chains have the same squared norm multiplier
$$
                       c=8\sum_{i=0}^h 4^{-i}\in[8,11].
$$
Choose $h$ large enough that all later register contributions together have squared norm at most $M^{-10}$ on unit $x$. All gains are polynomial by the depth, bounded number of raw transforms and polynomial coefficients. Keep $f$ free with no chain, disjoint and duplicated the same eight times. There is no unused free register. The norm of the compiled graph over $x$, squared, is represented by
$$
                   c(I+L^\top L)+E,\qquad 0\preceq E\preceq M^{-10} I.
$$
The side $n$ is $\widetilde O(M)$. The dimension $K=M+t$ is fixed and publicly known, so $s=K$ works by contraction with $V$ the full kernel. The original registers $x,f$ are unrestricted parameters. Recomputing all dependent registers from them costs only polynomial amplification of equation errors, including undoing the common scaling on $y$. As in the [doubling proof](dense.md#compiling-linear-constraints) this ensures an inverse-polynomial gap. Taking only $f=\mathbf1_M$ gives a public vector of squared length $8M$ in the input box.

Read the mean leverage at **one copy** of the $t$ original coordinates of $x$. It is
$$
             \frac1t\operatorname{tr}\left(c(I+L^\top L)+E\right)^{-1}
$$
by the projector formula for a graph with those identity coordinates. On the diagonal it is at least $1/(c+M^{-10})$. On the many-changes case it is at most $15/(16c)$. Hence the bit comparing it with $31/(32c)$ suffices even with error $10^{-4}$. One may promise just these separated cases.

Run the routine on the diagonal, answering from $B$ independent private tables. Choices consistent with the path form a Cartesian product by block. If at least $B/2$ blocks were still variable, in each choose two different consistent tables for $P_b,Q_b$ respectively, leaving all other pairs equal. This promised input follows the same path with the opposite required answer. Thus more than half the private blocks have been identified. The [decision-tree adversary](compression.md#proof) gives identification depth at order $t$ at most twice the depth at $n$ divided by $B$. A cheap routine forces cheap identification.

This construction works because a diagonal measurement accumulates the effect of many directions. Its witnesses coexist with a public exact direction at every allowed input. The argument gives no lower bound for finding one vector. It also does not show that the particular diagonal changes queried in a scored walk include these tests.
