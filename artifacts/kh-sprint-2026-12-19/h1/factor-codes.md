# Selecting from a short binary factorization without a linear transform

Suppose a $d$ by $d$ sign matrix has the representation
$$
 A_{pj}=\alpha_p\beta_j(-1)^{\langle x_p,y_j\rangle},
 \qquad x_p,y_j\in\mathbb F_2^r,\quad\alpha_p,\beta_j\in\{\pm1\}.
$$
The labels may repeat and the rank need not be minimal. Let $P$ be the setup cost of obtaining the representation, including raw probes if needed. In the [scan model](scan.md#statement) the shared mask and an output enclosure certifying the [H1 peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) cost
$$
 P+O\big(md(1+r)\,\mathrm{polylog}(4md)\big).
$$
This result concerns **selection**. It supplies no fast exact transform on arbitrary real inputs. It requires neither an expansion into $2^r$ characters nor a circuit for $A$. Orthogonality is unnecessary for this step.

## Substituting row bits in a residue calculation

Use the [integer query](crt.md#encoding-one-axis), packing the $d$ matrix rows. For $n$ products of $k$ signed subset sums with integer entries of magnitude at most $J$ on the bank side, set $B=n(2dJ)^k$. The [charged construction](crt.md#charged-construction-and-decoding) gives pairwise coprime $q_p>2B$, product $Q$, and integers $0<E_p<Q$ with $E_p\bmod q_t=\mathbf 1_{p=t}$. The empty query returns zeros. Compute
$$
 D=\sum_p\alpha_p E_p,\quad
 U_\ell=\sum_p x_{p\ell} E_p,\qquad
 C_j=\beta_j D\prod_{\ell:y_{j\ell}=1}(1-2U_\ell).
$$
There are $O(d(1+r))$ scalar operations including the label reads. For each $p$ the expression $1-2U_\ell$ reduces to $(-1)^{x_{p\ell}}$ modulo $q_p$, hence $C_j\bmod q_p=A_{pj}\bmod q_p$. **Do not reduce each column.** In the slice for bank label $i$, use
$$
 v_j=X^0_{ij}+X^1_{ij} C_j .
$$
Even the constant term needs no packing. Evaluate the list sum of products of signed subset sums on these $v_j$ before reducing once at the root. Downward decoding recovers every integer answer since the absolute value at a cell is at most $B$. All subsequent decisions of the scan agree with its dense calculation under identical tie rules.

Write $L=\log(4md)$. We have $\log Q=O(dkL)$, $|D|,|U_\ell|\le dQ$ and $|C_j|\le(1+2dQ)^{r+1}$, also for partial products. Consequently the absolute value reduced at the root and all preceding list intermediates are bounded by $B(1+2dQ)^{k(r+1)}$. Each such integer uses $O((1+r)dk^2L)$ bits. This also bounds the number of scalar operations in that single root division by the doubling and subtraction procedure. The product tree, all other divisions and the list traversal retain the [earlier bounds](crt.md#sizes-and-operation-costs). There are $2m$ slices and polylogarithmically many queries of polylogarithmic degree, giving the claimed cost. Large integers are exact real registers. This is an operation count, with no unit bit-cost assumption about a physical machine.

The [one extra linear query](circuit.md#checking-the-result) on rounded normalized inputs, with a triangle-inequality allowance, certifies the bound on the original bank. In particular suppose the **dephased** binary table has polylogarithmic rank and, in a **minimal factorization**, [one label set is cut out by unknown bounded-degree equations](tensor.md#a-recovery-lemma-from-equations-of-low-degree). With a fixed supplied degree bound the raw scalar input meets H1 in this family. At each pivot use the collision and interpolation tests on **both** axes before stopping. Both orientations predict the same table since transposing swaps the selected lines and transposes the pivot inverse. Any mismatch on either side extends the pivot, and a miss on both sides includes a miss on the promised side. Thus the promised side need not be named. This discovery step uses the Hadamard promise. The supplied-label theorem alone permits redundant coordinates. No comparable representation or discovery algorithm is assumed for an arbitrary high-rank input.

## A formula version

In fact the matrix may be specified by $s$ supplied binary features per row and, for each column, a supplied Boolean **formula** of size at most $s$ in the features, with its value used as a sign bit. Use gates AND, XOR and NOT. Pack each feature as $U_\ell$ above, and evaluate every formula on the packed values with integer gates $xy$, $x+y-2xy$ and $1-x$ respectively. If the result is $z$, use $C_j=1-2z$. This computes the correct residues and costs $O(ds)$ arithmetic operations. For the height of the integers, $1+|\mathrm{out}|$ is bounded by twice the product of $1+|\mathrm{in}|$ over the children at each gate. Induction over the formula gives $O((1+s)dkL)$ bits per column representative. Thus the selection result holds with $r$ replaced by $s$, including the cost of reading formulas. Repeated leaves count each time. A circuit sharing large subexpressions need not have this growth bound in its circuit size.

For example, entrywise OR of $s$ pairs of row and column bits has a size $O(s)$ formula per column. The resulting bit matrix on the full cube, with entry $\bigvee_\ell(x_\ell\wedge y_\ell)$, has binary rank $2^s-1$. Indeed its complement is the tensor power of the invertible two-by-two bit matrix with rows $(1,1),(1,0)$, while the OR matrix has a zero row. This is an illustration for general sign matrices. The sign table of this example need not be Hadamard.

## Check

In the [two-row example](crt.md#example-and-boundary) take $\alpha=\beta=(1,1)$, $x_1=y_1=0$, $x_2=y_2=1$. Then $D=5185$ and $U_1=1216$. The second column representative $5185(1-2432)$ differs from the dense code $2753$ by a multiple of $64\cdot81$. Either code gives the signed pair $(1,-1)$ for the product of the two columns.

Run `python3 -B factor_codes_check.py` here. It compares the signed list queries to direct cell arithmetic, including rank zero, repeated labels, odd sizes, an empty subset, cancellation, a switched Walsh factor tensored with a two-point table and the high-rank OR example. The check exercises the integer subroutine, without running the entire walk.

For the distinction between redundant and minimal labels run `python3 -B polynomial_grid_check.py`. In three-bit groups take
$$
 u\cdot v+a\cdot c+g(u)g(c),\qquad g(t)=t_1t_2t_3 .
$$
Summation in $a$ or $u$ proves column orthogonality. Adjoining the redundant row coordinate $w=u_1u_2$ and a zero column coefficient gives quadratic row equations for $w$ and $g(u)=wu_3$. Without $w$, the graph in minimal coordinates needs degree three. Every quadratic vanishing there vanishes on the entire section with last coordinate zero, by fixing $a$ and summing over the three-bit $u$ cube at that last coordinate. Such a polynomial has even sum and is zero at all seven points with $u\ne111$. The column side is identical. Six unit pivots followed by complete quadratic evaluation bases of Hamming weight at most two therefore miss all 64 changed cells on both sides. Minimality is essential for that raw recovery argument.
