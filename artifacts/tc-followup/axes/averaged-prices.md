# A bounded integer problem for the entire averaged frontier

Use [the averaged contract](averaged.md#contract). Here $A$ has full row rank, $B=[B_1\ B_2]$ has full column rank, $\|C_i\|_{\rm op}\le1$ and

$$
 H=\max_i \left\lfloor\frac{3+\sqrt{mn_i}}2\right\rfloor,\qquad
 k\ge4m(1+H)+n,\qquad n=n_1+n_2.
$$

The large width permits a converse about the outputs alone to be attained by actual scalar encoders. There is no claim of a speedup. The decoder is given a finite table of free real axes for this pair, with $2k(m+n)$ scalar bits and enough mode bits to select from $mn+3$ entries. No shared randomness is required in addition to those bits.

## Construction and price

Form a compact set of atoms. Choose two integer matrices $Z_i$ of the product shapes with all entries in $[-H,H]$, common orthogonal $L$ and private orthogonal $R_i$. Store

$$
 (W_1,W_2,h_1,h_2)=(L^\top Z_1R_1,L^\top Z_2R_2,\|Z_1\|_F^2,\|Z_2\|_F^2).
$$

Take the convex hull and slice at the **two prescribed matrix means** $W_i=C_i$. In this slice write $D_i=h_i-\|C_i\|_F^2$. The exact price at second budget $b$ is as follows.

* If $b<N_2$, there is no feasible policy.
* Otherwise minimize $D_1$ on this slice with $D_2\le b$. Use an attaining convex combination, choose its atom as the mode, and apply the [ternary lift](averaged.md#a-lift-with-correct-scalar-means-and-prescribed-integer-products) in that mode. Carathéodory gives at most $mn+3$ modes. The resulting two products have the prescribed means and losses.

The slice includes a point with $D_2=N_2$. Use a singular basis for $C_2$, round each singular value to an adjacent integer, and round entries of $C_1$ in those common left axes. This fits $H\ge1$. With algebraic inputs a finite exact algorithm enumerates the integer arrays in at most $mn+3$ modes, and uses real polynomial quantifier elimination for the orthogonal matrices and probabilities. Minimize by expressing feasibility at a price and nonexistence of a smaller feasible one, then sample a witness in the selected set. This is a decidability bound. It may be very expensive.

## Why the finite cut loses nothing

First allow **all** integer matrices, without requiring any factorization. For two positive weights $w_i$ and matrices $P_i$ of the product shapes take the lower bound on weighted second moments

$$
 F(P)= 2\sum_i w_i\langle P_i,C_i\rangle
 -\max_{\text{all atoms}}\sum_i w_i(2\langle P_i,W_i\rangle-h_i).
 \tag{30}
$$

At any fixed axes the maximizing integers are exactly the nearest integers to $LP_iR_i^\top$, including either at ties. Thus only finitely many integer arrays matter on any bounded neighborhood. The maximum over the orthogonal matrices exists and $F$ is continuous. By choosing any axes and rounding to nearest the squared residual is at most $mn_i/4$, whence

$$
 F(P)\le\sum_i w_i\left(\|C_i\|_F^2+mn_i/4-\|P_i-C_i\|_F^2\right).
$$

So $F$ has a maximum. There, the prescribed means belong to the convex hull of the maximizing restored pairs in (30). Otherwise a strict separating direction, rescaled by the positive weights, increases $F$. Indeed in a fixed small neighborhood the candidate set can be taken compact. The affine functions whose minimum gives $F$ have strictly positive directional derivative on the active set and hence nearby. The remaining compact set has a uniform positive slack. This proves the assertion even at integer ties.

Use any such mixture of active atoms. It attains (30) and satisfies

$$
 \|P_i-C_i\|_F\le\mathbb E\|P_i-W_i\|_F
 \le\sqrt{mn_i}/2.
$$

Every maximizing entry therefore satisfies $|Z_{i,ab}|\le\|P_i\|_{\rm op}+1/2\le(3+\sqrt{mn_i})/2$. In particular a mixture attaining the unrestricted lower bound fits the finite cut. This step uses positivity of both weights and costs no assumption about quantization noise or independence.

The finite slice of losses plus the nonnegative quadrant is closed and convex. Every achievable pair outside it would be strictly separated from it by minimizing a nonnegative weighted sum. A strictly positive weight pair would then also separate, by compactness of the original finite slice. This contradicts (30), which holds for every averaged policy because the actual $UV_i$ are integer. Thus the finite slice gives the full lower boundary, including vertical and horizontal endpoints. One can price a feasible $b$ from below by taking the supremum over $\lambda>0$ of the optimal $D_1+\lambda D_2$ minus $\lambda b$. The same separation proof shows equality and allows limits at the endpoints. No finite multiplier at a vertical tangent is assumed.

## Two vector outputs

For $n_1=n_2=1$, absorb private signs into $Z=[Z_1\ Z_2]$. Enumerate just the distinct two by two Grams $K=Z^\top Z$, retaining one integer witness for each. Use nonnegative masses $\pi_K$ summing to one and $m\times2$ matrices $M_K$ summing to $[C_1\ C_2]$. For each $K$ require

$$
 \begin{pmatrix}
    \pi_K K&M_K^\top\\ M_K&\pi_K I_m
 \end{pmatrix}\succeq0.
$$

The two second moments are the diagonal entries of $\sum_K\pi_K K$. This gives the exact optimization with linear objective and one linear budget. The matrix means can be restricted to the span of the two targets by orthogonal projection, reducing the lower right block to at most two coordinates for the test. A zero mass forces $M_K=0$. For positive mass the inequality says that $Zv\mapsto M_K v/\pi_K$ is a well-defined contraction. Extend by zero on the orthogonal complement. Any square real contraction is a mixture of orthogonal maps by taking its singular bases and replacing each singular value by a sign with that mean. Conversely averaging orthogonal maps gives a contraction. Undo projection by embedding into the original coordinates. This recovers the required atom mixture, which can be reduced to the same mode budget by eliminating affine dependencies.

Each matrix $K$ has integer entries bounded in magnitude by $mH^2$. To build the table use $m$ passes, starting from the zero pair Gram and adding $(a,b)^\top(a,b)$ for each pair of integers in $[-H,H]$. Record one predecessor per reachable triple per pass. At most $(mH^2+1)^2(2mH^2+1)$ triples occur per pass. This is a polynomial table bound for vector outputs. Numerical solution of the resulting semidefinite program still needs a separate accuracy and certificate check.

**Boundary.** These are output-only prices under a sufficient width and injectivity hypothesis. For example $m=2,n_1=n_2=1$ gives $H=2$ and the stated width threshold is 26. The [two-mode small-product example](averaged.md#two-exact-consequences) works already at width two. It would be incorrect to infer impossibility at smaller width from the cut or from the lift. The cost here includes preinstalling an instance-specific design as an assumption. Communication of the real design and calibration on a new pair are outside the finite payload.
