# Independent review of the price bound and missing minima

**Verdict — supports.** I checked the [free joint sender theorem](../../shared/theory/forced-budgets.md) at SHA-256 `c8a74147ede4f5f32fc1fe65388da5e2cda177c8587df717469be29acd693137` against the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md), using base `40977a9`. The claim holds for the stated $t\ge1$, distinct $0<h_i<1/2$, fixed finite real decoder books, full Cartesian rate charge and one reused matrix per message. I found no additional missing budgets. This is an independent Codex proof audit with a separate exact replay.

## Why tiny probabilities cannot improve the bound

A first loss above one cannot attain any candidate optimum below, and already exceeds all the price bounds below. Otherwise each positive-mass atom has a witness message with squared first error at most $2q^2$. Indeed the lightest split mass is $1/[2N(q-N+1)]\ge 1/(2q^2)$ and the other masses also obey this bound.

Consider all messages within first error **norm** $2q$ on each atom. Two distinct rows using one shared word would yield a rank-at-most-five approximation to $M[E_\ell,E_{\ell'}]$ with Frobenius error at most $2\sqrt2 q$. The least singular value of the target is at least
$$
\frac{M|\ell-\ell'|}{\sqrt{2+\ell^2+\ell'^2}}\ge 8q .
$$
A unit vector in the approximant's kernel rules this out. The transposed test on two distinct positions with one first private word gives the same contradiction. Witnesses therefore require at least $p$ shared words and $q$ first private words. The charge forces $(p,q,1)$, with exactly one word for each row and position. Each atom has just one close triple.

For $0\le\lambda\le1/N$ the projection residual on the assigned shared range costs at most $2q^2+2$, using the witness for the first term. Every other message costs strictly more than $4q^2$ on that atom. The lower bound thus holds before averaging over the sender. Equality forces probability one on the assigned triple. Reaching the budget bound at positive price also requires exact auxiliary predictions, both main predictions equal to their projections and $D_2=B$.

## A check using the whole price function

Write $k=2t+1$ and $\mu=N\lambda$. After scaling by $2N$, the main first signal Gram is $2tI$ plus the four extra outer products, since the split copies restore one full weight. The priced signal matrix is
$$
H=\begin{pmatrix}
k+1+\mu&\mu-1&0\\
\mu-1&k+\mu&0\\
0&0&k+1
\end{pmatrix}.
$$
On the main row the large block contributes three eigenvalues at least $NM^2$, exceeding the trace of $H$ for $0\le\mu\le1$. In the joint eigenbasis a rank-at-most-five projector can capture at most the five highest eigenvalues by its diagonal weights. Equality forces the three large directions and an optimal signal plane. The least signal eigenvalue comes from the leading two by two block since its smaller eigenvalue is at most $k+\mu\le k+1$.

Consequently for $0\le\mu\le1$ the lower bound on $D_1+\lambda D_2$ is
$$
J(\lambda)=\frac{k+1/2+\mu-\sqrt{1+4(1-\mu)^2}/2}{2N}.
$$
For $\mu\ge1$ monotonicity in price gives the bound $J(1/N)$. All these prices have actual minimizers.

* At $\mu=1$ the missed direction can be any unit vector in the $e_1,e_2$ plane. Write the retained direction as $(0,\cos\phi,\pm\sin\phi)$. The second residual is $\sin^2\phi/2$. Subtracting $\lambda B$ gives $(k+1-2B)/(2N)$ throughout $[0,1/2]$. The choice $B=0$ attains the price bound even at all higher prices.
* For $0\le\mu<1$, let $r$ solve $r/(1-r^2)=1-\mu$ in $(0,(\sqrt5-1)/2]$. The missed vector is proportional to $(r,1,0)$. Direct projection gives
$$
 B=\frac12+\frac{r}{1+r^2},\qquad
 D_1=\frac{k+(r^2-2r)/(1+r^2)}{2N}=J(\lambda)-\lambda B.
$$
  The budget increases strictly with $r$ in this range, ending at $1/2+1/\sqrt5$ with $\lambda=0$. Keeping this code covers every larger budget. The formulas agree at $r=0$. Negative budgets violate nonnegativity.

## Attainment and a boundary of the model

The input $X$ identifies the row via its top block, $Y_1$ identifies the position and $Y_2$ is constant. Repeated signals create no conflicting labels. With these three separate maps, take main private coordinates in the retained basis. In the curved region use $(1,-r,0),e_2$ as an orthogonal basis. The common second coordinates are $((1-r)/(1+r^2),0)$, and the second coordinate of the linked first vector is $\sigma s_i\ne0$. This pair always admits the required auxiliary inverse, including at the tail.

For the positive orientation of the straight region the two private columns have determinant $-(c_i\cos\phi+\sigma s_i\sin\phi)$. It vanishes precisely at $B=h_i$ with $\sigma=-1$. The other orientation exchanges the signs. At either orientation exactly one auxiliary-linked slot vanishes there. Replacing the zero coefficient by $\delta>0$ restores all the inverses, including repeated uses of the same slot. Orthogonality adds exactly $\delta^2/(2N)$ to $D_1$ with $D_2$ unchanged.

Could a different factorization attain equality? At a missing point the positive price forces the same projections for one of those two orientations. Projected first columns span all five retained dimensions because the main first Gram has positive eigenvalues on its six-dimensional support. Hence the shared main word has trivial kernel. The entire last column of the corresponding first private word must vanish to produce the zero main projection. Its auxiliary image must instead be $e_0$ in the signal coordinates, a contradiction.

Decoder randomness would change this conclusion. Both endpoint codes use the same separate sender. A decoder choosing between the optimal books at $0$ and $1/2$ with probabilities $1-2h_i$ and $2h_i$ on each draw could realize the missing point by linearity. The stated contract excludes this choice. Under closed entry caps, compactness ensures attainment whenever feasible, though the infimum value may change.

## Example and scope

Take $t=1$, $h=9/50$, $(c,s)=(3/5,4/5)$. Then $N=10$, $(p,q)=(4,16)$ and six bits pay for all 64 triples on 19 atoms. The retained $w=(0,4/5,3/5)$ is orthogonal to $a_-=(0,3/5,-4/5)$. The price $1/10$ gives $D_1\ge 1/5-h/10=91/500$. For $\delta=1/10$ the linked auxiliary signal columns $e_1-8e_0,10e_0$ send $(0,\delta)$ to $e_0$ and $(1,4/5)$ to $e_1$. The achieved pair is $(73/400,9/50)$. On the curved part $r=1/2$ gives $(3/25,9/10)$ at price $1/30$.

Fix the same position ordering and auxiliary cycle at fixed $t$. The top block has three equal nonzero squared singular values $M^2(1+\ell^2)(1+j^2)$, while the remaining signal length at each position is invariant. The orthonormal triples keep the aggregate signal Gram fixed. These facts verify the stated spectral and Gram invariances. The source itself varies. The result supplies a sharp converse and the precise attainment set for this family at its stated rate. The broader finite-rate criterion remains open. The proof gives no general frontier for other sources or rate budgets. The question of quantitative loss under a fixed entry cap for this freely optimized sender remains open here.

## Replay

From the project root, run the following commands with Python 3.11 and its standard library. The [checker](check.py) verifies the [input digests](inputs.sha256) and reconstructs the factors and decoder independently. The [saved transcript](check.txt) used Python 3.11.15.

```sh
d=artifacts/tc-overnight/reviews/forced-price
shasum -a 256 -c "$d/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
```

Five sources and 87 code evaluations passed using rational arithmetic and $\mathbb Q(\sqrt5)$ at the endpoint. Tests cover split and unsplit weights, both orientations, repeated auxiliary positions, separate input maps, the spectral minimum via a null vector and principal minors, full product errors, two same-size comparisons and all 1,197 wrong messages in the perturbed 19-atom example. These finite tests complement the argument for arbitrary encoders, prices and lists.
