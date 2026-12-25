# Independent audit of prescribed missing optima

**Verdict.** I support the [theorem and proof](../../shared/theory/forced-budgets.md) for every nonempty finite list of distinct points in $(0,1/2)$ under the stated Cartesian rate and shared decoder constraints. I found no counterexample or missing hypothesis that changes the result. This is a sharp answer for a family of sources in the vector quantization and reuse part of [GF, criterion revision 0585605a](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The wider OP4 criterion remains open.

This is an independent Codex proof audit and exact replay on base `40977a9`. The evidence digest is `c8a74147ede4f5f32fc1fe65388da5e2cda177c8587df717469be29acd693137`. [Input hashes](inputs.sha256) also pin the local question revision. I used that revision for scope and did not check external literature.

## Can a joint sender evade the addresses?

Consider any code with $D_1\le1$. Each main mass is at least $1/[2N(q-N+1)]$ and each auxiliary mass is $1/[2(p-1)]$. Both are at least $1/(2q^2)$. Thus each atom has at least one positive-probability message with squared first error at most $2q^2$. The argument needs one witness per atom, even when the support of the sender varies arbitrarily with the input.

Two close predictions using the same shared word on distinct rows yield a horizontal concatenation of rank at most five on their upper left $6\times3$ submatrices. The true concatenation is $M$ times a two by two matrix tensored with $I_3$. Its determinant before tensoring and scaling is the difference of row numbers and its Frobenius norm before tensoring and scaling is at most $2q$. Thus the true concatenation has smallest singular value at least $8q$. The total squared discrepancy of two close predictions is at most $8q^2$, below the $64q^2$ forced by a null vector. Transposing the argument for the upper left $3\times6$ submatrices gives the same separation across positions sharing a first private word. Off-diagonal decoder blocks already enter the rank-five bound. No block structure is required of competitors.

The resulting sets of shared indices for different rows are disjoint and nonempty. The same holds for first private indices across positions. Hence $a\ge p,d\ge q$ and $ade\le pq$ give exactly $(p,q,1)$ with singleton sets. The split fits the separately rounded fields too. Each witness is the unique close triple at its atom. For $0\le\lambda\le1/N$, its assigned-range projection cost is at most $2q^2+2$. Every other triple costs more than $4q^2$ even before adding the second task. This strict comparison holds conditionally on each message, so randomization cannot give price equality while spending any mass on a wrong triple.

## Is the lower bound sharp for every allowance?

In units of $2N$ the main tag eigenvalues are each $2M^2\sum_j \beta_j(1+j^2)$, where $\beta_j$ is the scaled main mass and $\sum_j\beta_j=N$. The $2t$ orthonormal triples give $2tI_3$ on the signal. The remaining atoms give diagonal increments $(2,1,2)$ and entries $-1$ in positions $(0,1),(1,0)$. This yields the displayed $A$. The tag eigenvalues strictly exceed the trace of $H=A+\mu gg^\top$ for $\mu=N\lambda\in[0,1]$. All three eigenvalues of $H$ are positive.

Every projection of rank at most five therefore misses trace at least $\lambda_{\min}(H)$. Equality requires rank five, all three tag directions, and a top signal plane. For $\mu=1$ the missed direction has the form $(0,-\sin\phi,\cos\phi)$ up to the sign choice on the last coordinate. Its second loss is $\sin^2\phi/2$. The priced lower bound is $(2t+2)/(2N)$, giving the first branch after subtracting $B/N$.

For the second branch put $r=\tan\theta$ from zero to the positive root of $r^2+r=1$. The price parameter is $1-r/(1-r^2)$. The vector $(r,1,0)$ is a bottom eigenvector of $H$, with the other in-plane eigenvector $(1,-r,0)$ and the remaining eigenvalue $2t+2$. The second loss is $1/2+r/(1+r^2)$ and the first loss is
$$
\frac{2t+1+(r^2-2r)/(1+r^2)}{2N}.
$$
The second loss increases up to $1/2+1/\sqrt5$. The price there is zero, so the same code is optimal at every larger budget. These branches agree at $1/2$. Their losses are at most $(2t+2)/(2N)<1$, and perturbations can be taken arbitrarily small. This justifies discarding $D_1>1$. Squared errors exclude negative allowances.

## Does equality require an impossible decoder?

At positive price, equality in the constrained first-loss bound forces $D_2=B$, zero auxiliary errors and both main predictions equal to their assigned projections. On the first branch the determinant for a constrained private pair vanishes precisely when $c_i\cos\phi\pm s_i\sin\phi=0$. Squaring gives $2B=c_i^2$ and one sign always works at that value. Both orientations are covered by the auxiliary rows. At either endpoint every constrained pair remains independent since $c_i,s_i>0$. On the second branch the determinant has magnitude $s_i(1-r)/(1+r^2)>0$ using the unnormalized basis above. Unconstrained positions impose no such test.

A vanishing projection on the main row makes the full predicted last column zero. The rank-five equality condition makes the shared word injective, forcing the corresponding private column to vanish. At least one auxiliary row needs that same column to produce $e_0$. This rules out equality even for a fully informed stochastic encoder. Changing the zero signal coordinate by $\delta$ in the unit basis and solving all incident auxiliary maps leaves the second loss fixed and costs $\delta^2/(2N)$ on the first. All other budgets admit exact projections. The row, position and constant can be sent separately since each is visible in its own input.

For example, $t=1$ with $(c,s)=(3/5,4/5)$ gives 19 atoms at six bits. At $B=9/50$ the plane vector $(0,4/5,3/5)$ is orthogonal to $(0,3/5,-4/5)$. The infimum is $91/500$. The perturbation $1/8$ adds $1/1280$. Changing the legs to $(5/13,12/13)$ moves the missing point to $25/338$ and makes the two dot products at the old budget $-16/65$ and $56/65$, so the old infimum is now attained.

## Scope and replay

Keep the same indexing and cyclic assignment across compared lists. Then the tag blocks, masses and lengths agree atomwise, so each product's singular values agree. The signal sum above and the fixed auxiliary vectors give equal $\mathbb E[FF^\top]$ and $\mathbb E[GG^\top]$. The cross moment $\mathbb E[F^\top G]$ can change. The source varies with the list and the rate grows with $t$. Since $p,q=O(t)$, the stated linear construction cost is consistent with exact real arithmetic including square roots. No bit cost bound follows. The dimensions stay fixed. Public real entries are counted separately from the full Cartesian charge. A closed uniform bound on entries restores compactness for each of finitely many splits. General clipping, correlated rounding, arbitrary source laws and nested quantizer models remain outside this result.

The [independent script](check.py) uses Python 3.11.15 and the standard library. It enumerates split sizes for three capacities, checks the tag singular bound by positive minors, constructs the actual source and decoder matrices with rational arithmetic, and checks two rare wrong-message mixtures per source. It tests both orientations at every listed hole, two perturbation sizes, unpadded and padded supports, and the corner identities in $\mathbb Q(\sqrt5)$. The six sources cover 102 code constructions. The rare mistakes test the price inequality under $D_1<1$ without requiring the randomized trial to meet a zero second budget. The [transcript](check.txt) reports differing cross moments in all three comparisons. These finite tests supplement the general proof above.

Run from the project root after placing this directory at its intended location.

```sh
review=artifacts/tc-overnight/reviews/forced-assignment
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```
