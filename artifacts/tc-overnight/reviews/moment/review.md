# Independent audit of matching moments and distinct optima

**Verdict.** I support the [revised claim](../../shared/theory/moment-budgets.md) under its stated shared product decoder, Cartesian charge, and arbitrary joint stochastic sender. I found no remaining gap in its proof. The result rules out a fixed cutoff on source moments as a uniform invariant for this model. It addresses part of the vector quantization and factor reuse question in [GF, criterion revision 0585605a](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The full OP4 criterion remains unsettled by this result.

This is a Codex proof audit and independent replay on base `40977a9`. The reviewed digest is `2682156a74d0dd45578b708fa6b92f8b452b76b90b4e9e7a8d6efc78070db4ff`. The [inputs](inputs.sha256) pin the [underlying theorem](../../shared/theory/forced-budgets.md), [earlier audit](../forced-assignment/review.md), criterion, script, dependency and expected output. The quantitative two-law example below is supplemental work in this audit. The general result uses compactness and stands independently of that example.

## Which observations agree?

Use the same points, masses and auxiliary links in every law. The changed groups consist of $R$ unsplit copies each of mass $1/(2NR)$. The only split is in the final extra $e_0$. At least $N$ complete cosets are available as $K/R\ge q/R\ge N$. Enough points remain for every other address, and row labels may reuse them. Each triple of input matrices identifies its row and address, including on repeated signals.

On the main row, changing $J$ preserves the weighted list of $f$ and leaves $g$ fixed. This preserves the law of $X$. The law of $Y_1$ follows from unchanged address masses and $Y_2$ is constant. The auxiliary draws stay fixed. The tag blocks of $X,F,[F,G]$ each have three nonzero singular values $M$ since both address matrices have orthonormal columns. The signal spectra follow from $\|f\|^2,\|g\|^2,f^\top g$, including both eigenvalues of the two-column signal Gram for $X$ and $[F,G]$. The four nonzero singular values of $Y_1$ and the one of $Y_2$ are all one. These facts preserve the joint spectral law, including dependence among the listed spectra.

At fixed main $f$, every entry of all five matrices is in the complex span of $1,z,z^{-1}$ for the right label $z$. In particular the matrix product defining $F$ contains only one varying address factor. Multiplying entries across any of the matrices to total degree at most $s$ yields modes $|\ell|\le s$. On any full coset of the $R$th roots the mean of $z^\ell$ vanishes for $0<|\ell|<R$, even for composite $R$. The zero-mode coefficient for a given signal is independent of the coset. Together with equal masses this proves the mixed moment claim.

## Can a stochastic sender evade the assignment?

All masses are at least $1/(2q^2)$ since $NR(q-NR+1)\le q^2$ and $p-1<q$. If $D_1\le1$, every atom admits a message with first squared loss at most $2q^2$. Call messages with first error norm at most $2q$ close. For distinct circle points the distance of their angle difference to $\pi\mathbb Z$ is at least $\pi/K$ by oddness. The absolute determinant of the two unit vectors is therefore at least $2/K$. Dividing by the Frobenius norm $\sqrt2$ bounds their least singular value below by $1/K$.

Retain both full $6\times6$ leading blocks. Sharing a left word gives a horizontal prediction of rank at most five. Right multiplication by the block diagonal of the two right label matrices is a contraction and leaves the true matrix $M[E(z),E(w)]$ for the two left labels. For a common first private word, stack vertically and left multiply by the two transposed left label matrices. Each resulting target with distinct labels has least singular value at least $M/K>2\sqrt2q$. Two close errors have combined norm at most $2\sqrt2q$, impossible against any rank-five prediction. The argument allows arbitrary off-diagonal blocks in competing words.

The disjoint nonempty index sets force $a\ge p,d\ge q$. Since $ade\le pq$, both sets of bounds are tight and $e=1$. There is one close triple per atom. Its assigned-range projection cost at price $0\le\lambda\le1/N$ is at most $2q^2+2$ by the witness, while any other triple costs over $4q^2$. This strict inequality applies separately to every message. Equality in an expected lower bound excludes even a small probability of using another triple. The realizing codes have first loss below one, taking sufficiently small perturbations when needed. This justifies the initial restriction.

## Bounds, equality and the two signs

Scale the main Gram by $2N$. The tag block is $NM^2$ times a rank-three projection. The signal block has diagonal $(2t+2+\mu,2t+1+\mu,2t+2)$ and only the symmetric off-diagonal pair $\mu-1$ in coordinates $0,1$, where $\mu=N\lambda$. Each signed triple contributes one identity before pricing. Its total contribution survives swapping and replication. The three large eigenvalues exceed the whole signal trace. Maximizing captured trace over projections of rank at most five discards at least the least signal eigenvalue. Equality requires rank five, all three tag directions and a maximizing signal plane.

For $0\le B\le1/2$ at $\mu=1$, equality in the constrained bound requires $D_2=B$, exact auxiliary predictions, and the main projections onto the tag range and the signal plane spanned by $e_0$ and
$$
w=\sqrt{1-2B}\,e_1\ \pm\sqrt{2B}\,e_2.
$$
This yields $L(B)=(2t+2-2B)/(2N)$ on $0\le B\le1/2$. For the positive sign the linked inner pair is independent exactly when $w^\top f\ne0$. A swapped negative slot has positive $e_1,e_2$ coordinates. An unchanged negative slot vanishes precisely at $2B=c_i^2$, and every positive slot stays nonzero. Thus at each exceptional budget exactly one linked address vanishes in this construction. Changing the second coordinate of its private signal vector to $\delta>0$ costs $\delta^2/(2NR)$ since the projection residual is perpendicular to $w$. One inverse map per incident auxiliary row restores both auxiliary targets.

For $i\in J$, either orientation kills at least one linked first projection at $h_i$. The corresponding entire last column is zero. The main shared word has rank five and is injective, forcing the private last column itself to be zero. The linked auxiliary target requires that same column to produce $e_0$. There is no equality code. The **number** of zeros can depend on orientation. For $(c_i,s_i)=(3/5,4/5)$ and $(c_j,s_j)=(4/5,3/5)$ with $J=\{i\}$, $w=(4/5,-3/5)$ in the signal coordinates kills both $a_{i,+}$ and the swapped $d_{j,-}$. The positive orientation kills only $a_{i,-}$ among linked slots. Revision `2682156a` clarifies this point from `14ebeda2`. The replay checks counts one and two.

For the second regime, direct multiplication shows the missed vector $(\sin\theta,\cos\theta,0)$ is a bottom eigenvector for $\mu=1-\tan(2\theta)/2$ on $0\le2\theta\le\arctan 2$. Its second loss is $(1+\sin(2\theta))/2$, and its first loss is $(2t+1+\sin^2\theta-\sin(2\theta))/(2N)$. Every linked $f$ has nonzero $e_2$ coordinate and $\cos\theta-\sin\theta>0$, so every auxiliary map exists. The zero-price endpoint serves the constant tail. Both joins and $B=0$ admit codes. Taking $B=D_2$ gives one inequality for the infimum of every nonnegative linear combination, and feasible approximation at each $B$ gives the reverse. This includes zero coefficients.

## One grid for all membership tests

The finite interior witnesses at $h_i$ and zero fix a single integer box for all laws. At an exceptional pair, compactness of the capped books and all per-atom simplices over finitely many splits forces a positive gap above $L(h_i)$. There are finitely many such pairs and at least one, so their minimum gap $\Delta$ is positive. At every other pair the positive orientation has an invertible linked system in a neighborhood. Lowering $B$ slightly stays in the box, keeps the first loss below $L(h_i)+\Delta/3$ and creates strict second slack. At exceptional pairs the zero-budget witnesses have strict slack at $h_i>0$. Rounding all these finitely many witnesses to one sufficiently fine dyadic grid preserves feasibility and leaves the nonexceptional upper bounds below $L(h_i)+\Delta/2$. The exceptional lower bound applies to the whole box. Thus any index in the symmetric difference of two subsets distinguishes their vectors. The upper codes are deterministic and separate. The lower bound covers every joint stochastic sender.

For fixed books, independent selection of a message for every possible atom in advance expresses the loss pair as a convex combination of deterministic assignments. Conversely any mixture defines valid conditional laws. A linear objective on the hull cut by one budget attains its minimum at a feasible vertex or an edge intersection. Enumeration over all segments includes these candidates and every candidate is feasible when it meets the budget. The minimum across books uses no mixing of decoders. For algebraic $h_i$, the root coordinates and entries needed to select the integer cap are algebraic. The grid search uses only algebraic comparisons. At each index the stopping test compares all laws containing that index with all laws omitting it. Two laws in the same group can agree there. This establishes termination without a general efficiency guarantee.

## Supplemental two-law example with a specified grid

Take $s=2,t=1,(c_1,s_1)=(3/5,4/5)$, so $h=9/50$ and $L=91/500$. Then $N=10,R=3,p=4,q=32,K=33,M=17424$, giving 35 atoms and seven bits per draw. Use coset offsets zero and one for $a_-,d_-$ respectively. The replay assigns the remaining addresses in increasing order of unused exponents and uses row exponents zero through three. With $\zeta=\exp(2\pi i/33)$, the empty subset minus the full subset changes $\mathbb E[f_2\Re(z^3)]$ by
$$
\frac7{100}(1-\Re(\zeta^3))>0.
$$
Here $f_2=X_{9,4}$ and $z=(Y_1)_{1,1}+i(Y_1)_{1,4}$ with one-based matrix indices. This is a degree-four witness that the joint laws differ.

The following conservative bounds give an explicit grid for this pair. Take the integer cap $A=M+1$, $\tau=2^{-60}$ and $\epsilon=\tau^2$. I obtain first loss **above** $L+\epsilon$ for the full subset throughout the feasible box and **below** $L+\epsilon/2$ for a feasible empty-subset code on the grid of step $2^{-160}$. The argument below supplies the lower bound. The script checks its scalar margins and the rounded upper code. This supplemental calculation has no separate review here.

### A bound allowing stochastic messages

Suppose a code for the full subset with every entry in $[-A,A]$ had $D_1\le L+\epsilon,D_2\le h$. Write $P$ for the main assigned projection. Let $r_1,r_2$ be squared projection residuals on the main row and zero on auxiliary rows. Put $r=r_1+r_2/10$. For each message with actual squared errors $d_1,d_2$, its excess $u=d_1+d_2/10-r$ obeys
$$
 u\ge |d_2-r_2|/10,\qquad
 1/5\le\mathbb E r\le D_1+D_2/10\le1/5+\epsilon .
$$
For a close message both losses dominate the residuals. For every other message $d_1-r_1>2q^2$ and $r_2\le2$, enough even when $d_2<r_2$. Such a message has $u>2q^2-2$, so total wrong probability is below $\epsilon/(2q^2-2)$. Every source mass is at least $1/180$. Each atom together with its unique close message therefore has mass above $1/360$. Since $\mathbb E u\le\epsilon$, each close message has $u\le360\epsilon$. By orthogonality every close first prediction lies within $20\tau$ in Frobenius norm of $PF$ on the main row or $F$ on an auxiliary row. Also $D_2\ge h-10\epsilon$ and $|\mathbb E r_2-h|\le20\epsilon$.

Let $C$ be the three-dimensional main tag space, $Q=C\oplus\mathbb R e_0$, $Z=\operatorname{span}(e_1,e_2)$ and $O=(Q\oplus Z)^\perp$ in the nine-dimensional output. Write $\operatorname{tr}_C$ for trace on a subspace. The scaled main priced eigenvalues are $10M^2$ on $C$, five on $e_0$, four on $Z$ and zero on $O$. Subtracting the optimum gives
$$
 (10M^2-4)\operatorname{tr}_C(I-P)+\|(I-P)e_0\|^2
 +4(5-\operatorname{rank}P+\operatorname{tr}_O P)
 =20(\mathbb E r-1/5)\le20\epsilon .
$$
Thus $P$ has rank five. Pick a unit $n\in(Q\oplus Z)\cap\ker P$ by dimension. Since $I-P\succeq nn^\top$, its squared $Q$ component is at most $\operatorname{tr}_Q(I-P)\le20\epsilon$. Normalize its $Z$ component to $z_0$. Then $\|Pz_0\|^2\le1-(n^\top z_0)^2\le20\epsilon$. Choose $w=(w_1,w_2)$ in $Z$ unit and perpendicular to $z_0$, with $w_1\ge0$. The projection $P_*$ onto $Q\oplus\mathbb Rw$ satisfies
$$
 \|P-P_*\|_F^2=2(\operatorname{tr}_O P+\|Pz_0\|^2)\le50\epsilon.
$$

Replacing $P$ by $P_*$ in $\mathbb E r_2=g^\top(I-P)g/2$ costs at most $8\tau$ and gives $w_2^2/2$. Thus $|w_2^2-9/25|<17\tau$. Factoring the difference of squares gives $|w_1-4/5|<22\tau$ and $\big||w_2|-3/5\big|<29\tau$. Choose the linked $f=(3/5)e_1\pm(4/5)e_2$ with $e_2$ coordinate of sign opposite to $w_2$. Then $|w^\top f|<37\tau$. For its private last column $v$ and main word $U$, the projection and prediction bounds give $\|Uv\|<(37+8+20)\tau=65\tau$.

To bound $U$ from below, take main addresses $j,k$ carrying $e_0,e_2$. Concatenate the first six columns of $F_j$ contracted on the right by $E_j$, the last column of $F_j$ and the last column of $F_k$ into $T$. Its columns are the three scaled tag directions, $e_0$ and $e_2$. Apply the same operations to $V_j,V_k$ to get a square $5\times5$ matrix $S$ with $\|S\|_F\le\sqrt{40}A<7A$. By the close prediction bounds and $\|T\|_{\mathrm{op}}=M$,
$$
 \|US-P_*T\|_{\mathrm{op}}<(40+8M)\tau<1/16 .
$$
The least singular value of $P_*T$ is $|w_2|>9/16$. Thus $US$ has least singular value above $1/2$ and $S$ is invertible. Applying this estimate to $S^{-1}v$ gives $\|v\|\le14A\|Uv\|$. Since $\|U_{\rm aux}\|_F\le\sqrt{45}A$, the linked auxiliary prediction satisfies
$$
 \|U_{\rm aux}v\|<7\cdot14\cdot65 A^2\tau<1/2,
$$
contradicting its distance below $20\tau$ to the unit target $e_0$. This proves the capped lower bound.

### Rounded witnesses

For the empty subset take $b=1/3-2^{-130}$ and $w=((1-b^2)/(1+b^2),2b/(1+b^2))$. Use the positive orientation and exact auxiliary inverses before rounding all entries. For the full subset start with the $B=0$ code. Signal entries lie strictly inside the cap and all tag entries have magnitude at most $M$. The script rounds the signal books to step $2^{-160}$ by exact rational arithmetic. The tag product is a two-vector outer product repeated three times. With entry rounding error at most $\eta=2^{-161}$ each vector error has norm at most $\sqrt2\eta$. Thus the squared tag error is at most $3(2(M+1)\eta+2\eta^2)^2$ on every draw. The second product has no tag contribution. Adding this upper bound gives $D_1<L+2^{-121}$ and $D_2<h$ for the empty subset. The rounded full-subset witness has $D_2=0$. This alphabet costs 176 bits per public scalar before packing. This example gives no minimal width or practical rate claim.

## Replay and scope

The [independent script](check.py) uses the Python 3.11.15 standard library. It builds the weighted sources, compares marginals and joint signal Gram data, checks 514 signed mode differences by exact polynomial division modulo the cyclotomic polynomial, and tests 138 signal schedules across 18 laws, including composite $R=9$. It also checks the degree-four witness and the bounds described above. I replayed the supplied script and obtained its expected output. The [independent transcript](check.txt) records the additional checks. Neither script enumerates the enormous example grid.

Run from the project root with this bundle in its intended location.

```sh
review=artifacts/tc-overnight/reviews/moment
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$theory/check_moment_budgets.py" | diff -u "$theory/check_moment_budgets.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

The result keeps dimensions fixed. The law, support size, bit budget and common grid may change as the requested moment order grows. The public decoder is chosen before the draw and the grid constrains reconstruction entries only. The argument leaves open general codebook geometry, overload, clipping and rounding rules, the other OP4 regimes, and invariants using the full joint law or encoder-dependent moments. I assessed scope against the local criterion and did no external literature check. A follow-up is to bound the necessary grid precision in terms of the rate, moment order and minimum spacing among the tested budgets and endpoints.
