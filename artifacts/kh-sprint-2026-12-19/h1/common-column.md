# One complete column rules out sparse overlapping local completions

Let $W[x,y]=(-1)^{x\cdot y}$ on $G=\mathbb F_2^k$, $d=2^k$, and let $B$ be a sign Hadamard. At each changed row $x$ suppose its disagreement set with $W$ consists of $b_x$ cosets of $V_x^\perp$ for some linear subspace $V_x\le G$. Write
$$
 F_x=x+V_x,\quad m_x=|V_x|,\quad \rho_x=b_x/m_x,\quad h_{xz}=|F_x\cap F_z|.
$$
These data may differ at every row, with no common grid. They need not be supplied. A row obtained by an arbitrary sign Hadamard replacement on the local Walsh quotient of $F_x$ has exactly this periodicity. We require orthogonality jointly for the actual rows of $B$.

**Claim.** Suppose $B$ agrees with $W$ in even one entire column. If $B\ne W$, some distinct changed rows $x,z$ satisfy
$$
 \min(m_x,m_z)\le 2h_{xz} b_x b_z.                                    \tag{1}
$$
In particular if $h_{xz}\le h$ and $b_x\le b$, one can distinguish $W$ from every such alternative in $O(d h b^2\,\mathrm{poly}(k+1))$ deterministic time, including generation and all individual reads. This is a test at a known Walsh center. It does not identify the other input when the test fails, or exclude a general completion behind an arbitrary transcript.

## Proof

Let $U=BW^\top/d$. Each off-diagonal entry of row $x$ is $-2$ times the corresponding uniformly normalized Fourier coefficient of its disagreement indicator, at frequency $x+z$. Consequently the row is supported in $F_x$, the diagonal is $1-2\rho_x$, and every off-diagonal entry has magnitude at most $2\rho_x$ and is a multiple of $2/m_x$. Unchanged rows and their corresponding columns are coordinate vectors by orthogonality of $U$. Put $\rho_x=0$ there.

If all off-diagonal entries satisfy $U_{xz}=-U_{zx}$, then for every column $y$, writing $w=W[:,y]$ gives
$$
 \sum_x B[x,y]W[x,y]=w^\top U w=\operatorname{tr}U=d-2\sum_x\rho_x.
$$
An agreeing column forces all $\rho_x=0$. Thus for $B\ne W$ some distinct changed rows have $U_{xz}+U_{zx}\ne0$. The denominators are powers of two, so
$$
 \frac2{\max(m_x,m_z)}
 \le |U_{xz}+U_{zx}|
 =\left|2\rho_x U_{zx}+2\rho_z U_{xz}-\sum_{u\ne x,z} U_{xu}U_{zu}\right|
 \le 4h_{xz}\rho_x\rho_z .
$$
The equality is row orthogonality. Each nonzero term on the right uses a different member of $F_x\cap F_z$, including $x$ and $z$ when present. Substitution yields (1). This also gives the row-dependent form $2h_{xz}\max(m_x,m_z)\rho_x\rho_z\ge1$ for the witnessing pair. Using only a product of square-root normalized densities without the size ratio would lose this implication.

## Charged test and boundary

Take $M=2hb^2$ or any supplied positive integer bound on $2h_{xz}b_x b_z$ over distinct changed rows. Generate columns meeting all consistent binary affine systems of rank at most $\min(k,\lfloor\log_2 M\rfloor)$ by the [rank disperser of the signing draft](dispersers.md). For $M\ge d$ use all columns. The cost including generation is $O(M\,\mathrm{poly}(k+1))$ and there is at least one column. Check those columns in full against the known Walsh signs. If all agree, (1) would force a changed row with $m_x\le M$, and each of its nonempty disagreement cosets has codimension $\log_2 m_x$. One was hit, a contradiction. The argument allows a supplied product bound even when individual parameters vary.

There is equality in (1) at order eight. In ordinary integer labels from zero to seven, use the four disagreement sets
$$
 \{3,5\},\quad\{2,6\},\quad\{3,6\},\quad\{2,5\}
$$
in that order and then repeat them on rows four through seven. Every changed set is a single affine line, so $b_x=1$ and $m_x=4$. The resulting table is Hadamard and agrees in column zero. The eight $F_x$ are different and meet pairwise in at most two points. Hence (1) must have equality. This example concerns sign Hadamards with column zero fixed. It does not have both anchors fixed. One may fix both by doubling the row and column dimensions and using the example in the second row half only, with Walsh signs in the first. More precisely take block rows $(W,W)$ and $(B,-B)$, with $W,B$ of order eight. The same $b_x,m_x,h_{xz}$ hold on the changed rows.

Run `python3 -B common_column_check.py` to check these examples, the paired inequality, and the column identity when the off-diagonal part is skew. The script also checks every labelled order-four sign Hadamard. The asymptotic address construction depends on the rank disperser result.
